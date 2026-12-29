package net.maizegenetics.phgv2.pathing.ropebwt

import com.github.ajalt.clikt.core.UsageError
import com.github.ajalt.clikt.testing.test
import net.maizegenetics.phgv2.api.SampleGamete
import net.maizegenetics.phgv2.cli.TestExtension
import net.maizegenetics.phgv2.utils.Position
import net.maizegenetics.phgv2.utils.setupDebugLogging
import org.junit.jupiter.api.AfterAll
import org.junit.jupiter.api.Assertions.*
import org.junit.jupiter.api.BeforeAll
import org.junit.jupiter.api.Test
import java.io.File
import java.nio.file.InvalidPathException
import java.nio.file.Path

class ImputePathFromPs4gTest {
    companion object {
        val tempTestDir = "${TestExtension.tempDir}ropebwtTest/"

        @JvmStatic
        @BeforeAll
        fun setup() {
            resetDirs()
            setupDebugLogging()
        }

        @JvmStatic
        @AfterAll
        fun teardown() {
            resetDirs()
        }

        private fun resetDirs() {
            File(TestExtension.tempDir).deleteRecursively()
            File(TestExtension.testOutputFastaDir).deleteRecursively()
            File(TestExtension.testOutputDir).deleteRecursively()
            File(tempTestDir).deleteRecursively()

            File(TestExtension.tempDir).mkdirs()
            File(TestExtension.testOutputFastaDir).mkdirs()
            File(TestExtension.testOutputDir).mkdirs()
            File(tempTestDir).mkdirs()
        }

        private fun createPs4gFile(outputPath: String, gametes: Map<SampleGamete, Int>, data: List<PS4GData>) {
            val counts = gametes.keys.associateWith { sg ->
                val idx = gametes[sg]!!
                data.filter { it.gameteList.contains(idx) }.sumOf { it.count }
            }
            PS4GUtils.writeOutPS4GFile(data, counts, gametes, outputPath, emptyList(), "test command")
        }

        private fun createKeyFile(keyFilePath: String, sampleName: String, ps4gPath: String) {
            File(keyFilePath).writeText("sampleName\tfilename\n$sampleName\t$ps4gPath\n")
        }

        /**
         * Writes a PS4G file with reads on chr1 (supporting lineA:0), chr2 (supporting lineB:0),
         * and scaf1 (supporting lineA:0), and returns its path. Used by the --contigs-to-use tests.
         */
        private fun createContigFilterPs4gFile(fileName: String): String {
            val ps4gData = (1..3).map { bin -> PS4GData(listOf(0), Position("chr1", bin), 20) } +
                    (1..3).map { bin -> PS4GData(listOf(1), Position("chr2", bin), 20) } +
                    (1..3).map { bin -> PS4GData(listOf(0), Position("scaf1", bin), 20) }

            val ps4gFile = "$tempTestDir/$fileName"
            createPs4gFile(ps4gFile, contigFilterGametes, ps4gData)
            return ps4gFile
        }

        private val contigFilterGametes = mapOf(
            SampleGamete("lineA", 0) to 0,
            SampleGamete("lineB", 0) to 1
        )
    }

    @Test
    fun testBuildContigSet() {
        // An empty or blank string means "use every contig in the ps4g file".
        assertEquals(emptySet<String>(), ImputePathFromPs4g.buildContigSet(""))
        assertEquals(emptySet<String>(), ImputePathFromPs4g.buildContigSet("   "))

        // A single name and a comma-separated list are both parsed as a literal contig list.
        assertEquals(setOf("chr1"), ImputePathFromPs4g.buildContigSet("chr1"))
        assertEquals(setOf("chr1", "chr2", "chr3"), ImputePathFromPs4g.buildContigSet("chr1,chr2,chr3"))

        // Duplicates collapse because the result is a set.
        assertEquals(setOf("chr1", "chr2"), ImputePathFromPs4g.buildContigSet("chr1,chr2,chr1"))

        // Whitespace around the names is trimmed, so a spaced-out list is equivalent to a tight one.
        assertEquals(setOf("chr1", "chr2", "chr3"), ImputePathFromPs4g.buildContigSet(" chr1 , chr2,chr3 "))
        assertEquals(setOf("chr1"), ImputePathFromPs4g.buildContigSet("\tchr1\t"))

        // Trimming can also create duplicates, which still collapse.
        assertEquals(setOf("chr1"), ImputePathFromPs4g.buildContigSet("chr1, chr1 "))

        // Empty and blank entries are dropped rather than becoming blank contig names.
        assertEquals(setOf("chr1", "chr2"), ImputePathFromPs4g.buildContigSet("chr1,,chr2,"))
        assertEquals(setOf("chr1", "chr2"), ImputePathFromPs4g.buildContigSet(",chr1, ,chr2"))

        // A value that is nothing but separators and whitespace leaves no names at all.
        assertEquals(emptySet<String>(), ImputePathFromPs4g.buildContigSet(",,"))
        assertEquals(emptySet<String>(), ImputePathFromPs4g.buildContigSet(" , "))
    }

    @Test
    fun testBuildContigSetFromFile() {
        // When the value names an existing file, the contigs are read one per line.
        val contigFile = "$tempTestDir/contigList.txt"
        File(contigFile).writeText("chr1\nchr2\nchr3\n")
        assertEquals(setOf("chr1", "chr2", "chr3"), ImputePathFromPs4g.buildContigSet(contigFile))

        // A file without a trailing newline reads the same way.
        val noTrailingNewline = "$tempTestDir/contigListNoNewline.txt"
        File(noTrailingNewline).writeText("chr1\nchr2")
        assertEquals(setOf("chr1", "chr2"), ImputePathFromPs4g.buildContigSet(noTrailingNewline))

        // A single-contig file is still read as a file, not split on commas.
        val singleContigFile = "$tempTestDir/singleContigList.txt"
        File(singleContigFile).writeText("chr1\n")
        assertEquals(setOf("chr1"), ImputePathFromPs4g.buildContigSet(singleContigFile))

        // A path that looks like a file but does not exist falls back to the comma-separated parse,
        // so the value is treated as a (one element) contig list.
        val missingFile = "$tempTestDir/doesNotExist.txt"
        assertFalse(File(missingFile).exists())
        assertEquals(setOf(missingFile), ImputePathFromPs4g.buildContigSet(missingFile))

        // Leading and trailing whitespace on a line is trimmed, including a stray carriage return
        // from a file written on Windows, and blank lines are dropped.
        val paddedFile = "$tempTestDir/contigListPadded.txt"
        File(paddedFile).writeText("  chr1  \n\nchr2\t\n \nchr3\r\n")
        assertEquals(setOf("chr1", "chr2", "chr3"), ImputePathFromPs4g.buildContigSet(paddedFile))

        // Trimming can make two lines name the same contig; the set collapses them.
        val duplicateAfterTrimFile = "$tempTestDir/contigListDuplicates.txt"
        File(duplicateAfterTrimFile).writeText("chr1\n chr1 \nchr2\n")
        assertEquals(setOf("chr1", "chr2"), ImputePathFromPs4g.buildContigSet(duplicateAfterTrimFile))
    }

    @Test
    fun testBuildContigSetFromEmptyFile() {
        // An existing but empty file yields no contigs. That is not the same as an omitted option --
        // an empty set would silently mean "use every contig" -- so it is reported as an error.
        val emptyFile = "$tempTestDir/emptyContigList.txt"
        File(emptyFile).writeText("")
        val emptyFileError = assertThrows(UsageError::class.java) {
            ImputePathFromPs4g.buildContigSet(emptyFile)
        }
        assertTrue(emptyFileError.message!!.contains("contains no contig names"),
            "Unexpected message: ${emptyFileError.message}")
        assertTrue(emptyFileError.message!!.contains(emptyFile),
            "Message should name the file: ${emptyFileError.message}")

        // A file holding only blank lines is empty once the blank lines are dropped.
        val blankLinesFile = "$tempTestDir/blankContigList.txt"
        File(blankLinesFile).writeText("\n   \n\t\n")
        assertThrows(UsageError::class.java) { ImputePathFromPs4g.buildContigSet(blankLinesFile) }
    }

    @Test
    fun testEmptyContigFileReportedAsUsageError() {
        // Because the failure is a UsageError, the command exits with an error status and a readable
        // message instead of an uncaught exception.
        val ps4gFile = createContigFilterPs4gFile("emptyContigFile.ps4g")
        val keyFile = "$tempTestDir/emptyContigFileKey.txt"
        createKeyFile(keyFile, "emptyContigFileSample", ps4gFile)

        val contigFile = "$tempTestDir/emptyContigsToUse.txt"
        File(contigFile).writeText("\n\n")

        val result = ImputePathFromPs4g().test(
            "--path-keyfile $keyFile --output-dir $tempTestDir/emptyContigFileOut/ --bin-size 1 " +
                    "--contigs-to-use $contigFile"
        )
        assertEquals(1, result.statusCode)
        assertTrue(result.stderr.contains("contains no contig names"),
            "Expected an empty-contig-file error but got: ${result.stderr}")
    }

    @Test
    fun testBuildContigSetWithInvalidPath() {
        // A NUL character cannot appear in a path, so Path.of throws InvalidPathException. The
        // value must still be parsed as a comma-separated contig list rather than letting the
        // exception escape the command.
        val withNul = "chr1\u0000,chr2"
        assertThrows(InvalidPathException::class.java) { Path.of(withNul) }
        assertEquals(setOf("chr1\u0000", "chr2"), ImputePathFromPs4g.buildContigSet(withNul))

        // The recovery path splits the value the same way as the normal comma-separated parse, so
        // the names are trimmed and blank entries are dropped here too.
        val paddedWithNul = " chr1\u0000 , chr2 ,"
        assertThrows(InvalidPathException::class.java) { Path.of(paddedWithNul) }
        assertEquals(setOf("chr1\u0000", "chr2"), ImputePathFromPs4g.buildContigSet(paddedWithNul))
    }

    @Test
    fun testCliktParams() {
        // Missing both --path-keyfile and --read-file
        val noInput = ImputePathFromPs4g().test("--output-dir $tempTestDir")
        assertEquals(1, noInput.statusCode)
        assertTrue(noInput.stderr.contains("must provide one of --path-keyfile, --read-file"),
            "Expected missing-input error but got: ${noInput.stderr}")

        // Missing --output-dir
        val noOutputDir = ImputePathFromPs4g().test("--read-file someFile.ps4g")
        assertEquals(1, noOutputDir.statusCode)
        assertTrue(noOutputDir.stderr.contains("missing option --output-dir"),
            "Expected missing-output-dir error but got: ${noOutputDir.stderr}")

        // Invalid --path-type value
        val badPathType = ImputePathFromPs4g().test(
            "--read-file someFile.ps4g --output-dir $tempTestDir --path-type invalid"
        )
        assertEquals(1, badPathType.statusCode)
        assertTrue(badPathType.stderr.contains("path-type"),
            "Expected path-type error but got: ${badPathType.stderr}")
    }

    @Test
    fun testImputeHaploidPathOutput() {
        // All reads support gamete 0 (lineA:0) at every position.
        // The HMM should assign the entire chromosome to lineA:0, and the 5 bins should
        // merge into a single record spanning the contig.
        val gametes = mapOf(
            SampleGamete("lineA", 0) to 0,
            SampleGamete("lineB", 0) to 1
        )
        val ps4gData = (1..5).map { bin ->
            PS4GData(listOf(0), Position("chr1", bin), 10)
        }
        val ps4gFile = "$tempTestDir/singleGamete.ps4g"
        createPs4gFile(ps4gFile, gametes, ps4gData)

        val keyFile = "$tempTestDir/singleGameteKey.txt"
        createKeyFile(keyFile, "sampleX", ps4gFile)

        val outputDir = "$tempTestDir/haploidOut/"
        val result = ImputePathFromPs4g().test(
            "--path-keyfile $keyFile --output-dir $outputDir --prob-correct 0.99 --bin-size 1"
        )
        assertEquals(0, result.statusCode, "Command failed:\n${result.stderr}")

        val bedFile = File("$outputDir/sampleX_imputed_path.bed")
        assertTrue(bedFile.exists(), "Output BED file was not created")

        val lines = bedFile.readLines()
        assertEquals("chrom\tstart\tend\tparent1", lines[0])

        val dataLines = lines.drop(1)
        assertEquals(1, dataLines.size, "Expected the 5 identical bins to merge into 1 record")
        assertEquals(listOf("chr1", "0", "5", "lineA:0"), dataLines[0].split("\t"))
    }

    @Test
    fun testImputeHaploidPathOutputWithHighReadCount() {
        // Since the EmissionProbability caches values for readCount <= 50, need to test read counts > 50 as well
        val gametes = mapOf(
            SampleGamete("lineA", 0) to 0,
            SampleGamete("lineB", 0) to 1
        )
        val ps4gData = (1..5).map { bin ->
            PS4GData(listOf(0), Position("chr1", bin), 60)
        }
        val ps4gFile = "$tempTestDir/singleGamete.ps4g"
        createPs4gFile(ps4gFile, gametes, ps4gData)

        val keyFile = "$tempTestDir/singleGameteKey.txt"
        createKeyFile(keyFile, "sampleX", ps4gFile)

        val outputDir = "$tempTestDir/haploidOut/"
        val result = ImputePathFromPs4g().test(
            "--path-keyfile $keyFile --output-dir $outputDir --prob-correct 0.99 --bin-size 1"
        )
        assertEquals(0, result.statusCode, "Command failed:\n${result.stderr}")

        val bedFile = File("$outputDir/sampleX_imputed_path.bed")
        assertTrue(bedFile.exists(), "Output BED file was not created")

        val lines = bedFile.readLines()
        assertEquals("chrom\tstart\tend\tparent1", lines[0])

        val dataLines = lines.drop(1)
        assertEquals(1, dataLines.size, "Expected the 5 identical bins to merge into 1 record")
        assertEquals(listOf("chr1", "0", "5", "lineA:0"), dataLines[0].split("\t"))
    }

    @Test
    fun testImputeHaploidPathExpandBins() {
        // Same data as testImputeHaploidPathOutput, but --expand-bins should suppress merging
        // and emit one record per bin.
        val gametes = mapOf(
            SampleGamete("lineA", 0) to 0,
            SampleGamete("lineB", 0) to 1
        )
        val ps4gData = (1..5).map { bin ->
            PS4GData(listOf(0), Position("chr1", bin), 10)
        }
        val ps4gFile = "$tempTestDir/expandBins.ps4g"
        createPs4gFile(ps4gFile, gametes, ps4gData)

        val keyFile = "$tempTestDir/expandBinsKey.txt"
        createKeyFile(keyFile, "expandSample", ps4gFile)

        val outputDir = "$tempTestDir/expandOut/"
        val result = ImputePathFromPs4g().test(
            "--path-keyfile $keyFile --output-dir $outputDir --prob-correct 0.99 " +
                    "--bin-size 1 --expand-bins"
        )
        assertEquals(0, result.statusCode, "Command failed:\n${result.stderr}")

        val dataLines = File("$outputDir/expandSample_imputed_path.bed").readLines().drop(1)
        assertEquals(5, dataLines.size, "Expected one record per bin with --expand-bins")
        dataLines.forEach { line ->
            val cols = line.split("\t")
            assertEquals("chr1", cols[0])
            assertEquals("lineA:0", cols[3], "Expected lineA:0 but got ${cols[3]} in: $line")
        }
    }

    @Test
    fun testImputeHaploidPathBedCoordinates() {
        // Use bins 10, 20, 30, 40, 50 with binSize=100 so we can verify the midpoint arithmetic
        // exactly. Coordinates are 0-based half-open, and --expand-bins keeps every cut so the
        // arithmetic is visible:
        //   Row 0: [0,    (10+20)/2*100=1500)
        //   Row 1: [1500, (20+30)/2*100=2500)
        //   Row 2: [2500, (30+40)/2*100=3500)
        //   Row 3: [3500, (40+50)/2*100=4500)
        //   Row 4: [4500, 50*100=5000)
        val gametes = mapOf(
            SampleGamete("lineA", 0) to 0,
            SampleGamete("lineB", 0) to 1
        )
        val bins = listOf(10, 20, 30, 40, 50)
        val ps4gData = bins.map { bin -> PS4GData(listOf(0), Position("chr1", bin), 5) }

        val ps4gFile = "$tempTestDir/coordTest.ps4g"
        createPs4gFile(ps4gFile, gametes, ps4gData)

        val keyFile = "$tempTestDir/coordTestKey.txt"
        createKeyFile(keyFile, "coordSample", ps4gFile)

        val outputDir = "$tempTestDir/coordOut/"
        val result = ImputePathFromPs4g().test(
            "--path-keyfile $keyFile --output-dir $outputDir --prob-correct 0.99 " +
                    "--bin-size 100 --expand-bins"
        )
        assertEquals(0, result.statusCode, "Command failed:\n${result.stderr}")

        val lines = File("$outputDir/coordSample_imputed_path.bed").readLines().drop(1) // skip header
        assertEquals(5, lines.size, "Expected 5 data rows")

        fun cols(row: Int) = lines[row].split("\t")

        assertEquals(listOf("0", "1500"), listOf(cols(0)[1], cols(0)[2]))
        assertEquals(listOf("1500", "2500"), listOf(cols(1)[1], cols(1)[2]))
        assertEquals(listOf("2500", "3500"), listOf(cols(2)[1], cols(2)[2]))
        assertEquals(listOf("3500", "4500"), listOf(cols(3)[1], cols(3)[2]))
        assertEquals(listOf("4500", "5000"), listOf(cols(4)[1], cols(4)[2]))

        // Merging is the default, so the same input collapses to one record spanning the contig.
        val mergedDir = "$tempTestDir/coordMergedOut/"
        val mergedResult = ImputePathFromPs4g().test(
            "--path-keyfile $keyFile --output-dir $mergedDir --prob-correct 0.99 --bin-size 100"
        )
        assertEquals(0, mergedResult.statusCode, "Command failed:\n${mergedResult.stderr}")

        val mergedLines = File("$mergedDir/coordSample_imputed_path.bed").readLines().drop(1)
        assertEquals(1, mergedLines.size, "Expected the 5 identical bins to merge into 1 record")
        assertEquals(listOf("chr1", "0", "5000", "lineA:0"), mergedLines[0].split("\t"))
    }

    @Test
    fun testImputeHaploidPathWithRecombination() {
        // First 4 bins: all reads support gamete 0 (lineA:0)
        // Last 4 bins: all reads support gamete 1 (lineB:0)
        // With very low probSame the Viterbi path should switch to lineB:0 after bin 4.
        val gametes = mapOf(
            SampleGamete("lineA", 0) to 0,
            SampleGamete("lineB", 0) to 1
        )
        val ps4gData = (1..4).map { bin ->
            PS4GData(listOf(0), Position("chr1", bin), 20)
        } + (5..8).map { bin ->
            PS4GData(listOf(1), Position("chr1", bin), 20)
        }

        val ps4gFile = "$tempTestDir/recombTest.ps4g"
        createPs4gFile(ps4gFile, gametes, ps4gData)

        val keyFile = "$tempTestDir/recombKey.txt"
        createKeyFile(keyFile, "recombSample", ps4gFile)

        val outputDir = "$tempTestDir/recombOut/"
        val result = ImputePathFromPs4g().test(
            "--path-keyfile $keyFile --output-dir $outputDir --prob-correct 0.99 --prob-switch 0.5 --prob-switch-distance 1 --bin-size 1"
        )
        assertEquals(0, result.statusCode, "Command failed:\n${result.stderr}")

        // The 8 bins collapse to two records that meet at the recombination point,
        // which falls at the midpoint of bins 4 and 5: (4+5)/2*1 = 4.
        val lines = File("$outputDir/recombSample_imputed_path.bed").readLines().drop(1)
        assertEquals(2, lines.size, "Expected one record per side of the recombination")

        assertEquals(listOf("chr1", "0", "4", "lineA:0"), lines[0].split("\t"))
        assertEquals(listOf("chr1", "4", "8", "lineB:0"), lines[1].split("\t"))
    }

    @Test
    fun testImputeDiploidPathOutput() {
        // With all reads supporting gamete 0, the diploid path should be homozygous
        // (lineA:0, lineA:0) throughout.
        val gametes = mapOf(
            SampleGamete("lineA", 0) to 0,
            SampleGamete("lineB", 0) to 1
        )
        val ps4gData = (1..5).map { bin ->
            PS4GData(listOf(0), Position("chr1", bin), 10)
        }
        val ps4gFile = "$tempTestDir/diploidTest.ps4g"
        createPs4gFile(ps4gFile, gametes, ps4gData)

        val keyFile = "$tempTestDir/diploidKey.txt"
        createKeyFile(keyFile, "diploidSample", ps4gFile)

        val outputDir = "$tempTestDir/diploidOut/"
        val result = ImputePathFromPs4g().test(
            "--path-keyfile $keyFile --output-dir $outputDir --path-type diploid " +
                    "--prob-correct 0.99 --bin-size 1"
        )
        assertEquals(0, result.statusCode, "Command failed:\n${result.stderr}")

        val bedFile = File("$outputDir/diploidSample_imputed_path.bed")
        assertTrue(bedFile.exists(), "Output BED file was not created")

        val lines = bedFile.readLines()
        assertEquals("chrom\tstart\tend\tparent1\tparent2", lines[0])

        val dataLines = lines.drop(1)
        assertEquals(1, dataLines.size, "Expected the 5 identical bins to merge into 1 record")
        assertEquals(listOf("chr1", "0", "5", "lineA:0", "lineA:0"), dataLines[0].split("\t"))
    }

    @Test
    fun testSelfingGenerationsCallsAHomozygousBreakpoint() {
        // Twenty bins of lineA reads then twenty of lineB: one homozygous breakpoint in a selfed line.
        val gametes = mapOf(
            SampleGamete("lineA", 0) to 0,
            SampleGamete("lineB", 0) to 1
        )
        val ps4gData = (1..40).map { bin ->
            PS4GData(listOf(if (bin <= 20) 0 else 1), Position("chr1", bin), 2)
        }
        val ps4gFile = "$tempTestDir/selfingTest.ps4g"
        createPs4gFile(ps4gFile, gametes, ps4gData)

        val keyFile = "$tempTestDir/selfingKey.txt"
        createKeyFile(keyFile, "selfingSample", ps4gFile)

        val outputDir = "$tempTestDir/selfingOut/"
        val result = ImputePathFromPs4g().test(
            "--path-keyfile $keyFile --output-dir $outputDir --path-type diploid --cross-type inbred " +
                    "--selfing-generations 5 --n-parents 2 --prob-correct 0.99"
        )
        assertEquals(0, result.statusCode, "Command failed:\n${result.stderr}")

        val lines = File("$outputDir/selfingSample_imputed_path.bed").readLines().drop(1)
        assertEquals(2, lines.size, "Expected one record either side of the breakpoint: $lines")
        assertEquals(listOf("lineA:0", "lineA:0"), lines[0].split("\t").drop(3))
        assertEquals(listOf("lineB:0", "lineB:0"), lines[1].split("\t").drop(3))
    }

    @Test
    fun testCrossTypeRefusedWhereItCannotApply() {
        val ps4gFile = createContigFilterPs4gFile("selfingHaploid.ps4g")
        val base = "--read-file $ps4gFile --output-dir $tempTestDir/selfingHaploidOut/"
        fun refused(options: String, message: String) {
            val result = ImputePathFromPs4g().test("$base $options")
            assertNotEquals(0, result.statusCode, options)
            assertTrue(result.stderr.contains(message), "$options: ${result.stderr}")
        }
        refused("--path-type haploid --cross-type inbred --selfing-generations 5", "diploid paths only")
        // the earlier form, with no cross type, is refused
        refused("--path-type diploid --n-parents 2 --selfing-generations 5", "needs --cross-type")
        refused("--path-type diploid --cross-type inbred", "needs --selfing-generations")
        refused("--path-type diploid --cross-type inbred --selfing-generations 0", "at least 1")
        refused("--path-type diploid --cross-type heterozygous --selfing-generations -1", "at least 0")
        refused("--path-type diploid --cross-type inbred --selfing-generations 5 --n-parents 3",
            "set it to 2, not 3")
        refused("--path-type diploid --cross-type heterozygous --selfing-generations 1 --n-parents 2",
            "set it to 4, not 2")
    }

    /**
     * A heterozygous F1 of P1 = (P1:0, P1:1) and P2 = (P2:0, P2:1), with reads from each haplotype: bins
     * 1-20 are (P1:0, P2:0), bins 21-40 (P1:1, P2:0) after a crossover in P1, and bins 41-60 (P1:1, P2:1)
     * after one in P2. Gametes are indexed so that each parent's two are not adjacent in sorted order,
     * and the right pairing is not the first one tried. Returns the key file.
     */
    private fun createHeterozygousF1KeyFile(name: String): String {
        val gametes = mapOf(
            SampleGamete("P1", 0) to 0,
            SampleGamete("P2", 0) to 1,
            SampleGamete("P1", 1) to 2,
            SampleGamete("P2", 1) to 3
        )
        val ps4gData = (1..60).flatMap { bin ->
            val first = if (bin <= 20) 0 else 2
            val second = if (bin <= 40) 1 else 3
            listOf(PS4GData(listOf(first), Position("chr1", bin), 2), PS4GData(listOf(second), Position("chr1", bin), 2))
        }
        val ps4gFile = "$tempTestDir/$name.ps4g"
        createPs4gFile(ps4gFile, gametes, ps4gData)
        val keyFile = "$tempTestDir/${name}Key.txt"
        createKeyFile(keyFile, name, ps4gFile)
        return keyFile
    }

    @Test
    fun testHeterozygousCrossFindsEachParentsCrossover() {
        val keyFile = createHeterozygousF1KeyFile("hetF1")
        val outputDir = "$tempTestDir/hetF1Out/"
        val result = ImputePathFromPs4g().test(
            "--path-keyfile $keyFile --output-dir $outputDir --path-type diploid --cross-type heterozygous " +
                    "--selfing-generations 0 --prob-correct 0.99 --bin-size 100000 --prob-switch 0.04"
        )
        assertEquals(0, result.statusCode, "Command failed:\n${result.stderr}")

        val calls = File("$outputDir/hetF1_imputed_path.bed").readLines().drop(1).map { it.split("\t").drop(3) }
        assertEquals(listOf(listOf("P1:0", "P2:0"), listOf("P1:1", "P2:0"), listOf("P1:1", "P2:1")), calls)
    }

    @Test
    fun testImputeDiploidPathOutputWithHighReadCount() {
        // With all reads supporting gamete 0, the diploid path should be homozygous
        // (lineA:0, lineA:0) throughout.
        val gametes = mapOf(
            SampleGamete("lineA", 0) to 0,
            SampleGamete("lineB", 0) to 1
        )
        val ps4gData = (1..5).map { bin ->
            PS4GData(listOf(0), Position("chr1", bin), 60)
        }
        val ps4gFile = "$tempTestDir/diploidTest.ps4g"
        createPs4gFile(ps4gFile, gametes, ps4gData)

        val keyFile = "$tempTestDir/diploidKey.txt"
        createKeyFile(keyFile, "diploidSample", ps4gFile)

        val outputDir = "$tempTestDir/diploidOut/"
        val result = ImputePathFromPs4g().test(
            "--path-keyfile $keyFile --output-dir $outputDir --path-type diploid " +
                    "--prob-correct 0.99 --bin-size 1"
        )
        assertEquals(0, result.statusCode, "Command failed:\n${result.stderr}")

        val bedFile = File("$outputDir/diploidSample_imputed_path.bed")
        assertTrue(bedFile.exists(), "Output BED file was not created")

        val lines = bedFile.readLines()
        assertEquals("chrom\tstart\tend\tparent1\tparent2", lines[0])

        val dataLines = lines.drop(1)
        assertEquals(1, dataLines.size, "Expected the 5 identical bins to merge into 1 record")
        assertEquals(listOf("chr1", "0", "5", "lineA:0", "lineA:0"), dataLines[0].split("\t"))
    }

    @Test
    fun testImputeHaploidPathMultiContig() {
        // Verify that imputation runs independently per contig and produces
        // a single BED file with rows from both contigs.
        val gametes = mapOf(
            SampleGamete("lineA", 0) to 0,
            SampleGamete("lineB", 0) to 1
        )
        val ps4gData = listOf(
            PS4GData(listOf(0), Position("chr1", 1), 10),
            PS4GData(listOf(0), Position("chr1", 2), 10),
            PS4GData(listOf(1), Position("chr2", 1), 10),
            PS4GData(listOf(1), Position("chr2", 2), 10)
        )

        val ps4gFile = "$tempTestDir/multiContig.ps4g"
        createPs4gFile(ps4gFile, gametes, ps4gData)

        val keyFile = "$tempTestDir/multiContigKey.txt"
        createKeyFile(keyFile, "multiSample", ps4gFile)

        val outputDir = "$tempTestDir/multiContigOut/"
        val result = ImputePathFromPs4g().test(
            "--path-keyfile $keyFile --output-dir $outputDir --prob-correct 0.99 --bin-size 1"
        )
        assertEquals(0, result.statusCode, "Command failed:\n${result.stderr}")

        // 2 bins per contig, each contig uniform, so each contig merges to a single record.
        // Merging must not run across the contig boundary even though both contigs start at bin 1.
        val lines = File("$outputDir/multiSample_imputed_path.bed").readLines().drop(1)
        assertEquals(2, lines.size, "Expected 1 merged record per contig")

        assertEquals(listOf("chr1", "0", "2", "lineA:0"), lines[0].split("\t"))
        assertEquals(listOf("chr2", "0", "2", "lineB:0"), lines[1].split("\t"))
    }

    @Test
    fun testAllContigsImputedByDefault() {
        // Without --contigs-to-use every contig in the ps4g file is imputed, including
        // scaffold contigs, which used to be dropped by a "scaf" name check.
        val ps4gFile = createContigFilterPs4gFile("noContigFilter.ps4g")
        val keyFile = "$tempTestDir/noContigFilterKey.txt"
        createKeyFile(keyFile, "noFilterSample", ps4gFile)

        val outputDir = "$tempTestDir/noContigFilterOut/"
        val result = ImputePathFromPs4g().test(
            "--path-keyfile $keyFile --output-dir $outputDir --prob-correct 0.99 --bin-size 1"
        )
        assertEquals(0, result.statusCode, "Command failed:\n${result.stderr}")

        val lines = File("$outputDir/noFilterSample_imputed_path.bed").readLines().drop(1)
        assertEquals(setOf("chr1", "chr2", "scaf1"), lines.map { it.split("\t")[0] }.toSet())
    }

    @Test
    fun testContigsToUseCommaSeparatedList() {
        // --contigs-to-use restricts imputation to the listed contigs; the others produce no output.
        val ps4gFile = createContigFilterPs4gFile("contigList.ps4g")
        val keyFile = "$tempTestDir/contigListKey.txt"
        createKeyFile(keyFile, "contigListSample", ps4gFile)

        val outputDir = "$tempTestDir/contigListOut/"
        val result = ImputePathFromPs4g().test(
            "--path-keyfile $keyFile --output-dir $outputDir --prob-correct 0.99 " +
                    "--bin-size 1 --contigs-to-use chr1,chr2"
        )
        assertEquals(0, result.statusCode, "Command failed:\n${result.stderr}")

        val lines = File("$outputDir/contigListSample_imputed_path.bed").readLines().drop(1)
        assertEquals(2, lines.size, "Expected 1 merged record for each of the 2 requested contigs")
        assertEquals(listOf("chr1", "0", "3", "lineA:0"), lines[0].split("\t"))
        assertEquals(listOf("chr2", "0", "3", "lineB:0"), lines[1].split("\t"))
    }

    @Test
    fun testContigsToUseSingleContig() {
        val ps4gFile = createContigFilterPs4gFile("singleContig.ps4g")
        val keyFile = "$tempTestDir/singleContigKey.txt"
        createKeyFile(keyFile, "singleContigSample", ps4gFile)

        val outputDir = "$tempTestDir/singleContigOut/"
        val result = ImputePathFromPs4g().test(
            "--path-keyfile $keyFile --output-dir $outputDir --prob-correct 0.99 " +
                    "--bin-size 1 --contigs-to-use chr2"
        )
        assertEquals(0, result.statusCode, "Command failed:\n${result.stderr}")

        val lines = File("$outputDir/singleContigSample_imputed_path.bed").readLines().drop(1)
        assertEquals(1, lines.size, "Expected output for chr2 only")
        assertEquals(listOf("chr2", "0", "3", "lineB:0"), lines[0].split("\t"))
    }

    @Test
    fun testContigsToUseFromFile() {
        // The option value may also name a file holding one contig per line.
        val ps4gFile = createContigFilterPs4gFile("contigFile.ps4g")
        val keyFile = "$tempTestDir/contigFileKey.txt"
        createKeyFile(keyFile, "contigFileSample", ps4gFile)

        val contigFile = "$tempTestDir/contigsToUse.txt"
        File(contigFile).writeText("chr1\nscaf1\n")

        val outputDir = "$tempTestDir/contigFileOut/"
        val result = ImputePathFromPs4g().test(
            "--path-keyfile $keyFile --output-dir $outputDir --prob-correct 0.99 " +
                    "--bin-size 1 --contigs-to-use $contigFile"
        )
        assertEquals(0, result.statusCode, "Command failed:\n${result.stderr}")

        val lines = File("$outputDir/contigFileSample_imputed_path.bed").readLines().drop(1)
        assertEquals(setOf("chr1", "scaf1"), lines.map { it.split("\t")[0] }.toSet())
        assertTrue(lines.none { it.startsWith("chr2") }, "chr2 was not in the contig file")
    }

    @Test
    fun testContigsToUseFromFileWithWhitespace() {
        // A hand-edited contig file may carry trailing spaces or blank lines. The names are trimmed
        // before matching, so the padded file selects the same contigs as a clean one.
        val ps4gFile = createContigFilterPs4gFile("paddedContigFile.ps4g")
        val keyFile = "$tempTestDir/paddedContigFileKey.txt"
        createKeyFile(keyFile, "paddedContigSample", ps4gFile)

        val contigFile = "$tempTestDir/paddedContigsToUse.txt"
        File(contigFile).writeText(" chr1 \n\nscaf1\t\n")

        val outputDir = "$tempTestDir/paddedContigFileOut/"
        val result = ImputePathFromPs4g().test(
            "--path-keyfile $keyFile --output-dir $outputDir --prob-correct 0.99 " +
                    "--bin-size 1 --contigs-to-use $contigFile"
        )
        assertEquals(0, result.statusCode, "Command failed:\n${result.stderr}")

        val lines = File("$outputDir/paddedContigSample_imputed_path.bed").readLines().drop(1)
        assertEquals(setOf("chr1", "scaf1"), lines.map { it.split("\t")[0] }.toSet())
        assertTrue(lines.none { it.startsWith("chr2") }, "chr2 was not in the contig file")
    }

    @Test
    fun testDiploidContigsToUseRestrictsParentSelection() {
        // The parent set is chosen from the filtered reader, so MostLikelyPs4gParents only sees the
        // requested contigs. Reads on chr1 support lineA:0 and reads on chr2 support lineB:0; with
        // only chr1 requested, the imputed path must be homozygous lineA:0.
        val ps4gFile = createContigFilterPs4gFile("diploidContigFilter.ps4g")
        val keyFile = "$tempTestDir/diploidContigFilterKey.txt"
        createKeyFile(keyFile, "diploidFilterSample", ps4gFile)

        val outputDir = "$tempTestDir/diploidContigFilterOut/"
        val result = ImputePathFromPs4g().test(
            "--path-keyfile $keyFile --output-dir $outputDir --path-type diploid --n-parents 2 " +
                    "--prob-correct 0.99 --bin-size 1 " +
                    "--contigs-to-use chr1"
        )
        assertEquals(0, result.statusCode, "Command failed:\n${result.stderr}")

        val lines = File("$outputDir/diploidFilterSample_imputed_path.bed").readLines()
        assertEquals("chrom\tstart\tend\tparent1\tparent2", lines[0])

        val dataLines = lines.drop(1)
        assertEquals(1, dataLines.size, "Expected a single merged record for chr1")
        assertEquals(listOf("chr1", "0", "3", "lineA:0", "lineA:0"), dataLines[0].split("\t"))
    }

    @Test
    fun testContigsToUseMatchingNoContigs() {
        // A contig list that matches nothing in the ps4g file leaves the reader empty, so only the
        // header is written.
        val ps4gFile = createContigFilterPs4gFile("noMatch.ps4g")
        val keyFile = "$tempTestDir/noMatchKey.txt"
        createKeyFile(keyFile, "noMatchSample", ps4gFile)

        val outputDir = "$tempTestDir/noMatchOut/"
        val result = ImputePathFromPs4g().test(
            "--path-keyfile $keyFile --output-dir $outputDir --prob-correct 0.99 " +
                    "--bin-size 1 --contigs-to-use chr99"
        )
        assertEquals(0, result.statusCode, "Command failed:\n${result.stderr}")

        val lines = File("$outputDir/noMatchSample_imputed_path.bed").readLines()
        assertEquals(listOf("chrom\tstart\tend\tparent1"), lines, "Expected header only")
    }

    /**
     * --prob-switch is a probability per --prob-switch-distance base pairs, and a step between bins
     * is charged for the base pairs between them, so the same bins and reads switch or not depending
     * on --bin-size. Five bins of one read for lineA then three for lineB: staying on lineA costs three
     * mismatching reads, ln(0.01/0.99) each, -13.8 in all. At 1e-6 per Mb, a 1 bp step makes a switch
     * cost about ln(1e-12) = -27.6, so the path stays; a 10 Mb step makes it about ln(1e-5) = -11.5,
     * so it switches.
     */
    @Test
    fun testSwitchPenaltyScalesWithBinSize() {
        val gametes = mapOf(SampleGamete("lineA", 0) to 0, SampleGamete("lineB", 0) to 1)
        val ps4gData = (1..5).map { PS4GData(listOf(0), Position("chr1", it), 1) } +
                (6..8).map { PS4GData(listOf(1), Position("chr1", it), 1) }
        val ps4gFile = "$tempTestDir/binScale.ps4g"
        createPs4gFile(ps4gFile, gametes, ps4gData)
        val keyFile = "$tempTestDir/binScaleKey.txt"
        createKeyFile(keyFile, "binScaleSample", ps4gFile)

        fun parents(binSize: Int): List<String> {
            val outputDir = "$tempTestDir/binScaleOut$binSize/"
            val result = ImputePathFromPs4g().test(
                "--path-keyfile $keyFile --output-dir $outputDir --prob-correct 0.99 " +
                        "--prob-switch 1e-6 --bin-size $binSize"
            )
            assertEquals(0, result.statusCode, "Command failed:\n${result.stderr}")
            return File("$outputDir/binScaleSample_imputed_path.bed").readLines().drop(1).map { it.split("\t")[3] }
        }

        assertEquals(listOf("lineA:0"), parents(1), "1 bp steps: switching costs more than three reads")
        assertEquals(listOf("lineA:0", "lineB:0"), parents(10_000_000), "10 Mb steps: the path switches")
    }

    /** --prob-same and --inbreed-coef are gone: --prob-switch and --path-type replace them. */
    @Test
    fun testRemovedOptionsAreRefused() {
        val keyFile = "$tempTestDir/removedOptionsKey.txt"
        createKeyFile(keyFile, "removedOptionsSample", "$tempTestDir/notUsed.ps4g")
        for (option in listOf("--prob-same 0.9999", "--inbreed-coef 1.0")) {
            val result = ImputePathFromPs4g().test(
                "--path-keyfile $keyFile --output-dir $tempTestDir/removedOptionsOut/ $option"
            )
            assertTrue(result.statusCode != 0, "$option was accepted")
            assertTrue(result.stderr.contains(option.substringBefore(" ")), result.stderr)
        }
    }

}
