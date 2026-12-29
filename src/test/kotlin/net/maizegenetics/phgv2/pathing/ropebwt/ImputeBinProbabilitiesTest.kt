package net.maizegenetics.phgv2.pathing.ropebwt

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

class ImputeBinProbabilitiesTest {
    companion object {
        val tempTestDir = "${TestExtension.tempDir}imputeBinProbabilitiesTest/"

        // The column header written to every output file. NB: the command writes this string
        // without a trailing newline, so the first data row is physically concatenated onto it.
        // The parsing helpers below account for that.
        const val HEADER = "contig\tposition\tstate\tprobability\n"

        @JvmStatic
        @BeforeAll
        fun setup() {
            resetDirs()
            setupDebugLogging()
        }

        @JvmStatic
        @AfterAll
        fun teardown() {
            File(tempTestDir).deleteRecursively()
        }

        private fun resetDirs() {
            File(tempTestDir).deleteRecursively()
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
         * and scaf1 (supporting lineA:0), and returns its path. Every contig carries reads for
         * both gametes so that MostLikelyPs4gParents can pick two parents from any single contig.
         */
        private fun createContigFilterPs4gFile(fileName: String): String {
            val gametes = mapOf(
                SampleGamete("lineA", 0) to 0,
                SampleGamete("lineB", 0) to 1
            )
            val ps4gData = (1..3).map { bin -> PS4GData(listOf(0), Position("chr1", bin), 50) } +
                    PS4GData(listOf(1), Position("chr1", 1), 1) +
                    (1..3).map { bin -> PS4GData(listOf(1), Position("chr2", bin), 50) } +
                    PS4GData(listOf(0), Position("chr2", 1), 1) +
                    (1..3).map { bin -> PS4GData(listOf(0), Position("scaf1", bin), 50) } +
                    PS4GData(listOf(1), Position("scaf1", 1), 1)

            val ps4gFile = "$tempTestDir/$fileName"
            createPs4gFile(ps4gFile, gametes, ps4gData)
            return ps4gFile
        }

        /**
         * Reads an output probability file into rows of [contig, position, state, probability],
         * stripping the (newline-less) header that the first data row is concatenated onto.
         */
        private fun readProbabilityRows(file: File): List<List<String>> {
            val body = file.readText().removePrefix(HEADER)
            return body.split("\n").filter { it.isNotBlank() }.map { it.split("\t") }
        }

        /** For every distinct position, returns the state whose probability is the highest. */
        private fun topStateByPosition(rows: List<List<String>>): Map<String, String> {
            return rows.groupBy { it[1] }
                .mapValues { (_, group) -> group.maxByOrNull { it[3].toDouble() }!![2] }
        }
    }

    @Test
    fun testCliktParams() {
        // Missing both --path-keyfile and --read-file
        val noInput = ImputeBinProbabilities().test("--output-dir $tempTestDir")
        assertEquals(1, noInput.statusCode)
        assertTrue(
            noInput.stderr.contains("--path-keyfile") && noInput.stderr.contains("--read-file"),
            "Expected missing-input error but got: ${noInput.stderr}"
        )

        // Missing --output-dir
        val noOutputDir = ImputeBinProbabilities().test("--read-file someFile.ps4g")
        assertEquals(1, noOutputDir.statusCode)
        assertTrue(
            noOutputDir.stderr.contains("missing option --output-dir"),
            "Expected missing-output-dir error but got: ${noOutputDir.stderr}"
        )

        // Invalid --impute-type value
        val badImputeType = ImputeBinProbabilities().test(
            "--read-file someFile.ps4g --output-dir $tempTestDir --impute-type invalid"
        )
        assertEquals(1, badImputeType.statusCode)
        assertTrue(
            badImputeType.stderr.contains("impute-type"),
            "Expected impute-type error but got: ${badImputeType.stderr}"
        )

        // Invalid --prob-correct value (not between 0.5 and 1.0)
        val badProbCorrectValue = ImputeBinProbabilities().test(
            "--read-file someFile.ps4g --output-dir $tempTestDir --prob-correct 0.0"
        )
        assertEquals(1, badProbCorrectValue.statusCode)
        assertTrue(
            badProbCorrectValue.stderr.contains("prob-correct"),
            "Expected impute-type error but got: ${badProbCorrectValue.stderr}"
        )

        // Invalid --prob-switch value (not between 0 and 1 exclusive)
        val badProbSwitchValue = ImputeBinProbabilities().test(
            "--read-file someFile.ps4g --output-dir $tempTestDir --prob-switch 0.0"
        )
        assertEquals(1, badProbSwitchValue.statusCode)
        assertTrue(
            badProbSwitchValue.stderr.contains("prob-switch"),
            "Expected prob-switch error but got: ${badProbSwitchValue.stderr}"
        )

        // Invalid --prob-switch-distance value (not positive)
        val badDistanceValue = ImputeBinProbabilities().test(
            "--read-file someFile.ps4g --output-dir $tempTestDir --prob-switch-distance 0"
        )
        assertEquals(1, badDistanceValue.statusCode)
        assertTrue(
            badDistanceValue.stderr.contains("prob-switch-distance"),
            "Expected prob-switch-distance error but got: ${badDistanceValue.stderr}"
        )

        // --prob-same and --inbreed-coef were replaced by --prob-switch and the uniform initial distribution
        for (removed in listOf("--prob-same 0.9999", "--inbreed-coef 0.5")) {
            val result = ImputeBinProbabilities().test(
                "--read-file someFile.ps4g --output-dir $tempTestDir $removed"
            )
            assertEquals(1, result.statusCode, "$removed should no longer be accepted")
        }
    }

    @Test
    fun testHaploidProbabilities() {
        // Almost all reads support gamete 0 (lineA:0). A single low-count read hits gamete 1 so
        // that MostLikelyPs4gParents can still select two parents (required when --n-parents > 0).
        // The posterior should favor lineA:0 at every position.
        val gametes = mapOf(
            SampleGamete("lineA", 0) to 0,
            SampleGamete("lineB", 0) to 1
        )
        val ps4gData = (1..5).map { bin ->
            PS4GData(listOf(0), Position("chr1", bin), 50)
        } + PS4GData(listOf(1), Position("chr1", 1), 1)

        val ps4gFile = "$tempTestDir/haploid.ps4g"
        createPs4gFile(ps4gFile, gametes, ps4gData)
        val keyFile = "$tempTestDir/haploidKey.txt"
        createKeyFile(keyFile, "haploidSample", ps4gFile)

        val outputDir = "$tempTestDir/haploidOut/"
        val result = ImputeBinProbabilities().test(
            "--path-keyfile $keyFile --output-dir $outputDir --n-parents 2 " +
                    "--prob-correct 0.99 --bin-size 1"
        )
        assertEquals(0, result.statusCode, "Command failed:\n${result.stderr}")

        val outFile = File("$outputDir/haploidSample_imputed_probabilities.txt")
        assertTrue(outFile.exists(), "Output probabilities file was not created")
        assertTrue(outFile.readText().startsWith(HEADER), "Output file should start with the column header")

        val rows = readProbabilityRows(outFile)
        assertTrue(rows.isNotEmpty(), "Expected at least one probability row")

        // Every reported state name is one of the two haploid parents.
        rows.forEach { row ->
            assertEquals("chr1", row[0])
            assertTrue(row[2] == "lineA:0" || row[2] == "lineB:0", "Unexpected state ${row[2]}")
        }

        // All five bins are present (start = binSize * bin = bin, with bin-size 1).
        val topState = topStateByPosition(rows)
        assertEquals(setOf("1", "2", "3", "4", "5"), topState.keys)
        topState.forEach { (position, state) ->
            assertEquals("lineA:0", state, "Expected lineA:0 to dominate at position $position")
        }

        // Probabilities are valid values in [0, 1].
        rows.forEach { row ->
            val prob = row[3].toDouble()
            assertTrue(prob in 0.0..1.0, "Probability ${row[3]} out of range")
        }
    }

    @Test
    fun testHaploidProbabilitiesDefaultAllParents() {
        // With --n-parents omitted (default 0) the full gamete set is used and the initial-state
        // distribution is sized from the actual parent count, not the nParents option. Every read
        // supports gamete 0, so lineA:0 should dominate at every position.
        val gametes = mapOf(
            SampleGamete("lineA", 0) to 0,
            SampleGamete("lineB", 0) to 1
        )
        val ps4gData = (1..4).map { bin ->
            PS4GData(listOf(0), Position("chr1", bin), 50)
        }

        val ps4gFile = "$tempTestDir/allParents.ps4g"
        createPs4gFile(ps4gFile, gametes, ps4gData)
        val keyFile = "$tempTestDir/allParentsKey.txt"
        createKeyFile(keyFile, "allParentsSample", ps4gFile)

        val outputDir = "$tempTestDir/allParentsOut/"
        val result = ImputeBinProbabilities().test(
            "--path-keyfile $keyFile --output-dir $outputDir " +
                    "--prob-correct 0.99 --bin-size 1"
        )
        assertEquals(0, result.statusCode, "Command failed:\n${result.stderr}")

        val rows = readProbabilityRows(File("$outputDir/allParentsSample_imputed_probabilities.txt"))
        assertTrue(rows.isNotEmpty(), "Expected at least one probability row")
        val topState = topStateByPosition(rows)
        assertEquals(setOf("1", "2", "3", "4"), topState.keys)
        topState.forEach { (position, state) ->
            assertEquals("lineA:0", state, "Expected lineA:0 to dominate at position $position")
        }
    }

    @Test
    fun testDiploidProbabilities() {
        // Reads mostly hit gamete 0 alone, so the dominant diploid state should be the homozygote
        // (lineA:0, lineA:0): under the gameteset emission each read that hits only lineA:0 counts
        // half as much toward a heterozygote with lineA:0 as toward the homozygote.
        val gametes = mapOf(
            SampleGamete("lineA", 0) to 0,
            SampleGamete("lineB", 0) to 1
        )
        val ps4gData = (1..5).map { bin ->
            PS4GData(listOf(0), Position("chr1", bin), 50)
        } + PS4GData(listOf(1), Position("chr1", 1), 1)

        val ps4gFile = "$tempTestDir/diploid.ps4g"
        createPs4gFile(ps4gFile, gametes, ps4gData)
        val keyFile = "$tempTestDir/diploidKey.txt"
        createKeyFile(keyFile, "diploidSample", ps4gFile)

        val outputDir = "$tempTestDir/diploidOut/"
        val result = ImputeBinProbabilities().test(
            "--path-keyfile $keyFile --output-dir $outputDir --impute-type diploid --n-parents 2 " +
                    "--prob-correct 0.99 --bin-size 1"
        )
        assertEquals(0, result.statusCode, "Command failed:\n${result.stderr}")

        val outFile = File("$outputDir/diploidSample_imputed_probabilities.txt")
        assertTrue(outFile.exists(), "Output probabilities file was not created")

        val rows = readProbabilityRows(outFile)
        assertTrue(rows.isNotEmpty(), "Expected at least one probability row")

        // Diploid state names are ordered pairs of parent names.
        rows.forEach { row ->
            assertTrue(row[2].startsWith("(") && row[2].endsWith(")"), "Unexpected diploid state ${row[2]}")
        }

        val topState = topStateByPosition(rows)
        assertEquals(setOf("1", "2", "3", "4", "5"), topState.keys)
        topState.forEach { (position, state) ->
            assertEquals("(lineA:0,lineA:0)", state, "Expected homozygous lineA:0 to dominate at position $position")
        }
    }

    /**
     * Writes a two-founder recombinant line: bins 1-10 carry reads for lineA:0 alone and bins 11-20
     * for lineB:0 alone, a single homozygous breakpoint. Returns the key file.
     */
    private fun createBreakpointKeyFile(name: String): String {
        val gametes = mapOf(
            SampleGamete("lineA", 0) to 0,
            SampleGamete("lineB", 0) to 1
        )
        val ps4gData = (1..10).map { bin -> PS4GData(listOf(0), Position("chr1", bin), 3) } +
                (11..20).map { bin -> PS4GData(listOf(1), Position("chr1", bin), 3) }
        val ps4gFile = "$tempTestDir/$name.ps4g"
        createPs4gFile(ps4gFile, gametes, ps4gData)
        val keyFile = "$tempTestDir/${name}Key.txt"
        createKeyFile(keyFile, name, ps4gFile)
        return keyFile
    }

    /** Total posterior on heterozygous states over every bin, from a run with --min-prob-ratio 0. */
    private fun heterozygousMass(rows: List<List<String>>): Double = rows.filter { row ->
        val (first, second) = row[2].removeSurrounding("(", ")").split(",")
        first != second
    }.sumOf { it[3].toDouble() }

    @Test
    fun testSelfingGenerations() {
        // A homozygous breakpoint in a selfed line. The selfing model calls each side homozygous, and
        // puts far less weight on heterozygous states than the independent-haplotype model, where
        // (A, A) -> (B, B) costs two switches and is often drawn through a heterozygous state.
        val keyFile = createBreakpointKeyFile("selfing")
        val common = "--path-keyfile $keyFile --impute-type diploid --n-parents 2 --prob-correct 0.9 " +
                "--bin-size 100000 --prob-switch 0.2 --min-prob-ratio 0"

        val selfedDir = "$tempTestDir/selfingOut/"
        val selfed = ImputeBinProbabilities().test("$common --output-dir $selfedDir --cross-type inbred --selfing-generations 5")
        assertEquals(0, selfed.statusCode, "Command failed:\n${selfed.stderr}")
        val selfedRows = readProbabilityRows(File("$selfedDir/selfing_imputed_probabilities.txt"))

        val independentDir = "$tempTestDir/independentOut/"
        val independent = ImputeBinProbabilities().test("$common --output-dir $independentDir")
        assertEquals(0, independent.statusCode, "Command failed:\n${independent.stderr}")
        val independentRows = readProbabilityRows(File("$independentDir/selfing_imputed_probabilities.txt"))

        // every bin's posteriors are a distribution over the four ordered pairs
        selfedRows.groupBy { it[1] }.forEach { (position, group) ->
            assertEquals(4, group.size, "position $position")
            assertEquals(1.0, group.sumOf { it[3].toDouble() }, 1e-9, "position $position")
        }

        val top = topStateByPosition(selfedRows)
        for (bin in 1..10) assertEquals("(lineA:0,lineA:0)", top[(bin * 100000).toString()], "bin $bin")
        for (bin in 11..20) assertEquals("(lineB:0,lineB:0)", top[(bin * 100000).toString()], "bin $bin")

        val selfedHet = heterozygousMass(selfedRows)
        val independentHet = heterozygousMass(independentRows)
        assertTrue(selfedHet < independentHet / 2,
            "selfing heterozygous mass $selfedHet should be well below the independent model's $independentHet")
    }

    @Test
    fun testCrossTypeIsRefusedWhereItCannotApply() {
        val keyFile = createBreakpointKeyFile("selfingRefused")
        val base = "--path-keyfile $keyFile --output-dir $tempTestDir/selfingRefusedOut/"
        fun refused(options: String, message: String) {
            val result = ImputeBinProbabilities().test("$base $options")
            assertEquals(1, result.statusCode, options)
            assertTrue(result.stderr.contains(message), "$options: ${result.stderr}")
        }
        refused("--impute-type haploid --cross-type inbred --selfing-generations 5", "diploid paths only")
        // the earlier form, with no cross type, is refused
        refused("--impute-type diploid --n-parents 2 --selfing-generations 5", "needs --cross-type")
        refused("--impute-type diploid --cross-type inbred --selfing-generations 0", "at least 1")
        refused("--impute-type diploid --cross-type inbred --selfing-generations 5 --n-parents 9",
            "set it to 2, not 9")
        // the file has two gametes, too few for a heterozygous cross
        refused("--impute-type diploid --cross-type heterozygous --selfing-generations 0",
            "needs 4 parent gametes, but the ps4g file has 2")
    }

    @Test
    fun testHeterozygousCross() {
        // A heterozygous F1 of P1 = (P1:0, P1:1) and P2 = (P2:0, P2:1): bins 1-20 are (P1:0, P2:0),
        // bins 21-40 (P1:1, P2:0), bins 41-60 (P1:1, P2:1). Each parent's gametes are not adjacent in
        // sorted order, so the right pairing has to be found.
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
        val ps4gFile = "$tempTestDir/hetF1.ps4g"
        createPs4gFile(ps4gFile, gametes, ps4gData)
        val keyFile = "$tempTestDir/hetF1Key.txt"
        createKeyFile(keyFile, "hetF1", ps4gFile)

        val outputDir = "$tempTestDir/hetF1Out/"
        val result = ImputeBinProbabilities().test("--path-keyfile $keyFile --output-dir $outputDir " +
                "--impute-type diploid --cross-type heterozygous --selfing-generations 0 --prob-correct 0.99 " +
                "--bin-size 100000 --prob-switch 0.04 --min-prob-ratio 0")
        assertEquals(0, result.statusCode, "Command failed:\n${result.stderr}")
        val rows = readProbabilityRows(File("$outputDir/hetF1_imputed_probabilities.txt"))

        // posteriors over the 16 ordered pairs, summing to one; a state with probability 0 is not written
        rows.groupBy { it[1] }.forEach { (position, group) ->
            assertTrue(group.size in 1..16, "position $position")
            assertEquals(1.0, group.sumOf { it[3].toDouble() }, 1e-9, "position $position")
        }
        val top = topStateByPosition(rows)
        for (bin in 1..20) assertEquals("(P1:0,P2:0)", top[(bin * 100000).toString()], "bin $bin")
        for (bin in 21..40) assertEquals("(P1:1,P2:0)", top[(bin * 100000).toString()], "bin $bin")
        for (bin in 41..60) assertEquals("(P1:1,P2:1)", top[(bin * 100000).toString()], "bin $bin")

        // An F1 cannot carry both gametes of one parent, or P2's gamete first, under the right pairing.
        val impossible = rows.filter { row ->
            val (first, second) = row[2].removeSurrounding("(", ")").split(",")
            !(first.startsWith("P1") && second.startsWith("P2"))
        }.sumOf { it[3].toDouble() }
        assertEquals(0.0, impossible, 1e-12)
    }

    @Test
    fun testMinProbRatioSuppressesAllRows() {
        // A min-prob-ratio greater than 1 means no state can exceed maxProb * ratio, so no data
        // rows are written and the file contains only the header.
        val gametes = mapOf(
            SampleGamete("lineA", 0) to 0,
            SampleGamete("lineB", 0) to 1
        )
        val ps4gData = (1..3).map { bin ->
            PS4GData(listOf(0), Position("chr1", bin), 50)
        } + PS4GData(listOf(1), Position("chr1", 1), 1)

        val ps4gFile = "$tempTestDir/minprob.ps4g"
        createPs4gFile(ps4gFile, gametes, ps4gData)
        val keyFile = "$tempTestDir/minprobKey.txt"
        createKeyFile(keyFile, "minprobSample", ps4gFile)

        val outputDir = "$tempTestDir/minprobOut/"
        val result = ImputeBinProbabilities().test(
            "--path-keyfile $keyFile --output-dir $outputDir --n-parents 2 " +
                    "--prob-correct 0.99 --min-prob-ratio 1.1 --bin-size 1"
        )
        assertEquals(0, result.statusCode, "Command failed:\n${result.stderr}")

        val outFile = File("$outputDir/minprobSample_imputed_probabilities.txt")
        assertTrue(outFile.exists(), "Output probabilities file was not created")
        assertEquals(HEADER, outFile.readText(), "Expected only the header when min-prob-ratio > 1")
        assertTrue(readProbabilityRows(outFile).isEmpty(), "Expected no data rows")
    }

    @Test
    fun testMultiContig() {
        // chr1 reads support gamete 0, chr2 reads support gamete 1. Each contig should be imputed
        // independently, and the pooled read counts let MostLikelyPs4gParents pick both parents.
        val gametes = mapOf(
            SampleGamete("lineA", 0) to 0,
            SampleGamete("lineB", 0) to 1
        )
        val ps4gData = (1..3).map { bin -> PS4GData(listOf(0), Position("chr1", bin), 50) } +
                (1..3).map { bin -> PS4GData(listOf(1), Position("chr2", bin), 50) }

        val ps4gFile = "$tempTestDir/multi.ps4g"
        createPs4gFile(ps4gFile, gametes, ps4gData)
        val keyFile = "$tempTestDir/multiKey.txt"
        createKeyFile(keyFile, "multiSample", ps4gFile)

        val outputDir = "$tempTestDir/multiOut/"
        val result = ImputeBinProbabilities().test(
            "--path-keyfile $keyFile --output-dir $outputDir --n-parents 2 " +
                    "--prob-correct 0.99 --bin-size 1"
        )
        assertEquals(0, result.statusCode, "Command failed:\n${result.stderr}")

        val rows = readProbabilityRows(File("$outputDir/multiSample_imputed_probabilities.txt"))
        val contigs = rows.map { it[0] }.toSet()
        assertEquals(setOf("chr1", "chr2"), contigs, "Both contigs should appear in the output")

        // chr1 should be dominated by lineA:0 and chr2 by lineB:0.
        val chr1Top = topStateByPosition(rows.filter { it[0] == "chr1" })
        val chr2Top = topStateByPosition(rows.filter { it[0] == "chr2" })
        chr1Top.values.forEach { assertEquals("lineA:0", it) }
        chr2Top.values.forEach { assertEquals("lineB:0", it) }
    }

    @Test
    fun testAllContigsIncludedByDefault() {
        // Without --contigs-to-use every contig in the ps4g file is imputed, including scaffold
        // contigs, which used to be dropped by a "scaf" name check.
        val ps4gFile = createContigFilterPs4gFile("scaf.ps4g")
        val keyFile = "$tempTestDir/scafKey.txt"
        createKeyFile(keyFile, "scafSample", ps4gFile)

        val outputDir = "$tempTestDir/scafOut/"
        val result = ImputeBinProbabilities().test(
            "--path-keyfile $keyFile --output-dir $outputDir --n-parents 2 " +
                    "--prob-correct 0.99 --bin-size 1"
        )
        assertEquals(0, result.statusCode, "Command failed:\n${result.stderr}")

        val rows = readProbabilityRows(File("$outputDir/scafSample_imputed_probabilities.txt"))
        assertTrue(rows.isNotEmpty(), "Expected data rows")
        assertEquals(setOf("chr1", "chr2", "scaf1"), rows.map { it[0] }.toSet())
    }

    @Test
    fun testContigsToUseCommaSeparatedList() {
        // --contigs-to-use restricts imputation to the listed contigs; the others produce no output.
        val ps4gFile = createContigFilterPs4gFile("contigList.ps4g")
        val keyFile = "$tempTestDir/contigListKey.txt"
        createKeyFile(keyFile, "contigListSample", ps4gFile)

        val outputDir = "$tempTestDir/contigListOut/"
        val result = ImputeBinProbabilities().test(
            "--path-keyfile $keyFile --output-dir $outputDir --n-parents 2 " +
                    "--prob-correct 0.99 --bin-size 1 --contigs-to-use chr1,chr2"
        )
        assertEquals(0, result.statusCode, "Command failed:\n${result.stderr}")

        val rows = readProbabilityRows(File("$outputDir/contigListSample_imputed_probabilities.txt"))
        assertEquals(setOf("chr1", "chr2"), rows.map { it[0] }.toSet(), "scaf1 should be filtered out")

        // The retained contigs are still imputed correctly: chr1 reads support lineA:0 and chr2
        // reads support lineB:0.
        topStateByPosition(rows.filter { it[0] == "chr1" }).values.forEach { assertEquals("lineA:0", it) }
        topStateByPosition(rows.filter { it[0] == "chr2" }).values.forEach { assertEquals("lineB:0", it) }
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
        val result = ImputeBinProbabilities().test(
            "--path-keyfile $keyFile --output-dir $outputDir --n-parents 2 " +
                    "--prob-correct 0.99 --bin-size 1 --contigs-to-use $contigFile"
        )
        assertEquals(0, result.statusCode, "Command failed:\n${result.stderr}")

        val rows = readProbabilityRows(File("$outputDir/contigFileSample_imputed_probabilities.txt"))
        assertEquals(setOf("chr1", "scaf1"), rows.map { it[0] }.toSet())
    }

    @Test
    fun testContigsToUseRestrictsParentSelection() {
        // The parent set is chosen from the filtered reader, so MostLikelyPs4gParents only counts
        // reads on the requested contigs. Only chr2 is requested, and all of its reads support
        // lineB:0, so lineB:0 must dominate everywhere in the output.
        val ps4gFile = createContigFilterPs4gFile("parentFilter.ps4g")
        val keyFile = "$tempTestDir/parentFilterKey.txt"
        createKeyFile(keyFile, "parentFilterSample", ps4gFile)

        val outputDir = "$tempTestDir/parentFilterOut/"
        val result = ImputeBinProbabilities().test(
            "--path-keyfile $keyFile --output-dir $outputDir " +
                    "--prob-correct 0.99 --bin-size 1 --contigs-to-use chr2"
        )
        assertEquals(0, result.statusCode, "Command failed:\n${result.stderr}")

        val rows = readProbabilityRows(File("$outputDir/parentFilterSample_imputed_probabilities.txt"))
        assertTrue(rows.isNotEmpty(), "Expected data rows for chr2")
        assertEquals(setOf("chr2"), rows.map { it[0] }.toSet())
        topStateByPosition(rows).values.forEach { assertEquals("lineB:0", it) }
    }

    @Test
    fun testContigsToUseMatchingNoContigs() {
        // A contig list that matches nothing in the ps4g file leaves the reader empty, so only the
        // header is written.
        val ps4gFile = createContigFilterPs4gFile("noMatch.ps4g")
        val keyFile = "$tempTestDir/noMatchKey.txt"
        createKeyFile(keyFile, "noMatchSample", ps4gFile)

        val outputDir = "$tempTestDir/noMatchOut/"
        val result = ImputeBinProbabilities().test(
            "--path-keyfile $keyFile --output-dir $outputDir " +
                    "--prob-correct 0.99 --bin-size 1 --contigs-to-use chr99"
        )
        assertEquals(0, result.statusCode, "Command failed:\n${result.stderr}")

        val outFile = File("$outputDir/noMatchSample_imputed_probabilities.txt")
        assertEquals(HEADER, outFile.readText(), "Expected only the header when no contig matches")
    }

    @Test
    fun testBinSizeScalesPosition() {
        // The reported position column equals binSize * bin index. With bin-size 100 and bins
        // 1..3, the positions should be 100, 200, 300.
        val gametes = mapOf(
            SampleGamete("lineA", 0) to 0,
            SampleGamete("lineB", 0) to 1
        )
        val ps4gData = (1..3).map { bin -> PS4GData(listOf(0), Position("chr1", bin), 50) } +
                PS4GData(listOf(1), Position("chr1", 1), 1)

        val ps4gFile = "$tempTestDir/binsize.ps4g"
        createPs4gFile(ps4gFile, gametes, ps4gData)
        val keyFile = "$tempTestDir/binsizeKey.txt"
        createKeyFile(keyFile, "binsizeSample", ps4gFile)

        val outputDir = "$tempTestDir/binsizeOut/"
        val result = ImputeBinProbabilities().test(
            "--path-keyfile $keyFile --output-dir $outputDir --n-parents 2 " +
                    "--prob-correct 0.99 --bin-size 100"
        )
        assertEquals(0, result.statusCode, "Command failed:\n${result.stderr}")

        val rows = readProbabilityRows(File("$outputDir/binsizeSample_imputed_probabilities.txt"))
        val positions = rows.map { it[1] }.toSet()
        assertEquals(setOf("100", "200", "300"), positions, "Positions should be binSize * bin index")
    }

    @Test
    fun testReadFileOptionDerivesSampleName() {
        // When --read-file is used instead of a key file, the sample name is derived from the
        // file name, so the output file is named <fileName>_imputed_probabilities.txt.
        val gametes = mapOf(
            SampleGamete("lineA", 0) to 0,
            SampleGamete("lineB", 0) to 1
        )
        val ps4gData = (1..3).map { bin -> PS4GData(listOf(0), Position("chr1", bin), 50) } +
                PS4GData(listOf(1), Position("chr1", 1), 1)

        val ps4gFile = "$tempTestDir/readFileSample.ps4g"
        createPs4gFile(ps4gFile, gametes, ps4gData)

        val outputDir = "$tempTestDir/readFileOut/"
        val result = ImputeBinProbabilities().test(
            "--read-file $ps4gFile --output-dir $outputDir --n-parents 2 " +
                    "--prob-correct 0.99 --bin-size 1"
        )
        assertEquals(0, result.statusCode, "Command failed:\n${result.stderr}")

        // ReadFiles derives the sample name from the file's base name (only fastq-style suffixes
        // are stripped, so the ".ps4g" extension remains part of the name).
        val outFile = File("$outputDir/readFileSample.ps4g_imputed_probabilities.txt")
        assertTrue(outFile.exists(), "Output file for --read-file sample was not created")
        assertTrue(readProbabilityRows(outFile).isNotEmpty(), "Expected data rows")
    }

    @Test
    fun testDiploidHeterozygousProbabilities() {
        // Every bin has reads that hit lineA:0 alone and reads that hit lineB:0 alone, which only a
        // heterozygote explains, so the two ordered heterozygous states together should carry
        // nearly all the probability at every bin.
        val gametes = mapOf(
            SampleGamete("lineA", 0) to 0,
            SampleGamete("lineB", 0) to 1
        )
        val ps4gData = (1..5).flatMap { bin ->
            listOf(PS4GData(listOf(0), Position("chr1", bin), 10), PS4GData(listOf(1), Position("chr1", bin), 10))
        }

        val ps4gFile = "$tempTestDir/het.ps4g"
        createPs4gFile(ps4gFile, gametes, ps4gData)
        val keyFile = "$tempTestDir/hetKey.txt"
        createKeyFile(keyFile, "hetSample", ps4gFile)

        val outputDir = "$tempTestDir/hetOut/"
        val result = ImputeBinProbabilities().test(
            "--path-keyfile $keyFile --output-dir $outputDir --impute-type diploid --n-parents 2 " +
                    "--min-prob-ratio 0 --bin-size 1"
        )
        assertEquals(0, result.statusCode, "Command failed:\n${result.stderr}")

        val rows = readProbabilityRows(File("$outputDir/hetSample_imputed_probabilities.txt"))
        assertEquals(setOf("1", "2", "3", "4", "5"), rows.map { it[1] }.toSet())
        rows.groupBy { it[1] }.forEach { (position, group) ->
            assertEquals(1.0, group.sumOf { it[3].toDouble() }, 1e-9, "Posteriors should sum to 1 at $position")
            val het = group.filter { it[2] == "(lineA:0,lineB:0)" || it[2] == "(lineB:0,lineA:0)" }
                .sumOf { it[3].toDouble() }
            assertTrue(het > 0.99, "Expected a heterozygote at position $position, got $het")
        }
    }

    @Test
    fun testPresenceFileKeepsHeterozygoteWhereFounderIsAbsent() {
        // A lineA:0/lineB:0 heterozygote throughout, but lineB:0 has no sequence in bins 20-39, so
        // every read there hits lineA:0 alone. Without a presence table that run of one-sided reads
        // outweighs two switches and the posterior moves to the lineA:0 homozygote; with lineB:0
        // flagged absent in that window the two states tie and the heterozygote is kept.
        val gametes = mapOf(
            SampleGamete("lineA", 0) to 0,
            SampleGamete("lineB", 0) to 1
        )
        val ps4gData = (1..59).flatMap { bin ->
            val position = Position("chr1", bin)
            if (bin in 20..39) listOf(PS4GData(listOf(0), position, 20))
            else listOf(PS4GData(listOf(0), position, 5), PS4GData(listOf(1), position, 5))
        }
        val ps4gFile = "$tempTestDir/pav.ps4g"
        createPs4gFile(ps4gFile, gametes, ps4gData)
        val keyFile = "$tempTestDir/pavKey.txt"
        createKeyFile(keyFile, "pavSample", ps4gFile)

        // windows of 20 bp at --bin-size 1: lineB:0 is absent from window 1 (bins 20-39) only
        val taxa = listOf("lineA:0", "lineB:0")
        val presence = FloatArray(3 * taxa.size) { 1.0f }.also { it[1 * taxa.size + 1] = 0.0f }
        val presenceFile = File("$tempTestDir/pav_presence.bin")
        BuildPresenceTable().writeTable(presenceFile, 20, taxa,
            listOf(BuildPresenceTable.ChromBlock("chr1", 3, presence)))

        fun hetProbability(extraOptions: String, outputDir: String): Map<String, Double> {
            val result = ImputeBinProbabilities().test(
                "--path-keyfile $keyFile --output-dir $outputDir --impute-type diploid --n-parents 2 " +
                        "--min-prob-ratio 0 --bin-size 1 $extraOptions"
            )
            assertEquals(0, result.statusCode, "Command failed:\n${result.stderr}")
            return readProbabilityRows(File("$outputDir/pavSample_imputed_probabilities.txt"))
                .filter { it[2] == "(lineA:0,lineB:0)" || it[2] == "(lineB:0,lineA:0)" }
                .groupBy { it[1] }
                .mapValues { (_, group) -> group.sumOf { it[3].toDouble() } }
        }

        val uncorrected = hetProbability("", "$tempTestDir/pavOffOut/")
        val corrected = hetProbability("--presence-file ${presenceFile.path}", "$tempTestDir/pavOnOut/")
        for (bin in listOf("10", "50")) {
            assertTrue(uncorrected[bin]!! > 0.99, "Expected a heterozygote at $bin without the table")
            assertTrue(corrected[bin]!! > 0.99, "Expected a heterozygote at $bin with the table")
        }
        for (bin in listOf("25", "30", "35")) {
            assertTrue(uncorrected[bin]!! < 0.01, "Expected the lineA:0 homozygote at $bin without the table")
            assertTrue(corrected[bin]!! > 0.99, "Expected the heterozygote kept at $bin with the table")
        }

        // --pav-damping 0 turns the correction off
        val undamped = hetProbability("--presence-file ${presenceFile.path} --pav-damping 0",
            "$tempTestDir/pavZeroOut/")
        assertTrue(undamped["30"]!! < 0.01, "Expected no correction at --pav-damping 0")
    }

    @Test
    fun testPosteriorsAgreeWithImputePathFromPs4g() {
        // Both commands run the same model, so the genotype with the highest posterior should be the
        // genotype on the Viterbi path at each bin. Bins 1-20 are lineA:0, 21-30 heterozygous and
        // 31-50 lineB:0, 40 bins apart at a realistic bin size so the distance-scaled switch is used.
        // Each bin also has reads that hit every gamete, so lineC:0 is a candidate the reads never favor.
        val gametes = mapOf(
            SampleGamete("lineA", 0) to 0,
            SampleGamete("lineB", 0) to 1,
            SampleGamete("lineC", 0) to 2
        )
        val ps4gData = (1..50).flatMap { bin ->
            val position = Position("chr1", bin * 40)
            when {
                bin <= 20 -> listOf(PS4GData(listOf(0), position, 6))
                bin <= 30 -> listOf(PS4GData(listOf(0), position, 3), PS4GData(listOf(1), position, 3))
                else -> listOf(PS4GData(listOf(1), position, 6))
            } + PS4GData(listOf(0, 1, 2), position, 2)
        }

        val ps4gFile = "$tempTestDir/agree.ps4g"
        createPs4gFile(ps4gFile, gametes, ps4gData)
        val keyFile = "$tempTestDir/agreeKey.txt"
        createKeyFile(keyFile, "agreeSample", ps4gFile)

        val probabilityDir = "$tempTestDir/agreeProbabilities/"
        val pathDir = "$tempTestDir/agreePath/"
        val common = "--path-keyfile $keyFile --n-parents 3 --prob-switch 1e-6 --bin-size 256"
        val probabilityResult = ImputeBinProbabilities().test("$common --output-dir $probabilityDir --impute-type diploid")
        assertEquals(0, probabilityResult.statusCode, "Command failed:\n${probabilityResult.stderr}")
        val pathResult = ImputePathFromPs4g().test("$common --output-dir $pathDir --path-type diploid --expand-bins")
        assertEquals(0, pathResult.statusCode, "Command failed:\n${pathResult.stderr}")

        // (start, unordered genotype) records of the per-bin Viterbi BED, in order. Records are cut at
        // the midpoints between bins (see pathToIntervals), so a bin's call is in the last record
        // starting at or before it.
        val viterbi = File("$pathDir/agreeSample_imputed_path.bed").readLines().drop(1).map { line ->
            val fields = line.split("\t")
            Pair(fields[1].toInt(), setOf(fields[3], fields[4]))
        }
        assertEquals(50, viterbi.size)
        val rows = readProbabilityRows(File("$probabilityDir/agreeSample_imputed_probabilities.txt"))
        val posterior = topStateByPosition(rows).mapValues { (_, state) ->
            state.removePrefix("(").removeSuffix(")").split(",").toSet()
        }
        assertEquals(50, posterior.size)
        posterior.forEach { (position, genotype) ->
            val record = viterbi.last { position.toInt() >= it.first }
            assertEquals(record.second, genotype, "Genotype at $position")
        }
        assertEquals(setOf("lineA:0"), posterior[(10 * 40 * 256).toString()])
        assertEquals(setOf("lineA:0", "lineB:0"), posterior[(25 * 40 * 256).toString()])
        assertEquals(setOf("lineB:0"), posterior[(40 * 40 * 256).toString()])
    }
}
