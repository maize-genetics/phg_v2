package net.maizegenetics.phgv2.pathing.ropebwt

import com.github.ajalt.clikt.testing.test
import htsjdk.variant.vcf.VCFFileReader
import org.junit.jupiter.api.Assertions.*
import org.junit.jupiter.api.Test
import org.junit.jupiter.api.io.TempDir
import java.io.File

/**
 * Uses the same fixtures as [ImputePathFromVcfTest], plus `panelHighDensity.vcf`: the same three
 * founders with `founderD` added, 98 sites against the path panel's 15. `founderA` still carries REF
 * everywhere and `founderB` ALT, so a sample assigned to a founder has a predictable output genotype at
 * every one of the dense panel's sites -- which is the whole point being tested, that the output carries
 * the dense panel's sites rather than the sample's.
 */
class ImputeVcfFromVcfTest {

    private val testDir = "data/test/imputeVcfTests"
    private val sampleVcf = "$testDir/sample.vcf"
    private val panelVcf = "$testDir/panel.vcf"
    private val densePanelVcf = "$testDir/panelHighDensity.vcf"

    private fun run(outputFile: File, vararg extra: String) =
        ImputeVcfFromVcf().test(
            "--to-impute-vcf $sampleVcf --panel-vcf $panelVcf " +
                    "--high-density-panel-vcf $densePanelVcf --output-file ${outputFile.absolutePath} " +
                    extra.joinToString(" ")
        )

    private fun genotypesOf(vcf: File, sample: String): List<String> =
        VCFFileReader(vcf, false).use { reader -> reader.map { it.getGenotype(sample).genotypeString } }

    private fun sitesOf(vcf: File): List<String> =
        VCFFileReader(vcf, false).use { reader -> reader.map { "${it.contig}:${it.start}" } }

    @Test
    fun theOutputCarriesTheDensePanelsSitesNotTheSamplesOwn(@TempDir dir: File) {
        val out = File(dir, "imputed.vcf")
        assertEquals(0, run(out).statusCode)
        assertEquals(sitesOf(File(densePanelVcf)), sitesOf(out),
            "raising density is the point: the dense panel's sites are the output's sites")
        assertEquals(98, sitesOf(out).size, "against the sample VCF's own 16")
    }

    @Test
    fun aSampleMatchingOneFounderGetsThatFoundersAllelesThroughout(@TempDir dir: File) {
        val out = File(dir, "imputed.vcf")
        assertEquals(0, run(out, "--extend-to-contig-ends").statusCode)
        // pureA is 0/0 at its 15 shared sites, which only founderA explains; founderA is REF at every
        // dense site, so every one of the 98 output genotypes must be homozygous REF. The flag is what
        // makes that "every": without it the dense sites outside the shared span are not called.
        val pureA = genotypesOf(out, "pureA")
        assertEquals(98, pureA.size)
        assertTrue(pureA.all { it == "A/A" || it == "G/G" },
            "pureA should be homozygous REF at every dense site: ${pureA.distinct()}")
        // pureB is the mirror image
        val pureB = genotypesOf(out, "pureB")
        assertTrue(pureB.all { it == "C/C" || it == "T/T" },
            "pureB should be homozygous ALT: ${pureB.distinct()}")
    }

    @Test
    fun aHeterozygousSampleComesOutHeterozygousAtEveryDenseSite(@TempDir dir: File) {
        val out = File(dir, "imputed.vcf")
        assertEquals(0, run(out, "--path-type diploid", "--extend-to-contig-ends").statusCode)
        val hetAB = genotypesOf(out, "hetAB")
        assertTrue(hetAB.all { it == "A/C" || it == "G/T" },
            "one REF and one ALT at every site: ${hetAB.distinct()}")
    }

    @Test
    fun aRecombinantSwitchesAllelesWhereItsPathSwitches(@TempDir dir: File) {
        val out = File(dir, "imputed.vcf")
        assertEquals(0, run(out).statusCode)
        // recomb follows founderA over chr1's first cluster and founderB over the second. The path's
        // boundary is the midpoint of 600 kb and 1.6 Mb, so dense sites below 1.1 Mb take founderA's
        // REF and those above take founderB's ALT.
        val byPosition = VCFFileReader(out, false).use { reader ->
            reader.filter { it.contig == "chr1" }
                .associate { it.start to it.getGenotype("recomb").genotypeString }
        }
        assertEquals("A/A", byPosition[500_000], "well before the boundary")
        assertEquals("A/A", byPosition[1_100_000 - 50_000], "the last dense site before it")
        assertEquals("C/C", byPosition[1_150_000], "the first dense site after it")
        assertEquals("C/C", byPosition[2_000_000], "well after")
    }

    @Test
    fun theSamplesAreTheOnesImputedNotThePanelFounders(@TempDir dir: File) {
        val out = File(dir, "imputed.vcf")
        assertEquals(0, run(out).statusCode)
        VCFFileReader(out, false).use { reader ->
            assertEquals(listOf("gappy", "hetAB", "pureA", "pureB", "recomb"),
                reader.fileHeader.sampleNamesInOrder.sorted())
        }
    }

    // ------------------------------------------------------------------ intermediates

    @Test
    fun nothingIntermediateIsWrittenUnlessAsked(@TempDir dir: File) {
        val out = File(dir, "imputed.vcf")
        assertEquals(0, run(out).statusCode)
        assertEquals(listOf("imputed.vcf"), dir.listFiles()!!.map { it.name },
            "the output and nothing else")
    }

    @Test
    fun bedDirWritesThePathsAsWell(@TempDir dir: File) {
        val out = File(dir, "imputed.vcf")
        val beds = File(dir, "beds")
        assertEquals(0, run(out, "--bed-dir ${beds.absolutePath}").statusCode)
        assertEquals(
            listOf("gappy", "hetAB", "pureA", "pureB", "recomb").map { "${it}_imputed_path.bed" },
            beds.listFiles()!!.map { it.name }.sorted()
        )
        assertTrue(out.exists(), "and the VCF is still written")
    }

    @Test
    fun bedDirIsRefusedWithPosteriorGenotypes(@TempDir dir: File) {
        val out = File(dir, "imputed.vcf")
        val result = run(out, "--genotype-method posterior --bed-dir ${File(dir, "beds").absolutePath}")
        assertEquals(1, result.statusCode)
        assertTrue(result.stderr.contains("--bed-dir is not supported"), result.stderr)
        assertFalse(out.exists(), "nothing is written")
    }

    @Test
    fun optionsThatConflictWithTheGenotypeMethodAreRefused(@TempDir dir: File) {
        for ((options, message) in listOf(
            "--genotype-method posterior --keep-sample-calls" to
                    "--keep-sample-calls is not supported with --genotype-method posterior",
            "--genotype-method posterior --path-type haploid" to
                    "--genotype-method posterior supports --path-type diploid only",
            "--genotype-method posterior --cross-type heterozygous --selfing-generations 0" to
                    "--cross-type is not supported with --genotype-method posterior",
            "--genotype-method posterior --bed-dir ${File(dir, "beds").absolutePath}" to
                    "--bed-dir is not supported with --genotype-method posterior",
            "--write-genotype-probabilities" to
                    "--write-genotype-probabilities requires --genotype-method posterior",
            "--genotype-method viterbi --write-genotype-probabilities" to
                    "--write-genotype-probabilities requires --genotype-method posterior"
        )) {
            val out = File(dir, "imputed.vcf")
            val result = run(out, options)
            assertEquals(1, result.statusCode, "$options should be refused")
            assertTrue(result.stderr.contains(message), "$options: ${result.stderr}")
            assertFalse(out.exists(), "$options: nothing is written")
        }
        assertFalse(File(dir, "beds").exists(), "no bed directory is made")
    }

    @Test
    fun theSameOptionsAreAcceptedWithTheMethodTheyBelongTo(@TempDir dir: File) {
        for (options in listOf(
            "--genotype-method viterbi --keep-sample-calls --path-type haploid --bed-dir ${File(dir, "beds").absolutePath}",
            "--genotype-method posterior --path-type diploid --write-genotype-probabilities"
        )) {
            val out = File(dir, "imputed.vcf")
            val result = run(out, options)
            assertEquals(0, result.statusCode, "$options: ${result.stderr}")
            assertTrue(out.exists(), options)
            out.delete()
        }
    }

    @Test
    fun aConflictingOptionIsReportedBeforeThePanelsAreRead(@TempDir dir: File) {
        // The dense panel does not exist as a VCF at all; the option conflict is caught at parse time,
        // before either panel is opened.
        val notAVcf = File(dir, "notAVcf.vcf").apply { writeText("not a vcf\n") }
        val result = ImputeVcfFromVcf().test(
            "--to-impute-vcf $sampleVcf --panel-vcf $panelVcf --high-density-panel-vcf ${notAVcf.absolutePath} " +
                    "--output-file ${File(dir, "imputed.vcf").absolutePath} --genotype-method posterior --keep-sample-calls")
        assertEquals(1, result.statusCode)
        assertTrue(result.stderr.contains("--keep-sample-calls is not supported"), result.stderr)
    }

    @Test
    fun theChainedCommandMatchesRunningTheTwoStepsSeparately(@TempDir dir: File) {
        // The chained form must be a shortcut, not a second implementation. Run the two commands by
        // hand through a BED on disk and compare against the in-memory chain.
        val bedDir = File(dir, "bed").also { it.mkdirs() }
        assertEquals(0, ImputePathFromVcf().test(
            "--to-impute-vcf $sampleVcf --panel-vcf $panelVcf --path-type diploid " +
                    "--out-path-dir ${bedDir.absolutePath}").statusCode)
        val viaFiles = File(dir, "viaFiles.vcf")
        assertEquals(0, BedToVcf().test(
            "--bed-dir ${bedDir.absolutePath} --reference-panel-vcf $densePanelVcf " +
                    "--output-file ${viaFiles.absolutePath}").statusCode)

        val chained = File(dir, "chained.vcf")
        assertEquals(0, run(chained, "--path-type diploid").statusCode)

        assertEquals(viaFiles.readLines(), chained.readLines(),
            "the in-memory chain and the two-file route must agree line for line")
    }

    @Test
    fun theInMemoryPathAdapterAgreesWithReadingTheSameBed(@TempDir dir: File) {
        // pathsFromIntervals and readPath have to apply the same coordinate conversion, or a path would
        // land differently depending on whether it went through a file.
        val bedDir = File(dir, "bed").also { it.mkdirs() }
        assertEquals(0, ImputePathFromVcf().test(
            "--to-impute-vcf $sampleVcf --panel-vcf $panelVcf --path-type diploid " +
                    "--out-path-dir ${bedDir.absolutePath}").statusCode)
        val fromFiles = BedToVcf().readPaths(bedDir)

        val result = imputeFounderPaths(File(sampleVcf), File(panelVcf),
            VcfPathParameters(pathType = "diploid"))
        val fromMemory = BedToVcf().pathsFromIntervals(result.paths)

        assertEquals(fromFiles.keys.sorted(), fromMemory.keys.sorted())
        for (sample in fromFiles.keys) {
            for (contig in fromFiles[sample]!!.keys) {
                val viaFile = fromFiles[sample]!![contig]!!
                val viaMemory = fromMemory[sample]!![contig]!!
                for (position in listOf(1, 100_000, 600_000, 1_100_000, 2_100_000)) {
                    assertEquals(viaFile.get(position), viaMemory.get(position),
                        "$sample $contig:$position")
                }
            }
        }
    }

    @Test
    fun theOutputDeclaresTheDensePanelsContigs(@TempDir dir: File) {
        // Without ##contig lines bcftools warns at every contig and cannot convert the output to BCF.
        val out = File(dir, "imputed.vcf")
        assertEquals(0, run(out).statusCode)
        fun contigs(vcf: File) = VCFFileReader(vcf, false).use { reader ->
            reader.fileHeader.contigLines.map { "${it.id}:${it.genericFields["length"]}" }
        }
        assertEquals(listOf("chr1:3000000", "chr2:1000000"), contigs(File(densePanelVcf)))
        assertEquals(contigs(File(densePanelVcf)), contigs(out), "the dense panel's contigs, in its order")
    }

    @Test
    fun thePosteriorOutputDeclaresTheDensePanelsContigs(@TempDir dir: File) {
        val viterbi = File(dir, "viterbi.vcf")
        val posterior = File(dir, "posterior.vcf")
        assertEquals(0, run(viterbi).statusCode)
        assertEquals(0, run(posterior, "--genotype-method posterior").statusCode)
        fun contigs(vcf: File) = VCFFileReader(vcf, false).use { reader ->
            reader.fileHeader.contigLines.map { "${it.id}:${it.genericFields["length"]}" }
        }
        assertEquals(listOf("chr1:3000000", "chr2:1000000"), contigs(posterior))
        assertEquals(contigs(viterbi), contigs(posterior))
    }

    /** [densePanelVcf] without its ##contig lines, as plain text. */
    private fun densePanelWithoutContigLines(dir: File): File = File(dir, "denseNoContigs.vcf").also { file ->
        file.writeText(File(densePanelVcf).readLines().filterNot { it.startsWith("##contig") }.joinToString("\n") + "\n")
    }

    @Test
    fun aDensePanelWithoutContigLinesStillGivesAnOutputThatDeclaresItsContigs(@TempDir dir: File) {
        // bcftools needs the contigs declared to write BCF or build an index; with no lengths to copy,
        // the names alone are enough.
        val dense = densePanelWithoutContigLines(dir)
        for (method in listOf("viterbi", "posterior")) {
            val out = File(dir, "$method.vcf")
            val result = ImputeVcfFromVcf().test(
                "--to-impute-vcf $sampleVcf --panel-vcf $panelVcf --high-density-panel-vcf ${dense.absolutePath} " +
                        "--output-file ${out.absolutePath} --genotype-method $method")
            assertEquals(0, result.statusCode, result.stderr)
            val lines = VCFFileReader(out, false).use { it.fileHeader.contigLines }
            assertEquals(listOf("chr1", "chr2"), lines.map { it.id }, method)
            assertTrue(lines.all { it.genericFields["length"] == null }, "no length is made up")
        }
    }

    @Test
    fun contigNamesComeFromTheTabixIndexWhenThereIsOne(@TempDir dir: File) {
        val plain = densePanelWithoutContigLines(dir)
        val compressed = File(dir, "denseNoContigs.vcf.gz")
        htsjdk.samtools.util.BlockCompressedOutputStream(compressed).use { it.write(plain.readBytes()) }
        val index = htsjdk.tribble.index.IndexFactory.createIndex(compressed, htsjdk.variant.vcf.VCFCodec(),
            htsjdk.tribble.index.IndexFactory.IndexType.TABIX) as htsjdk.tribble.index.tabix.TabixIndex
        index.write(File(compressed.path + ".tbi"))
        fun contigNames(vcf: File) =
            VCFFileReader(vcf, false).use { outputContigLines(vcf, it.fileHeader) }.map { it.id }
        assertEquals(listOf("chr1", "chr2"), contigNames(compressed))
        assertEquals(listOf("chr1", "chr2"), contigNames(plain), "and from a scan without one")
        File(compressed.path + ".tbi").delete()
        assertEquals(listOf("chr1", "chr2"), contigNames(compressed), "and from a scan of the compressed file")
    }

    @Test
    fun anUnsortedDensePanelIsReportedRatherThanInterpolatedWrongly(@TempDir dir: File) {
        // Each sample's marker cursor only moves forward, so a site out of order would sit between the
        // wrong markers and get a PP above 1 without this check.
        val lines = File(densePanelVcf).readLines()
        val firstSite = lines.indexOfFirst { it.startsWith("chr1\t") }
        val unsorted = File(dir, "unsorted.vcf")
        unsorted.writeText((lines.take(firstSite) + lines[firstSite + 5] + lines.subList(firstSite, firstSite + 5) +
                lines.drop(firstSite + 6)).joinToString("\n") + "\n")
        val error = assertThrows(IllegalArgumentException::class.java) {
            ImputeVcfFromVcf().test(
                "--to-impute-vcf $sampleVcf --panel-vcf $panelVcf --high-density-panel-vcf ${unsorted.absolutePath} " +
                        "--output-file ${File(dir, "imputed.vcf").absolutePath} --genotype-method posterior")
        }
        assertTrue(error.message!!.contains("not coordinate sorted"), error.message)
    }

    // ------------------------------------------------------------------ validation

    @Test
    fun aFounderMissingFromTheDensePanelIsReportedBeforeAnyWork(@TempDir dir: File) {
        // Composition looks founders up by name and emits a no-call where one is absent, so a naming
        // mismatch would otherwise produce a whole VCF of no-calls with nothing to say why.
        val thin = File(dir, "thin.vcf")
        thin.writeText(
            """
            ##fileformat=VCFv4.2
            ##contig=<ID=chr1,length=3000000>
            ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
            #CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	founderA
            chr1	100000	.	A	C	.	.	.	GT	0
            """.trimIndent() + "\n"
        )
        val out = File(dir, "imputed.vcf")
        val result = ImputeVcfFromVcf().test(
            "--to-impute-vcf $sampleVcf --panel-vcf $panelVcf " +
                    "--high-density-panel-vcf ${thin.absolutePath} --output-file ${out.absolutePath}")
        assertEquals(1, result.statusCode)
        assertTrue(result.stderr.contains("founderB"), result.stderr)
        assertTrue(result.stderr.contains("must be a subset"), result.stderr)
        assertFalse(out.exists(), "and nothing is written")
    }

    @Test
    fun aDensePanelWithExtraFoundersIsFine(@TempDir dir: File) {
        // panelHighDensity.vcf carries founderD, which the path panel does not. A superset is allowed:
        // the extra founder is simply never asked for.
        val out = File(dir, "imputed.vcf")
        assertEquals(0, run(out).statusCode)
        assertTrue(out.exists())
    }

    @Test
    fun usingOnePanelForBothStepsWorks(@TempDir dir: File) {
        // Allowed, and nothing is gained -- the output has the path panel's own sites.
        val out = File(dir, "imputed.vcf")
        val result = ImputeVcfFromVcf().test(
            "--to-impute-vcf $sampleVcf --panel-vcf $panelVcf " +
                    "--high-density-panel-vcf $panelVcf --output-file ${out.absolutePath}")
        assertEquals(0, result.statusCode, result.stderr)
        assertEquals(15, sitesOf(out).size, "the path panel's own 15 sites")
    }

    @Test
    fun noSharedSitesIsReportedRatherThanWritingNoCalls(@TempDir dir: File) {
        // A sample and panel on different coordinates share nothing, which would otherwise compose into
        // a complete VCF of no-calls.
        val elsewhere = File(dir, "elsewhere.vcf")
        elsewhere.writeText(
            """
            ##fileformat=VCFv4.2
            ##contig=<ID=chr1,length=3000000>
            ##contig=<ID=chr2,length=1000000>
            ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
            #CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	founderA	founderB	founderC
            chr1	999999	.	A	C	.	.	.	GT	0	1	0
            """.trimIndent() + "\n"
        )
        val out = File(dir, "imputed.vcf")
        val result = ImputeVcfFromVcf().test(
            "--to-impute-vcf $sampleVcf --panel-vcf ${elsewhere.absolutePath} " +
                    "--high-density-panel-vcf $densePanelVcf --output-file ${out.absolutePath}")
        assertEquals(1, result.statusCode)
        assertTrue(result.stderr.contains("shared no sites"), result.stderr)
    }

    @Test
    fun testCliktParams(@TempDir dir: File) {
        val out = "${dir.path}/out.vcf"
        for ((missing, flag) in listOf(
            "--to-impute-vcf" to "--panel-vcf $panelVcf --high-density-panel-vcf $densePanelVcf --output-file $out",
            "--panel-vcf" to "--to-impute-vcf $sampleVcf --high-density-panel-vcf $densePanelVcf --output-file $out",
            "--high-density-panel-vcf" to "--to-impute-vcf $sampleVcf --panel-vcf $panelVcf --output-file $out",
            "--output-file" to "--to-impute-vcf $sampleVcf --panel-vcf $panelVcf --high-density-panel-vcf $densePanelVcf"
        )) {
            val result = ImputeVcfFromVcf().test(flag)
            assertEquals(1, result.statusCode, "$missing should be required")
            assertTrue(result.stderr.contains("missing option $missing"), result.stderr)
        }
    }

    @Test
    fun inbreedCoefIsNoLongerAnOptionAndThePathDefaultsToDiploid(@TempDir dir: File) {
        val refused = run(File(dir, "refused.vcf"), "--inbreed-coef 1.0")
        assertEquals(1, refused.statusCode)
        assertTrue(refused.stderr.contains("no such option"), refused.stderr)

        // With no --path-type the intermediate paths are diploid, five columns.
        val beds = File(dir, "beds")
        assertEquals(0, run(File(dir, "out.vcf"), "--bed-dir ${beds.absolutePath}").statusCode)
        assertEquals("chrom\tstart\tend\tparent1\tparent2",
            File(beds, "pureA_imputed_path.bed").readLines()[0])
    }

    @Test
    fun aPathClaimsNothingBeyondItsTerminalSites(@TempDir dir: File) {
        // The default. pathToIntervals is asymmetric -- its first interval starts at 0 while its last
        // ends at the last observation -- so both ends are corrected here: the path spans the first to
        // the last site shared with the panel, and dense sites outside that span get no call. There is
        // no evidence of ancestry past the terminal markers, and a telomere-proximal recombination is
        // exactly where it would be missed.
        val out = File(dir, "imputed.vcf")
        val beds = File(dir, "beds")
        assertEquals(0, run(out, "--bed-dir ${beds.absolutePath}").statusCode)

        val bed = File(beds, "pureA_imputed_path.bed").readLines().drop(1).map { it.split('\t') }
        fun firstStart(contig: String) = bed.first { it[0] == contig }[1].toInt()
        fun lastEnd(contig: String) = bed.last { it[0] == contig }[2].toInt()
        // shared sites run chr1 100 kb to 2.1 Mb and chr2 50 kb to 250 kb; BED is 0-based half-open,
        // so a start one below the first site makes that site the first base covered.
        assertEquals(99_999, firstStart("chr1"))
        assertEquals(2_100_000, lastEnd("chr1"))
        assertEquals(49_999, firstStart("chr2"))
        assertEquals(250_000, lastEnd("chr2"))

        val called = VCFFileReader(out, false).use { reader ->
            reader.associate { "${it.contig}:${it.start}" to (it.getGenotype("pureA").genotypeString != "./.") }
        }
        assertEquals(false, called["chr1:50000"], "before the first shared site")
        assertEquals(true, called["chr1:100000"], "the first shared site itself is covered")
        assertEquals(true, called["chr1:2100000"], "and so is the last")
        assertEquals(false, called["chr1:2150000"], "past the last shared site")
        assertTrue(called.values.count { !it } > 0, "some dense sites fall outside the span")
    }

    @Test
    fun extendToContigEndsFillsBothEnds(@TempDir dir: File) {
        // The opposite choice, for a caller who would rather assume the terminal ancestry continues.
        // Both ends, never one: filling the leading edge while leaving the trailing edge uncalled was
        // the asymmetry that left 46 of these 98 dense sites no-call.
        val out = File(dir, "imputed.vcf")
        val beds = File(dir, "beds")
        assertEquals(0, run(out, "--extend-to-contig-ends", "--bed-dir ${beds.absolutePath}").statusCode)

        val bed = File(beds, "pureA_imputed_path.bed").readLines().drop(1).map { it.split('\t') }
        assertEquals("0", bed.first { it[0] == "chr1" }[1], "chr1's path starts at the contig start")
        assertEquals("3000000", bed.last { it[0] == "chr1" }[2], "and reaches the declared length")
        assertEquals("0", bed.first { it[0] == "chr2" }[1])
        assertEquals("1000000", bed.last { it[0] == "chr2" }[2])

        assertEquals(0, genotypesOf(out, "pureA").count { it == "./." }, "every dense site is called")
    }

    @Test
    fun withoutDeclaredContigLengthsThePathStillCoversEveryDenseSite(@TempDir dir: File) {
        // ##contig lines are optional and real panels omit them -- the 25-founder maize panel has none,
        // so --extend-to-contig-ends cannot rely on a declared length. Without one the path is carried
        // to Int.MAX_VALUE, which covers anything a denser panel could hold.
        fun stripContigLines(source: String, target: File) {
            target.writeText(File(source).readLines()
                .filterNot { it.startsWith("##contig") }.joinToString("\n") + "\n")
        }
        val panelNoContigs = File(dir, "panelNoContigs.vcf").also { stripContigLines(panelVcf, it) }
        val out = File(dir, "imputed.vcf")
        val result = ImputeVcfFromVcf().test(
            "--to-impute-vcf $sampleVcf --panel-vcf ${panelNoContigs.absolutePath} " +
                    "--high-density-panel-vcf $densePanelVcf --output-file ${out.absolutePath} " +
                    "--extend-to-contig-ends")
        assertEquals(0, result.statusCode, result.stderr)
        assertEquals(0, genotypesOf(out, "pureA").count { it == "./." },
            "every dense site is still called")
    }

    // ------------------------------------------------------------------ --keep-sample-calls

    /**
     * Writes a one-contig VCF. Each record is (position, ALT, genotypes in sample order); REF is A.
     */
    private fun writeVcf(file: File, samples: List<String>, records: List<Triple<Int, String, List<String>>>): File {
        file.bufferedWriter().use { out ->
            out.write("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=400000>\n")
            out.write("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n")
            out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t${samples.joinToString("\t")}\n")
            for ((position, alt, genotypes) in records) {
                out.write("chr1\t$position\t.\tA\t$alt\t.\t.\t.\tGT\t${genotypes.joinToString("\t")}\n")
            }
        }
        return file
    }

    /**
     * One panel of two haploid founders at 30 sites, 10 kb apart: founderA REF, founderB ALT. The
     * sample pureA is genotyped at the first 20, all 0/0 except four:
     *  - 100 kb is 1/1, which its path (founderA throughout) cannot explain;
     *  - 150 kb is the half call 0/.;
     *  - 180 kb calls ALT G, an allele the panel record (ALT C) does not carry;
     *  - 50 kb is ./., no call at all.
     * The last ten sites were never genotyped.
     */
    private fun keepCallsFixture(dir: File): Pair<File, File> {
        val panel = writeVcf(File(dir, "panel.vcf"), listOf("founderA", "founderB"),
            (1..30).map { Triple(it * 10_000, "C", listOf("0", "1")) })
        val sample = writeVcf(File(dir, "sample.vcf"), listOf("pureA"), (1..20).map { site ->
            val position = site * 10_000
            when (position) {
                100_000 -> Triple(position, "C", listOf("1/1"))
                150_000 -> Triple(position, "C", listOf("0/."))
                180_000 -> Triple(position, "G", listOf("1/1"))
                50_000 -> Triple(position, "C", listOf("./."))
                else -> Triple(position, "C", listOf("0/0"))
            }
        })
        return panel to sample
    }

    private fun runKeepCalls(dir: File, panel: File, sample: File, vararg extra: String): File {
        val out = File(dir, "imputed.vcf")
        val result = ImputeVcfFromVcf().test(
            "--to-impute-vcf $sample --panel-vcf $panel --high-density-panel-vcf $panel " +
                    "--output-file ${out.absolutePath} --extend-to-contig-ends " + extra.joinToString(" "))
        assertEquals(0, result.statusCode, "command failed:\n${result.stderr}")
        return out
    }

    /** position -> (genotype, SRC) for one sample */
    private fun callsWithSource(vcf: File, sample: String): Map<Int, Pair<String, String?>> =
        VCFFileReader(vcf, false).use { reader ->
            reader.associate { record ->
                val genotype = record.getGenotype(sample)
                record.start to (genotype.genotypeString to genotype.getExtendedAttribute("SRC")?.toString())
            }
        }

    @Test
    fun keepSampleCallsWritesTheSamplesOwnCallsAndMarksTheirSource(@TempDir dir: File) {
        val (panel, sample) = keepCallsFixture(dir)
        val calls = callsWithSource(runKeepCalls(dir, panel, sample, "--keep-sample-calls"), "pureA")

        assertEquals("C/C" to "O", calls[100_000], "the sample's own call replaces the path's A/A")
        assertEquals("A/A" to "O", calls[10_000], "an agreeing call is still the sample's own")
        assertEquals("A/A" to "I", calls[150_000], "a half call is not used")
        assertEquals("A/A" to "I", calls[180_000], "nor a call of an allele the panel lacks")
        assertEquals("A/A" to "I", calls[50_000], "nor a no-call")
        assertEquals("A/A" to "I", calls[250_000], "a site never genotyped is imputed")
        assertEquals(30, calls.size)
    }

    @Test
    fun keepSampleCallsWritesAPerSampleSummary(@TempDir dir: File) {
        val (panel, sample) = keepCallsFixture(dir)
        runKeepCalls(dir, panel, sample, "--keep-sample-calls")
        val lines = File(dir, "imputed_sample_calls.tsv").readLines()
        assertEquals("sample\tsample_calls\tagreed\toverwritten\tfilled\tunmatched_alleles\thalf_calls\tdiscordance",
            lines[0])
        // 20 genotyped sites, less the half call, the unmatched allele and the no-call: 17 calls kept,
        // 16 agreeing with the path and one (100 kb) overwriting it.
        assertEquals("pureA\t17\t16\t1\t0\t1\t1\t${"%.6f".format(1.0 / 17)}", lines[1])
    }

    @Test
    fun withoutKeepSampleCallsTheOutputIsImputedOnlyAndUnmarked(@TempDir dir: File) {
        val (panel, sample) = keepCallsFixture(dir)
        val out = runKeepCalls(dir, panel, sample)
        val calls = callsWithSource(out, "pureA")
        assertEquals("A/A" to null, calls[100_000], "the path's call, with no SRC field")
        assertFalse(VCFFileReader(out, false).use { it.fileHeader.hasFormatLine("SRC") })
        assertFalse(File(dir, "imputed_sample_calls.tsv").exists())
    }

    @Test
    fun keepSampleCallsFillsASiteThePathDoesNotCover(@TempDir dir: File) {
        // Without --extend-to-contig-ends the path starts at the first shared site, 10 kb. A sample
        // call the dense panel has before that is still written, from the sample's own call.
        val panel = writeVcf(File(dir, "panel.vcf"), listOf("founderA", "founderB"),
            (1..10).map { Triple(it * 10_000, "C", listOf("0", "1")) })
        val dense = writeVcf(File(dir, "dense.vcf"), listOf("founderA", "founderB"),
            listOf(Triple(5_000, "C", listOf("0", "1"))) + (1..10).map { Triple(it * 10_000, "C", listOf("0", "1")) })
        val sample = writeVcf(File(dir, "sample.vcf"), listOf("pureA"),
            listOf(Triple(5_000, "C", listOf("0/1"))) + (1..10).map { Triple(it * 10_000, "C", listOf("0/0")) })
        val out = File(dir, "imputed.vcf")
        val result = ImputeVcfFromVcf().test(
            "--to-impute-vcf $sample --panel-vcf $panel --high-density-panel-vcf $dense " +
                    "--output-file ${out.absolutePath} --keep-sample-calls")
        assertEquals(0, result.statusCode, "command failed:\n${result.stderr}")
        assertEquals("A/C" to "O", callsWithSource(out, "pureA")[5_000])
        assertTrue(File(dir, "imputed_sample_calls.tsv").readLines()[1].startsWith("pureA\t11\t10\t0\t1\t"),
            "one call filled where there was no imputed genotype")
    }
}
