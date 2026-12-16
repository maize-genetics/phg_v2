package net.maizegenetics.phgv2.pathing.ropebwt

import com.github.ajalt.clikt.testing.test
import org.junit.jupiter.api.Assertions.assertEquals
import org.junit.jupiter.api.Assertions.assertTrue
import org.junit.jupiter.api.Test
import org.junit.jupiter.api.io.TempDir
import java.io.File
import kotlin.random.Random

/**
 * `--cross-type` for the VCF path finder. The synthetic panel has eight haploid founders with random
 * alleles at 2,000 sites over 20 Mb of one contig, so every founder is distinguishable everywhere.
 * Samples are built from known founder mosaics.
 */
class VcfCrossPathsTest {

    private val nFounders = 8
    private val nSites = 2000
    private val step = 10_000
    private val random = Random(5)
    /** alleles[site][founder], 0 or 1 */
    private val alleles = Array(nSites) { IntArray(nFounders) { random.nextInt(2) } }

    private val header = "##fileformat=VCFv4.2\n##contig=<ID=chr1>\n" +
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"

    private fun position(site: Int) = (site + 1) * step

    private fun writePanel(dir: File): File = File(dir, "panel.vcf").also { file ->
        file.bufferedWriter().use { w ->
            w.write(header)
            w.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" +
                    (0 until nFounders).joinToString("\t") { "f$it" } + "\n")
            for (site in 0 until nSites) {
                w.write("chr1\t${position(site)}\t.\tA\tC\t.\t.\t.\tGT\t" + alleles[site].joinToString("\t") + "\n")
            }
        }
    }

    /** Samples given as functions from site to the founders of their two haplotypes. */
    private fun writeSamples(dir: File, samples: Map<String, (Int) -> Pair<Int, Int>>): File =
        File(dir, "samples.vcf").also { file ->
            file.bufferedWriter().use { w ->
                w.write(header)
                w.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + samples.keys.joinToString("\t") + "\n")
                for (site in 0 until nSites) {
                    val gts = samples.values.map { founders ->
                        val (a, b) = founders(site)
                        listOf(alleles[site][a], alleles[site][b]).sorted().joinToString("/")
                    }
                    w.write("chr1\t${position(site)}\t.\tA\tC\t.\t.\t.\tGT\t" + gts.joinToString("\t") + "\n")
                }
            }
        }

    /** The unordered founder pair the path calls at [site]. */
    private fun callAt(intervals: List<PathInterval<Pair<String, String>>>, site: Int): Set<String> {
        val p = position(site)
        val interval = intervals.first { p > it.start && p <= it.end }
        return setOf(interval.call.first, interval.call.second)
    }

    // An F1 of (f0, f1) x (f4, f5): haplotype 1 switches f0 -> f1 at site 1000, haplotype 2 is f5 then f4.
    private val f1: (Int) -> Pair<Int, Int> = { site -> Pair(if (site < 1000) 0 else 1, if (site < 600) 5 else 4) }

    // An S1 of the same cross: homozygous f1 at the start, then (f0, f4), then homozygous f4.
    private val s1: (Int) -> Pair<Int, Int> = { site ->
        when {
            site < 700 -> Pair(1, 1)
            site < 1400 -> Pair(0, 4)
            else -> Pair(4, 4)
        }
    }

    @Test
    fun theFoundersOfAFourWayMosaicAreChosen(@TempDir dir: File) {
        val (chosen, names) = selectVcfParents(writeSamples(dir, mapOf("f1" to f1)), writePanel(dir), emptySet(), 4)
        assertEquals(setOf("f0", "f1", "f4", "f5"), chosen.getValue("f1").map { names[it] }.toSet())
    }

    @Test
    fun theTwoParentsOfAnInbredLineAreChosen(@TempDir dir: File) {
        val ril: (Int) -> Pair<Int, Int> = { site -> if (site < 900) Pair(2, 2) else Pair(6, 6) }
        val (chosen, names) = selectVcfParents(writeSamples(dir, mapOf("ril" to ril)), writePanel(dir), emptySet(), 2)
        assertEquals(setOf("f2", "f6"), chosen.getValue("ril").map { names[it] }.toSet())
    }

    @Test
    fun aHeterozygousCrossIsImputedWithItsPairing(@TempDir dir: File) {
        val panel = writePanel(dir)
        for ((name, sample, generations) in listOf(Triple("f1", f1, 0), Triple("s1", s1, 1))) {
            val result = imputeFounderPaths(writeSamples(dir, mapOf(name to sample)), panel,
                VcfPathParameters(probSwitch = 0.04, crossType = CrossType.HETEROZYGOUS, selfingGenerations = generations))
            val intervals = result.paths.getValue(name)
            var wrong = 0
            for (site in 0 until nSites) {
                val (a, b) = sample(site)
                if (callAt(intervals, site) != setOf("f$a", "f$b")) wrong++
            }
            // Only about half the sites tell two founders apart, so a breakpoint can land a few sites off.
            assertTrue(wrong <= 12, "$name: $wrong sites with the wrong founder pair")
        }
    }

    @Test
    fun theSubsetEmissionEqualsTheFullOne() {
        val k = 6
        val sitesCount = 300
        val r = Random(3)
        val founderAlleles = ByteArray(sitesCount * k * 2)
        for (site in 0 until sitesCount) for (f in 0 until k) {
            val roll = r.nextInt(10)
            val (a, b) = when (roll) {
                0 -> Pair(-1, -1)                       // uncalled
                1 -> Pair(0, 1)                         // heterozygous
                else -> r.nextInt(3).let { Pair(it, it) }
            }
            founderAlleles[(site * k + f) * 2] = a.toByte()
            founderAlleles[(site * k + f) * 2 + 1] = b.toByte()
        }
        val sampleAlleles = ByteArray(sitesCount * 2) { if (r.nextInt(20) == 0) -1 else r.nextInt(3).toByte() }
        val sites = ContigSites("chr1", (0 until k).map { "f$it" }, listOf("s"), IntArray(sitesCount) { it * 10 + 1 },
            founderAlleles, sampleAlleles)
        val emission = VcfGenotypeEmissionProbability(sites, 0, 0.98)
        val subset = intArrayOf(4, 1, 5, 0)
        for (site in 0 until sitesCount) {
            val full = emission.getDiploidEmissionProbabilityArray(site)
            val part = emission.getEmissionProbabilityArrayFor(site, subset)
            for (i in subset.indices) for (j in subset.indices) {
                assertEquals(full[subset[i] * k + subset[j]], part[i * subset.size + j], 1e-15, "site $site ($i, $j)")
            }
        }
    }

    @Test
    fun crossTypeAndSelfingGenerationsAreCheckedTogether(@TempDir dir: File) {
        val panel = writePanel(dir)
        val samples = writeSamples(dir, mapOf("f1" to f1))
        val base = "--to-impute-vcf ${samples.path} --panel-vcf ${panel.path} --out-path-dir ${File(dir, "out").path}"
        for ((extra, message) in listOf(
            "--cross-type heterozygous" to "--cross-type needs --selfing-generations",
            "--selfing-generations 2" to "--selfing-generations needs --cross-type",
            "--cross-type inbred --selfing-generations 0" to "must be at least 1",
            "--cross-type heterozygous --selfing-generations -1" to "must be at least 0",
            "--cross-type inbred --selfing-generations 3 --path-type haploid" to "diploid paths only",
            "--cross-type outbred --selfing-generations 1" to "invalid value")) {
            val result = ImputePathFromVcf().test("$base $extra")
            assertEquals(1, result.statusCode, "$extra should be refused")
            assertTrue(result.stderr.contains(message), "$extra: ${result.stderr}")
        }
        val ok = ImputePathFromVcf().test("$base --cross-type heterozygous --selfing-generations 0")
        assertEquals(0, ok.statusCode, ok.stderr)
        assertTrue(File(dir, "out/f1_imputed_path.bed").exists())
    }
}
