package net.maizegenetics.phgv2.pathing.ropebwt

import com.github.ajalt.clikt.testing.test
import net.maizegenetics.phgv2.cli.TestExtension
import net.maizegenetics.phgv2.pathing.ropebwt.Ps4gFileReader.Ps4gGameteSet
import org.junit.jupiter.api.AfterAll
import org.junit.jupiter.api.Assertions.assertEquals
import org.junit.jupiter.api.Assertions.assertTrue
import org.junit.jupiter.api.BeforeAll
import org.junit.jupiter.api.Test
import org.junit.jupiter.api.assertThrows
import java.io.File
import kotlin.math.abs
import kotlin.math.exp
import kotlin.math.ln

/**
 * Interval PS4G imputation: [IntervalTable], mappability shares and the outlier weight in
 * [GameteSetEmissionProbability], and `impute-path-from-ps4g --interval-table`.
 *
 * The fixtures in data/test/unionImputation are slices of the new-framework chr9 simulation (24 maize
 * founders), with emissions and Viterbi paths from the Python model the port reproduces:
 * - haploid: sample s01 at 0.5x, 400 intervals with a switch CML247 -> CML333;
 * - diploid: sample d11 at 0.1x per homolog, 500 intervals, Tzi8/Tzi8 -> Ki3/Tzi8 -> Tzi8/Tzi8.
 * Model settings: pc 0.99, outlier weight 0.03, 2 crossovers per homolog over the 163,004,744 bp chromosome.
 */
class UnionImputationTest {
    companion object {
        val tempTestDir = "${TestExtension.tempDir}unionImputationTest/"
        const val FIXTURES = "data/test/unionImputation"
        const val PROB_CORRECT = 0.99
        const val OUTLIER_WEIGHT = 0.03
        val PROB_SWITCH = 1.0 - exp(-2.0)
        const val SWITCH_DISTANCE = 163_004_744.0

        @JvmStatic
        @BeforeAll
        fun setup() {
            File(tempTestDir).deleteRecursively()
            File(tempTestDir).mkdirs()
        }

        @JvmStatic
        @AfterAll
        fun teardown() {
            File(tempTestDir).deleteRecursively()
        }
    }

    private fun writeTable(name: String, text: String): File = File("$tempTestDir/$name").apply { writeText(text) }

    private fun assertClose(expected: Double, actual: Double, message: String) {
        assertTrue(abs(expected - actual) <= 1e-9 + 1e-12 * abs(expected), "$message: expected $expected, got $actual")
    }

    @Test
    fun testIntervalTableBasics() {
        val table = IntervalTable(writeTable("basic.tsv",
            "contig\tstart\tend\tA\tB\n" +
                    "chr1\t0\t100\t50\t0\n" +
                    "chr1\t131\t300\t100\t100\n" +
                    "chr2\t10\t20\t5\t15\n"))
        assertEquals(listOf("A", "B"), table.founders)
        assertTrue(table.hasMappability)
        assertEquals(2, table.intervals("chr1").size)
        assertTrue(table.intervals("chr3").isEmpty())

        // midpoints 50 and 215.5
        val distances = table.midpointDistances("chr1")
        assertEquals(0.0, distances[0])
        assertEquals(165.5, distances[1])

        // pseudo-count 0.02 x row mean: row 1 mean 25 -> +0.5; gamete indices are reversed here on purpose
        val mappability = table.mappabilityByPosition("chr1", mapOf(0 to "B", 1 to "A"))
        assertEquals(0.5, mappability.getValue(0)[0])
        assertEquals(50.5, mappability.getValue(0)[1])
        assertEquals(102.0, mappability.getValue(131)[0])

        // every interval gets an entry; positions that are not interval starts are refused
        val readMap = mapOf(131 to mutableListOf(Ps4gGameteSet(intArrayOf(0), 3)))
        val complete = table.completeReadMap("chr1", readMap)
        assertEquals(listOf(0, 131), complete.keys.toList())
        assertTrue(complete.getValue(0).isEmpty())
        assertThrows<IllegalArgumentException> { table.completeReadMap("chr1", mapOf(5 to mutableListOf())) }

        // runs span to the next run's first start, the last to the last interval's end
        val records = table.pathToRecords("chr1", listOf("A", "B"))
        assertEquals(listOf(PathInterval("chr1", 0, 131, "A"), PathInterval("chr1", 131, 300, "B")), records)
        assertEquals(listOf(PathInterval("chr1", 0, 300, "A")), table.pathToRecords("chr1", listOf("A", "A")))
    }

    @Test
    fun testIntervalTableValidation() {
        assertThrows<IllegalArgumentException> {
            IntervalTable(writeTable("overlap.tsv", "contig\tstart\tend\nchr1\t0\t100\nchr1\t50\t200\n"))
        }
        assertThrows<IllegalArgumentException> {
            IntervalTable(writeTable("columns.tsv", "contig\tstart\tend\tA\nchr1\t0\t100\n"))
        }
        val noFounders = IntervalTable(writeTable("plain.tsv", "contig\tstart\tend\nchr1\t0\t100\n"))
        assertTrue(!noFounders.hasMappability)
        assertThrows<IllegalArgumentException> { noFounders.mappabilityByPosition("chr1", mapOf(0 to "A")) }
    }

    @Test
    fun testSharesAndOutlierWeightByHand() {
        // Two founders, one position: one read hit by A only. U_A = 3, U_B = 1 (no pseudo-count here).
        val readMap = mapOf(7 to mutableListOf(Ps4gGameteSet(intArrayOf(0), 1)))
        val shares = mapOf(7 to doubleArrayOf(3.0, 1.0))
        val plain = GameteSetEmissionProbability(readMap, setOf(0, 1), PROB_CORRECT)
        val shared = GameteSetEmissionProbability(readMap, setOf(0, 1), PROB_CORRECT, mappabilityByPosition = shares)
        val lnPc = ln(PROB_CORRECT)
        val lnPe = ln(1 - PROB_CORRECT)
        // states (A,A), (A,B), (B,A), (B,B)
        val expectedPlain = doubleArrayOf(lnPc, ln(0.5) + lnPc, ln(0.5) + lnPc, lnPe)
        val expectedShared = doubleArrayOf(lnPc, ln(0.75) + lnPc, ln(0.75) + lnPc, lnPe)
        plain.getDiploidEmissionProbabilityArray(0).forEachIndexed { state, value -> assertClose(expectedPlain[state], value, "plain $state") }
        shared.getDiploidEmissionProbabilityArray(0).forEachIndexed { state, value -> assertClose(expectedShared[state], value, "shared $state") }

        // outlier weight: E' = ln((1 - d) e^E + d mean(e^E))
        val weighted = GameteSetEmissionProbability(readMap, setOf(0, 1), PROB_CORRECT, outlierWeight = OUTLIER_WEIGHT)
        val homozygous = doubleArrayOf(lnPc, lnPe)
        val mean = (exp(lnPc) + exp(lnPe)) / 2
        weighted.getHomozygousEmissionProbabilityArray(0).forEachIndexed { founder, value ->
            assertClose(ln((1 - OUTLIER_WEIGHT) * exp(homozygous[founder]) + OUTLIER_WEIGHT * mean), value, "weighted $founder")
        }

        // a position with no reads stays flat
        val empty = GameteSetEmissionProbability(mapOf(7 to mutableListOf()), setOf(0, 1), PROB_CORRECT,
            outlierWeight = OUTLIER_WEIGHT)
        empty.getDiploidEmissionProbabilityArray(0).forEach { assertClose(0.0, it, "empty") }
    }

    /** The fixture's read map over every interval, its table and gamete names. */
    private fun fixture(model: String): Triple<IntervalTable, Map<Int, MutableList<Ps4gGameteSet>>, Map<Int, String>> {
        val table = IntervalTable(File("$FIXTURES/$model/intervals_u.tsv"))
        val reader = Ps4gFileReader("$FIXTURES/$model/sample.ps4g")
        val readMap = table.completeReadMap("chr9", reader.readMapForContig("chr9")!!)
        return Triple(table, readMap, reader.gameteIndexMap())
    }

    @Test
    fun testHaploidFixtureEmissions() {
        val (_, readMap, gametes) = fixture("haploid")
        val emission = GameteSetEmissionProbability(readMap, gametes.keys, PROB_CORRECT, outlierWeight = OUTLIER_WEIGHT)
        val lines = File("$FIXTURES/haploid/expected_emissions.tsv").readLines()
        val names = lines[0].split("\t").drop(1)
        assertEquals(names, gametes.keys.sorted().map { gametes.getValue(it) })
        lines.drop(1).forEachIndexed { positionIndex, line ->
            val expected = line.split("\t").drop(1).map { it.toDouble() }
            val actual = emission.getHomozygousEmissionProbabilityArray(positionIndex)
            expected.forEachIndexed { founder, value -> assertClose(value, actual[founder], "interval $positionIndex ${names[founder]}") }
        }
    }

    @Test
    fun testDiploidFixtureEmissions() {
        val (table, readMap, gametes) = fixture("diploid")
        val emission = GameteSetEmissionProbability(readMap, gametes.keys, PROB_CORRECT, outlierWeight = OUTLIER_WEIGHT,
            mappabilityByPosition = table.mappabilityByPosition("chr9", gametes))
        val index = gametes.entries.associate { it.value to it.key }
        val founderCount = gametes.size
        val starts = readMap.keys.toList()
        val byStart = File("$FIXTURES/diploid/expected_emissions.tsv").readLines().drop(1)
            .map { it.split("\t") }.groupBy { it[0].toInt() }
        assertEquals(20, byStart.size)
        for ((start, rows) in byStart) {
            val actual = emission.getDiploidEmissionProbabilityArray(starts.indexOf(start))
            for (row in rows) {
                val state = index.getValue(row[1]) * founderCount + index.getValue(row[2])
                assertClose(row[3].toDouble(), actual[state], "interval $start ${row[1]}/${row[2]}")
            }
        }
    }

    /** Runs impute-path-from-ps4g on a fixture and returns its call per interval start. */
    private fun imputeFixture(model: String, extraOptions: String = ""): Map<Int, String> {
        val outputDir = "$tempTestDir/$model$extraOptions".replace(" ", "")
        val result = ImputePathFromPs4g().test(
            "--read-file $FIXTURES/$model/sample.ps4g --output-dir $outputDir --path-type $model " +
                    "--interval-table $FIXTURES/$model/intervals_u.tsv --outlier-weight $OUTLIER_WEIGHT " +
                    "--prob-correct $PROB_CORRECT --prob-switch $PROB_SWITCH --prob-switch-distance $SWITCH_DISTANCE $extraOptions"
        )
        assertEquals(0, result.statusCode, "Command failed:\n${result.stderr}")
        val records = File("$outputDir/sample.ps4g_imputed_path.bed").readLines().drop(1).map { it.split("\t") }
        val starts = IntervalTable(File("$FIXTURES/$model/intervals_u.tsv")).intervals("chr9").map { it.start }
        return starts.associateWith { start ->
            val record = records.single { start >= it[1].toInt() && start < it[2].toInt() }
            record.drop(3).sorted().joinToString("/")
        }
    }

    private fun expectedCalls(model: String): Map<Int, String> =
        File("$FIXTURES/$model/expected_path.tsv").readLines().drop(1).map { it.split("\t") }
            .associate { it[0].toInt() to it[1].split("/").sorted().joinToString("/") }

    @Test
    fun testHaploidFixturePath() {
        val calls = imputeFixture("haploid")
        assertEquals(expectedCalls("haploid"), calls)
        assertEquals(setOf("CML247", "CML333"), calls.values.toSet())
    }

    @Test
    fun testDiploidFixturePath() {
        val calls = imputeFixture("diploid")
        assertEquals(expectedCalls("diploid"), calls)
        assertEquals(setOf("Tzi8/Tzi8", "Ki3/Tzi8"), calls.values.toSet())
    }

    /**
     * The diploid fixture is an F2-like slice from Tzi8 and Ki3 sources, so an inbred cross with one generation of
     * selfing must choose those two parents from the interval PS4G and give the same genotypes as the 24-founder path.
     */
    @Test
    fun testDiploidFixtureInbredCross() {
        val calls = imputeFixture("diploid", "--cross-type inbred --selfing-generations 1")
        assertEquals(expectedCalls("diploid"), calls)
    }

    @Test
    fun testIntervalTableOptionConflicts() {
        val presence = ImputePathFromPs4g().test(
            "--read-file $FIXTURES/diploid/sample.ps4g --output-dir $tempTestDir/conflict --path-type diploid " +
                    "--interval-table $FIXTURES/diploid/intervals_u.tsv --presence-file $FIXTURES/diploid/README.txt"
        )
        assertTrue(presence.statusCode != 0 && presence.stderr.contains("--presence-file"), presence.stderr)

        val outlier = ImputePathFromPs4g().test(
            "--read-file $FIXTURES/diploid/sample.ps4g --output-dir $tempTestDir/conflict --outlier-weight 1.0"
        )
        assertTrue(outlier.statusCode != 0 && outlier.stderr.contains("outlier-weight"), outlier.stderr)
    }
}
