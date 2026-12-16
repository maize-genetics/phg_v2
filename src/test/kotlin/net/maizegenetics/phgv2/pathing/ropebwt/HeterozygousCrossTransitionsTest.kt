package net.maizegenetics.phgv2.pathing.ropebwt

import org.junit.jupiter.api.Assertions.assertEquals
import org.junit.jupiter.api.Assertions.assertTrue
import org.junit.jupiter.api.Test
import kotlin.math.exp
import kotlin.random.Random

class HeterozygousCrossTransitionsTest {

    private val n = HeterozygousCrossTransitions.N_STATES
    private fun state(a: Int, b: Int) = a * 4 + b

    @Test
    fun everyRowIsADistribution() {
        for (generations in 0..4) {
            val model = HeterozygousCrossTransitions(generations)
            for (r in listOf(1e-12, 1e-4, 0.1, 0.5)) {
                val t = model.transitions(r)
                for (from in 0 until n) {
                    assertEquals(1.0, (0 until n).sumOf { t[from * n + it] }, 1e-12, "N=$generations r=$r row $from")
                    for (to in 0 until n) assertTrue(t[from * n + to] >= 0.0)
                }
            }
        }
    }

    @Test
    fun theInitialProbabilitiesAreTheStationaryDistribution() {
        for (generations in 0..3) {
            val model = HeterozygousCrossTransitions(generations)
            val pi = model.initialProbabilities()
            assertEquals(1.0, pi.sum(), 1e-12)
            val t = model.transitions(0.07)
            for (to in 0 until n) {
                assertEquals(pi[to], (0 until n).sumOf { pi[it] * t[it * n + to] }, 1e-12, "N=$generations state $to")
            }
        }
    }

    @Test
    fun theF1HasOneParentsHaplotypeOnEachSideAndSwitchesOnlyWithinAPair() {
        val model = HeterozygousCrossTransitions(0)
        val pi = model.initialProbabilities()
        for (a in 0 until 4) for (b in 0 until 4) {
            val expected = if (a < 2 && b >= 2) 0.25 else 0.0
            assertEquals(expected, pi[state(a, b)], 1e-15, "($a, $b)")
        }
        val r = 1e-6
        val t = model.transitions(r)
        // 1a -> 1b on the first haplotype is one meiosis; changing both haplotypes needs two
        assertEquals(r * (1 - r), t[state(0, 2) * n + state(1, 2)], 1e-18)
        assertEquals(r * (1 - r), t[state(0, 2) * n + state(0, 3)], 1e-18)
        assertEquals(r * r, t[state(0, 2) * n + state(1, 3)], 1e-20)
        // a haplotype never moves to the other parent's pair
        assertEquals(0.0, t[state(0, 2) * n + state(2, 2)])
        assertEquals(0.0, t[state(0, 2) * n + state(0, 0)])
        assertEquals(0.0, t[state(0, 2) * n + state(2, 0)])
    }

    @Test
    fun mergingEachParentsHaplotypesGivesTheInbredCross() {
        // With 1a = 1b = A and 2a = 2b = B the cross is an F1 of two inbred lines.
        fun lump(label: Int) = if (label < 2) 0 else 1
        for (generations in 1..4) {
            val model = HeterozygousCrossTransitions(generations)
            val inbred = SelfingTransitions(generations, 2)
            for (r in listOf(1e-9, 0.01, 0.3)) {
                val pi = model.initialProbabilities()
                val t = model.transitions(r)
                val joint = DoubleArray(16)
                val marginal = DoubleArray(4)
                for (from in 0 until n) for (to in 0 until n) {
                    val x = lump(from / 4) * 2 + lump(from % 4)
                    val y = lump(to / 4) * 2 + lump(to % 4)
                    joint[x * 4 + y] += pi[from] * t[from * n + to]
                }
                for (x in 0 until 4) marginal[x] = (0 until 4).sumOf { joint[x * 4 + it] }
                val expected = inbred.biparentalTransitions(r)
                for (x in 0 until 4) for (y in 0 until 4) {
                    val tolerance = 1e-9 * expected[x * 4 + y] + 1e-15
                    assertEquals(expected[x * 4 + y], joint[x * 4 + y] / marginal[x], tolerance, "N=$generations r=$r $x->$y")
                }
            }
        }
    }

    @Test
    fun transitionsMatchASimulatedPedigree() {
        // Two loci a recombination fraction r apart, followed through the cross and one selfing.
        val r = 0.2
        val model = HeterozygousCrossTransitions(1)
        val pi = model.initialProbabilities()
        val t = model.transitions(r)
        val random = Random(11)
        fun gamete(h1: IntArray, h2: IntArray): IntArray {
            val first = if (random.nextBoolean()) h1 else h2
            val other = if (first === h1) h2 else h1
            return if (random.nextDouble() < r) intArrayOf(first[0], other[1]) else first.copyOf()
        }
        val counts = DoubleArray(n * n)
        val trials = 400_000
        repeat(trials) {
            val f1 = arrayOf(gamete(intArrayOf(0, 0), intArrayOf(1, 1)), gamete(intArrayOf(2, 2), intArrayOf(3, 3)))
            val s1a = gamete(f1[0], f1[1])
            val s1b = gamete(f1[0], f1[1])
            counts[state(s1a[0], s1b[0]) * n + state(s1a[1], s1b[1])] += 1.0
        }
        for (cell in 0 until n * n) {
            val expected = pi[cell / n] * t[cell]
            assertEquals(expected, counts[cell] / trials, 0.003, "cell ${cell / n} -> ${cell % n}")
        }
    }

    @Test
    fun unlinkedLociAreIndependent() {
        for (generations in 0..2) {
            val model = HeterozygousCrossTransitions(generations)
            val pi = model.initialProbabilities()
            val t = model.transitions(0.5)
            for (from in 0 until n) {
                if (pi[from] == 0.0) continue
                for (to in 0 until n) assertEquals(pi[to], t[from * n + to], 1e-12, "N=$generations $from -> $to")
            }
        }
    }

    @Test
    fun logTransitionsKeepTheirPrecisionAtTinyRates() {
        val model = HeterozygousCrossTransitions(2)
        val r = 1e-14
        val logs = model.logTransitions(r)
        val p = model.transitions(r)
        for (from in 0 until n) for (to in 0 until n) {
            if (from == to || p[from * n + to] == 0.0) continue
            assertEquals(p[from * n + to], exp(logs[from * n + to]), p[from * n + to] * 1e-9)
        }
    }
}
