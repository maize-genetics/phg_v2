package net.maizegenetics.phgv2.pathing.ropebwt

import org.junit.jupiter.api.Assertions.assertEquals
import org.junit.jupiter.api.Test
import kotlin.math.exp
import kotlin.random.Random

class VcfPosteriorGenotypesTest {

    /** GP follows the VCF genotype order and DS is the expected ALT count, for a biallelic and a triallelic site. */
    @Test
    fun gpAndDsFollowVcfOrder() {
        // biallelic: P(0/0) = 0.2, P(0/1) = 0.5, P(1/1) = 0.3, given as unnormalized mass 2.0
        val bi = DoubleArray(4).also { it[0 * 2 + 0] = 0.4; it[0 * 2 + 1] = 1.0; it[1 * 2 + 1] = 0.6 }
        val (gp2, ds2) = gpAndDs(bi, 2, 2.0)
        assertEquals("0.2000,0.5000,0.3000", gp2)
        assertEquals("1.1000", ds2) // 0.5 + 2 * 0.3

        // triallelic, VCF order 0/0, 0/1, 1/1, 0/2, 1/2, 2/2
        val tri = DoubleArray(9).also { it[0 * 3 + 1] = 0.25; it[1 * 3 + 2] = 0.5; it[2 * 3 + 2] = 0.25 }
        val (gp3, ds3) = gpAndDs(tri, 3, 1.0)
        assertEquals("0.0000,0.2500,0.0000,0.0000,0.5000,0.2500", gp3)
        assertEquals("0.7500,1.0000", ds3) // ALT 1: 0.25 + 0.5; ALT 2: 0.5 + 2 * 0.25
    }

    /** Posteriors from [posteriorForSample] match enumeration of every state path, for random emissions. */
    @Test
    fun posteriorMatchesEnumeration() {
        val k = 3
        val n = 4
        val nStates = k * k
        val random = Random(7)
        val ln = Array(n) { DoubleArray(nStates) { -3.0 * random.nextDouble() } }
        val stay = DoubleArray(n) { 0.7 + 0.2 * random.nextDouble() }
        val switch = DoubleArray(n) { (1.0 - stay[it]) / (k - 1) }

        fun h(a: Int, c: Int, i: Int) = if (a == c) stay[i] else switch[i]
        fun t(from: Int, to: Int, i: Int) = h(from / k, to / k, i) * h(from % k, to % k, i)

        val expected = Array(n) { DoubleArray(nStates) }
        var total = 0.0
        val path = IntArray(n)
        fun walk(i: Int, weight: Double) {
            if (i == n) {
                total += weight
                for (j in 0 until n) expected[j][path[j]] += weight
                return
            }
            for (s in 0 until nStates) {
                path[i] = s
                val w = if (i == 0) weight / nStates * exp(ln[0][s]) else weight * t(path[i - 1], s, i) * exp(ln[i][s])
                walk(i + 1, w)
            }
        }
        walk(0, 1.0)

        val result = posteriorForSample(k, IntArray(n) { it * 100 }, { ln[it].copyOf() },
            DoubleArray(n) { kotlin.math.ln(stay[it]) }, DoubleArray(n) { kotlin.math.ln(switch[it]) })
        for (i in 0 until n) {
            val got = DoubleArray(nStates)
            for (j in result.offsets[i] until result.offsets[i + 1]) got[result.states[j]] = result.probs[j].toDouble()
            for (s in 0 until nStates) {
                // sparsify drops states below 1e-5 and renormalizes, so compare at float precision
                assertEquals(expected[i][s] / total, got[s], 1e-4, "position $i state $s")
            }
        }
    }
}
