package net.maizegenetics.phgv2.pathing.ropebwt

import org.junit.jupiter.api.Assertions.assertEquals
import org.junit.jupiter.api.Test
import kotlin.math.exp
import kotlin.math.ln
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
        val nFounders = 3
        val nMarkers = 4
        val nStates = nFounders * nFounders
        val random = Random(7)
        val lnEmissions = Array(nMarkers) { DoubleArray(nStates) { -3.0 * random.nextDouble() } }
        val stay = DoubleArray(nMarkers) { 0.7 + 0.2 * random.nextDouble() }
        val switch = DoubleArray(nMarkers) { marker -> (1.0 - stay[marker]) / (nFounders - 1) }

        fun haplotypeTransition(fromFounder: Int, toFounder: Int, marker: Int) =
            if (fromFounder == toFounder) stay[marker] else switch[marker]
        fun stateTransition(fromState: Int, toState: Int, marker: Int) =
            haplotypeTransition(fromState / nFounders, toState / nFounders, marker) *
                    haplotypeTransition(fromState % nFounders, toState % nFounders, marker)

        val expected = Array(nMarkers) { DoubleArray(nStates) }
        var total = 0.0
        val path = IntArray(nMarkers)
        fun walk(marker: Int, weight: Double) {
            if (marker == nMarkers) {
                total += weight
                for (pathMarker in 0 until nMarkers) expected[pathMarker][path[pathMarker]] += weight
                return
            }
            for (state in 0 until nStates) {
                path[marker] = state
                val nextWeight = if (marker == 0) weight / nStates * exp(lnEmissions[0][state])
                                 else weight * stateTransition(path[marker - 1], state, marker) *
                                         exp(lnEmissions[marker][state])
                walk(marker + 1, nextWeight)
            }
        }
        walk(0, 1.0)

        val result = posteriorForSample(nFounders, IntArray(nMarkers) { marker -> marker * 100 },
            { marker -> lnEmissions[marker].copyOf() },
            DoubleArray(nMarkers) { marker -> ln(stay[marker]) },
            DoubleArray(nMarkers) { marker -> ln(switch[marker]) })
        for (marker in 0 until nMarkers) {
            val got = DoubleArray(nStates)
            for (entry in result.offsets[marker] until result.offsets[marker + 1]) {
                got[result.states[entry]] = result.probs[entry].toDouble()
            }
            for (state in 0 until nStates) {
                // sparsify drops states below 1e-5 and renormalizes, so compare at float precision
                assertEquals(expected[marker][state] / total, got[state], 1e-4, "position $marker state $state")
            }
        }
    }
}
