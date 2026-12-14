package net.maizegenetics.phgv2.pathing.ropebwt

import org.junit.jupiter.api.Assertions.assertEquals
import org.junit.jupiter.api.Assertions.assertTrue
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
                // sparsify keeps every state here (none is below 1e-5) as a float, so compare at float precision
                assertEquals(expected[marker][state] / total, got[state], 1e-4, "position $marker state $state")
            }
        }
    }

    /** Two founders per allele list, alternating 0 and 1, and each allele's share of all founders. */
    private fun alternatingPanel(nFounders: Int): Pair<IntArray, DoubleArray> {
        val founderAllele = IntArray(nFounders) { founder -> founder % 2 }
        val alleleShare = DoubleArray(2)
        for (allele in founderAllele) alleleShare[allele] += 1.0 / nFounders
        return founderAllele to alleleShare
    }

    /** One marker holding the states and probabilities that [sparsify] kept. */
    private fun oneMarker(kept: Pair<IntArray, FloatArray>) =
        SparsePosterior(intArrayOf(100), intArrayOf(0, kept.first.size), kept.first, kept.second)

    /**
     * A flat posterior over 317 founders (100,489 states, each below the 1e-5 floor) keeps one state at its own small
     * probability, and the site gets the panel's genotype frequencies -- not that state's genotype with PP 1.
     */
    @Test
    fun aFlatPosteriorInALargeModelIsNotMadeCertain() {
        val nFounders = 317
        val nStates = nFounders * nFounders
        val kept = sparsify(DoubleArray(nStates) { 1.0 / nStates })
        assertEquals(1, kept.first.size)
        assertEquals(1.0 / nStates, kept.second[0].toDouble(), 1e-9)

        val (founderAllele, alleleShare) = alternatingPanel(nFounders)
        val genotypeProb = DoubleArray(4)
        val calledMass = addGenotypeProbabilities(oneMarker(kept), 0, 0, 0.0, founderAllele, alleleShare, genotypeProb)
        val share0 = alleleShare[0]
        val share1 = alleleShare[1]
        assertEquals(share0 * share0, genotypeProb[0 * 2 + 0] / calledMass, 1e-4)
        assertEquals(2 * share0 * share1, genotypeProb[0 * 2 + 1] / calledMass, 1e-4)
        assertEquals(share1 * share1, genotypeProb[1 * 2 + 1] / calledMass, 1e-4)
        val (gp, ds) = gpAndDs(genotypeProb, 2, calledMass)
        assertEquals("0.2516,0.5000,0.2484", gp) // 159 and 158 of 317 founders carry allele 0 and 1
        assertEquals("0.9968", ds) // 2 * 158 / 317
    }

    /** A confident posterior keeps its call: the mass dropped below KEEP_MASS barely moves PP. */
    @Test
    fun aConfidentPosteriorKeepsItsCall() {
        val nFounders = 4
        val posterior = DoubleArray(nFounders * nFounders) { 1e-5 / 15 }
        posterior[1 * nFounders + 1] = 1.0 - 1e-5 // founder 1 is homozygous for allele 1
        val kept = sparsify(posterior)
        assertEquals(1, kept.first.size)

        val (founderAllele, alleleShare) = alternatingPanel(nFounders)
        val genotypeProb = DoubleArray(4)
        val calledMass = addGenotypeProbabilities(oneMarker(kept), 0, 0, 0.0, founderAllele, alleleShare, genotypeProb)
        assertEquals(1.0, calledMass, 1e-6)
        assertTrue(genotypeProb[1 * 2 + 1] / calledMass > 0.99999)
    }

    /** Where no kept pair is called the site stays missing, even though the dropped mass could be given the prior. */
    @Test
    fun noCalledPairLeavesTheSiteMissing() {
        val founderAllele = intArrayOf(-1, 0, 1)
        val alleleShare = doubleArrayOf(1.0 / 3, 1.0 / 3)
        val posterior = SparsePosterior(intArrayOf(100), intArrayOf(0, 1), intArrayOf(0 * 3 + 0), floatArrayOf(0.9f))
        val genotypeProb = DoubleArray(4)
        assertEquals(0.0, addGenotypeProbabilities(posterior, 0, 0, 0.0, founderAllele, alleleShare, genotypeProb))
        assertTrue(genotypeProb.all { it == 0.0 })
    }

    /** Between two markers the dropped mass is interpolated like the kept states. */
    @Test
    fun droppedMassIsInterpolatedBetweenMarkers() {
        // founders 0 and 1 carry allele 0 and 1; marker 0 keeps all its mass on (0, 0), marker 1 keeps 0.5 on (1, 1)
        val founderAllele = intArrayOf(0, 1)
        val alleleShare = doubleArrayOf(0.5, 0.5)
        val posterior = SparsePosterior(intArrayOf(100, 200), intArrayOf(0, 1, 2),
            intArrayOf(0 * 2 + 0, 1 * 2 + 1), floatArrayOf(1.0f, 0.5f))
        val genotypeProb = DoubleArray(4)
        // a site a quarter of the way along: weights 0.75 and 0.25, so 0.25 * 0.5 of the mass was dropped
        val calledMass = addGenotypeProbabilities(posterior, 0, 1, 0.25, founderAllele, alleleShare, genotypeProb)
        val dropped = 0.25 * 0.5
        assertEquals(0.75 + 0.25 * 0.5 + dropped, calledMass, 1e-9)
        assertEquals(0.75 + dropped * 0.25, genotypeProb[0 * 2 + 0], 1e-9)
        assertEquals(dropped * 0.5, genotypeProb[0 * 2 + 1], 1e-9)
        assertEquals(0.25 * 0.5 + dropped * 0.25, genotypeProb[1 * 2 + 1], 1e-9)
    }
}
