package net.maizegenetics.phgv2.pathing.ropebwt

import org.junit.jupiter.api.Assertions.assertEquals
import org.junit.jupiter.api.Test
import kotlin.math.exp
import kotlin.math.ln

class PositionalForwardBackwardTest {

    /** Dense matrix of [step] at [position], from applying it forward to each unit vector. */
    private fun denseMatrix(step: TransitionStep, position: Int, numberOfStates: Int): Array<DoubleArray> {
        val matrix = Array(numberOfStates) { DoubleArray(numberOfStates) }
        val unit = DoubleArray(numberOfStates)
        val out = DoubleArray(numberOfStates)
        for (from in 0 until numberOfStates) {
            unit.fill(0.0)
            unit[from] = 1.0
            step.apply(position, unit, out, forward = true)
            for (to in 0 until numberOfStates) matrix[from][to] = out[to]
        }
        return matrix
    }

    @Test
    fun testDiploidSwitchStepIsKroneckerProductOfHaploidSteps() {
        val nParents = 3
        val lnNoSwitch = doubleArrayOf(0.0, ln(0.9), ln(0.6))
        val lnSwitch = doubleArrayOf(0.0, ln(0.05), ln(0.2))
        val haploid = SwitchTransitionStep(nParents, false, lnNoSwitch, lnSwitch)
        val diploid = SwitchTransitionStep(nParents, true, lnNoSwitch, lnSwitch)
        val nStates = nParents * nParents

        for (position in 1..2) {
            val haploidMatrix = denseMatrix(haploid, position, nParents)
            for (from in 0 until nParents) {
                assertEquals(1.0, haploidMatrix[from].sum(), 1e-12, "haploid row $from at position $position")
            }
            val vector = DoubleArray(nStates) { 0.1 + it * 0.07 }
            val forwardOut = DoubleArray(nStates)
            val backwardOut = DoubleArray(nStates)
            diploid.apply(position, vector, forwardOut, forward = true)
            diploid.apply(position, vector, backwardOut, forward = false)
            for (toFirst in 0 until nParents) for (toSecond in 0 until nParents) {
                var forwardExpected = 0.0
                var backwardExpected = 0.0
                for (fromFirst in 0 until nParents) for (fromSecond in 0 until nParents) {
                    forwardExpected += vector[fromFirst * nParents + fromSecond] *
                            haploidMatrix[fromFirst][toFirst] * haploidMatrix[fromSecond][toSecond]
                    backwardExpected += haploidMatrix[toFirst][fromFirst] * haploidMatrix[toSecond][fromSecond] *
                            vector[fromFirst * nParents + fromSecond]
                }
                assertEquals(forwardExpected, forwardOut[toFirst * nParents + toSecond], 1e-12)
                assertEquals(backwardExpected, backwardOut[toFirst * nParents + toSecond], 1e-12)
            }
        }
    }

    @Test
    fun testPosteriorsAndLikelihoodMatchEnumerationOverAllPaths() {
        // Two parents, diploid: 4 states over 5 positions, with transitions that differ by position and
        // log emissions far below zero, which would underflow if exponentiated without the shift.
        val nParents = 2
        val nStates = 4
        val nPositions = 5
        val lnNoSwitch = DoubleArray(nPositions) { ln(0.95 - 0.1 * it) }
        val lnSwitch = DoubleArray(nPositions) { ln(0.05 + 0.1 * it) }
        val step = SwitchTransitionStep(nParents, true, lnNoSwitch, lnSwitch)
        val lnEmissions = Array(nPositions) { position ->
            DoubleArray(nStates) { state -> -900.0 - 3.0 * ((state + position) % nStates) + 0.5 * state }
        }
        val initial = doubleArrayOf(0.1, 0.2, 0.3, 0.4)

        val result = PositionalForwardBackward(nStates, nPositions, initial, step) { lnEmissions[it].copyOf() }.run()

        // Every path enumerated, with emissions shifted by a constant that is added back to the likelihood.
        val shift = -900.0
        val matrices = (0 until nPositions).map { if (it == 0) null else denseMatrix(step, it, nStates) }
        val marginals = Array(nPositions) { DoubleArray(nStates) }
        var total = 0.0
        val path = IntArray(nPositions)
        var pathCount = 1
        repeat(nPositions) { pathCount *= nStates }
        for (code in 0 until pathCount) {
            var rest = code
            for (position in 0 until nPositions) {
                path[position] = rest % nStates
                rest /= nStates
            }
            var probability = initial[path[0]] * exp(lnEmissions[0][path[0]] - shift)
            for (position in 1 until nPositions) {
                probability *= matrices[position]!![path[position - 1]][path[position]] *
                        exp(lnEmissions[position][path[position]] - shift)
            }
            total += probability
            for (position in 0 until nPositions) marginals[position][path[position]] += probability
        }

        assertEquals(ln(total) + nPositions * shift, result.logLikelihood, 1e-9)
        for (position in 0 until nPositions) for (state in 0 until nStates) {
            assertEquals(marginals[position][state] / total, result.posteriorStateProbabilities[position][state], 1e-12,
                "posterior at position $position, state $state")
        }
    }

    @Test
    fun testForEachPosteriorMatchesRun() {
        // Three parents, diploid, over positions with varying transitions and emissions.
        val nParents = 3
        val nStates = nParents * nParents
        val nPositions = 12
        val lnNoSwitch = DoubleArray(nPositions) { ln(0.7 + 0.02 * it) }
        val lnSwitch = DoubleArray(nPositions) { ln((0.3 - 0.02 * it) / (nParents - 1)) }
        val lnEmissions = Array(nPositions) { position ->
            DoubleArray(nStates) { state -> -50.0 - 2.0 * ((state * 7 + position * 3) % 5) }
        }
        val initial = DoubleArray(nStates) { 1.0 / nStates }
        fun model() = PositionalForwardBackward(nStates, nPositions, initial,
            SwitchTransitionStep(nParents, true, lnNoSwitch, lnSwitch)) { lnEmissions[it].copyOf() }

        val expected = model().run()
        val seen = BooleanArray(nPositions)
        var previous = nPositions
        val logLikelihood = model().forEachPosterior { position, posterior ->
            assertEquals(previous - 1, position, "positions arrive from the last to the first")
            previous = position
            seen[position] = true
            for (state in 0 until nStates) {
                assertEquals(expected.posteriorStateProbabilities[position][state], posterior[state], 1e-12,
                    "posterior at position $position, state $state")
            }
        }
        assertEquals(expected.logLikelihood, logLikelihood, 1e-9)
        assertEquals(nPositions, seen.count { it })
    }
}
