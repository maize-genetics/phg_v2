package net.maizegenetics.phgv2.pathing.ropebwt

import org.junit.jupiter.api.Assertions.assertArrayEquals
import org.junit.jupiter.api.Assertions.assertEquals
import org.junit.jupiter.api.Test
import kotlin.math.exp

class Ps4gCrossModelTest {

    private val distances = intArrayOf(0, 1000, 250_000, 1000, 2_000_000)

    @Test
    fun testInbredMatchesSelfingTransitions() {
        val model = Ps4gCrossModel(CrossType.INBRED, 5)
        val selfing = SelfingTransitions(5, 2)
        assertEquals(1, model.pairings.size)
        val pairing = model.pairings[0]
        assertArrayEquals(selfing.initialLogProbabilities(), model.initialLogProbabilities(pairing), 0.0)
        assertArrayEquals(selfing.initialProbabilities(), model.initialProbabilities(pairing), 0.0)
        val ours = model.logMatricesByDistance(pairing, distances, 0.04, 1e6)
        val theirs = selfing.logMatricesByDistance(distances, 0.04, 1e6)
        for (position in distances.indices) assertArrayEquals(theirs(position).copyOf(), ours(position).copyOf(), 0.0)
    }

    @Test
    fun testFirstHeterozygousPairingIsTheLabelOrder() {
        val model = Ps4gCrossModel(CrossType.HETEROZYGOUS, 2)
        val cross = HeterozygousCrossTransitions(2)
        assertEquals(3, model.pairings.size)
        val pairing = model.pairings[0]
        assertArrayEquals(cross.initialLogProbabilities(), model.initialLogProbabilities(pairing), 0.0)
        val ours = model.logMatricesByDistance(pairing, distances, 0.04, 1e6)
        val theirs = cross.logMatricesByDistance(distances, 0.04, 1e6)
        for (position in distances.indices) assertArrayEquals(theirs(position), ours(position), 0.0)
    }

    @Test
    fun testRelabeledHeterozygousTransitions() {
        // Under pairing (0, 2, 1, 3), sorted parents 0 and 2 are P1 and 1 and 3 are P2. In an F1, a state
        // is reachable only with P1's gamete first and P2's second.
        val model = Ps4gCrossModel(CrossType.HETEROZYGOUS, 0)
        val pairing = model.pairings.single { it.contentEquals(intArrayOf(0, 2, 1, 3)) }
        val initial = model.initialProbabilities(pairing)
        assertEquals(1.0, initial.sum(), 1e-12)
        for (state in 0 until 16) {
            val reachable = state / 4 in setOf(0, 2) && state % 4 in setOf(1, 3)
            assertEquals(if (reachable) 0.25 else 0.0, initial[state], 1e-12, "state $state")
        }
        // Each row of the log matrix sums to one in probability space.
        val logs = model.logMatricesByDistance(pairing, distances, 0.04, 1e6)
        for (position in distances.indices) {
            val matrix = logs(position)
            for (from in 0 until 16) {
                assertEquals(1.0, (0 until 16).sumOf { exp(matrix[from * 16 + it]) }, 1e-9, "row $from")
            }
        }
    }

    @Test
    fun testDenseTransitionStepMatchesTheMatrix() {
        val model = Ps4gCrossModel(CrossType.HETEROZYGOUS, 1)
        val pairing = model.pairings[2]
        val step = model.transitionStep(pairing, distances, 0.04, 1e6)
        val logs = model.logMatricesByDistance(pairing, distances, 0.04, 1e6)
        val vector = DoubleArray(16) { (it + 1).toDouble() }
        val forward = DoubleArray(16)
        val backward = DoubleArray(16)
        step.apply(2, vector, forward, true)
        step.apply(2, vector, backward, false)
        val matrix = logs(2).map { exp(it) }
        for (state in 0 until 16) {
            assertEquals((0 until 16).sumOf { vector[it] * matrix[it * 16 + state] }, forward[state], 1e-9)
            assertEquals((0 until 16).sumOf { matrix[state * 16 + it] * vector[it] }, backward[state], 1e-9)
        }
    }
}
