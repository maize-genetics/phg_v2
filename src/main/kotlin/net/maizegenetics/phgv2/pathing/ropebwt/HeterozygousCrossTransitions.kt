package net.maizegenetics.phgv2.pathing.ropebwt

import kotlin.math.ln
import kotlin.math.ln1p

/**
 * Diploid transitions for progeny of a cross between two **heterozygous** diploid parents,
 * P1 = (1a, 1b) and P2 = (2a, 2b), after [generations] generations of selfing: 0 is the F1 itself, 1 the
 * S1 (= F2), and so on. This is `--cross-type heterozygous`.
 *
 * Such progeny descend from four founder haplotypes in two pairs. In the F1, the first haplotype is a
 * recombinant of 1a and 1b and the second a recombinant of 2a and 2b, so each switches only within its own
 * parent's pair, at the rate of one meiosis. Selfing then adds what [SelfingTransitions] models for an
 * inbred cross -- homozygous breakpoints, and heterozygous segments that shorten each generation -- while the
 * F1's own within-pair switches are inherited: a heterozygous segment (1a, 2a) can become (1b, 2a).
 *
 * The transitions are the exact two-locus ones, derived as [SelfingTransitions.biparentalTransitions]
 * derives them. Two loci a recombination fraction `r` apart are followed through one meiosis in each
 * parent, which makes the F1, and then through [generations] selfings; the step from the first locus's
 * ordered genotype to the second's is read off as a conditional probability. The states are ordered pairs
 * of the four labels, `first * 4 + second`, with 1a = 0, 1b = 1, 2a = 2 and 2b = 3. In the F1 the first
 * haplotype is P1's and the second P2's, so states such as (2a, 1a) are unreachable there; selfing orders
 * the two haplotypes at random.
 *
 * Which two of a sample's four founders form a parent is not known from the data alone; the caller tries
 * each of the three pairings and maps the founders onto the labels accordingly.
 *
 * As in [SelfingTransitions], `r` comes from `--prob-switch` and `--prob-switch-distance` through
 * Haldane's map, so it still acts as a smoothing parameter: this class fixes the shape of the transitions,
 * not the rate. The leaving probabilities are sums of products with no cancellation, so they stay accurate
 * when `r` is far below the double-precision step at 1; staying is one minus their sum.
 *
 * @param generations generations of selfing after the F1, at least 0
 */
class HeterozygousCrossTransitions(val generations: Int) {

    companion object {
        /** Founder labels: P1's haplotypes 1a and 1b, P2's 2a and 2b. */
        const val N_LABELS = 4
        const val N_STATES = N_LABELS * N_LABELS

        /** ln(0), floored like the other recursions so an impossible step is finite. */
        private const val LN_ZERO = -1.0e6

        private fun haplotype(locus1: Int, locus2: Int) = locus1 * N_LABELS + locus2
        private fun atLocus1(haplotype: Int) = haplotype / N_LABELS
        private fun atLocus2(haplotype: Int) = haplotype % N_LABELS
    }

    init {
        require(generations >= 0) { "selfing generations must be at least 0, not $generations" }
    }

    /**
     * The two-locus distribution of ordered individuals, indexed `haplotype1 * 16 + haplotype2`, each
     * haplotype `(label at locus 1) * 4 + (label at locus 2)`.
     */
    private fun individuals(r: Double): DoubleArray {
        // One gamete from a parent whose haplotypes are labels x and y at both loci.
        fun parentGametes(x: Int, y: Int) = DoubleArray(N_STATES).also {
            it[haplotype(x, x)] += (1.0 - r) / 2.0
            it[haplotype(y, y)] += (1.0 - r) / 2.0
            it[haplotype(x, y)] += r / 2.0
            it[haplotype(y, x)] += r / 2.0
        }
        val fromP1 = parentGametes(0, 1)
        val fromP2 = parentGametes(2, 3)
        var individuals = DoubleArray(N_STATES * N_STATES)
        for (h1 in 0 until N_STATES) for (h2 in 0 until N_STATES) {
            individuals[h1 * N_STATES + h2] = fromP1[h1] * fromP2[h2]
        }

        val gametes = DoubleArray(N_STATES)
        repeat(generations) {
            val next = DoubleArray(N_STATES * N_STATES)
            for (individual in individuals.indices) {
                val p = individuals[individual]
                if (p == 0.0) continue
                val h1 = individual / N_STATES
                val h2 = individual % N_STATES
                gametes.fill(0.0)
                gametes[h1] += (1.0 - r) / 2.0
                gametes[h2] += (1.0 - r) / 2.0
                gametes[haplotype(atLocus1(h1), atLocus2(h2))] += r / 2.0
                gametes[haplotype(atLocus1(h2), atLocus2(h1))] += r / 2.0
                for (g1 in 0 until N_STATES) {
                    val p1 = gametes[g1]
                    if (p1 == 0.0) continue
                    for (g2 in 0 until N_STATES) {
                        val p2 = gametes[g2]
                        if (p2 != 0.0) next[g1 * N_STATES + g2] += p * p1 * p2
                    }
                }
            }
            individuals = next
        }
        return individuals
    }

    /** Joint distribution of the ordered genotypes at the two loci, flattened `genotype1 * 16 + genotype2`. */
    private fun joint(r: Double): DoubleArray {
        val individuals = individuals(r)
        val joint = DoubleArray(N_STATES * N_STATES)
        for (individual in individuals.indices) {
            val p = individuals[individual]
            if (p == 0.0) continue
            val h1 = individual / N_STATES
            val h2 = individual % N_STATES
            val genotype1 = atLocus1(h1) * N_LABELS + atLocus1(h2)
            val genotype2 = atLocus2(h1) * N_LABELS + atLocus2(h2)
            joint[genotype1 * N_STATES + genotype2] += p
        }
        return joint
    }

    /**
     * The single-locus distribution of ordered genotypes, which is also the stationary distribution of the
     * transitions. It does not depend on `r`.
     */
    fun initialProbabilities(): DoubleArray {
        val joint = joint(0.0)
        return DoubleArray(N_STATES) { from -> (0 until N_STATES).sumOf { joint[from * N_STATES + it] } }
    }

    /** ln of [initialProbabilities], with unreachable states floored. */
    fun initialLogProbabilities(): DoubleArray =
        initialProbabilities().map { if (it > 0.0) ln(it) else LN_ZERO }.toDoubleArray()

    /**
     * The two-locus transition across recombination fraction [r], flattened `from * 16 + to`: the
     * probability of each ordered genotype at a locus given the one a distance `r` before it. A row whose
     * genotype cannot occur stays where it is.
     */
    fun transitions(r: Double): DoubleArray {
        require(r in 0.0..0.5) { "recombination fraction must be between 0 and 0.5, not $r" }
        val joint = joint(r)
        val transitions = DoubleArray(N_STATES * N_STATES)
        for (from in 0 until N_STATES) {
            val marginal = (0 until N_STATES).sumOf { joint[from * N_STATES + it] }
            var leaving = 0.0
            if (marginal > 0.0) {
                for (to in 0 until N_STATES) {
                    if (to == from) continue
                    transitions[from * N_STATES + to] = joint[from * N_STATES + to] / marginal
                    leaving += transitions[from * N_STATES + to]
                }
            }
            transitions[from * N_STATES + from] = 1.0 - leaving
        }
        return transitions
    }

    /** ln of [transitions], staying taken as ln1p of minus the leaving total to keep its precision. */
    fun logTransitions(r: Double): DoubleArray {
        val p = transitions(r)
        val logs = DoubleArray(N_STATES * N_STATES)
        for (from in 0 until N_STATES) {
            var leaving = 0.0
            for (to in 0 until N_STATES) {
                if (to == from) continue
                val value = p[from * N_STATES + to]
                leaving += value
                logs[from * N_STATES + to] = if (value > 0.0) ln(value) else LN_ZERO
            }
            logs[from * N_STATES + from] = ln1p(-leaving)
        }
        return logs
    }

    /**
     * Per-position log transition matrices for steps of [distances], as from [stepDistances], for the
     * general Viterbi scan. Element `i` governs the step into position `i`. Matrices are cached by
     * distance and shared, so the returned function is safe to call from several threads; callers must
     * not modify what it returns.
     */
    fun logMatricesByDistance(
        distances: IntArray,
        probSwitch: Double,
        referenceDistance: Double
    ): (positionIndex: Int) -> DoubleArray {
        require(probSwitch > 0.0 && probSwitch < 1.0) { "prob-switch must be between 0 and 1 exclusive" }
        require(referenceDistance > 0.0) { "reference distance must be positive" }
        val cache = HashMap<Int, DoubleArray>()
        // As in transitionLogsByDistance, a zero-length step is floored at one unit.
        val byPosition = Array(distances.size) { position ->
            val distance = distances[position].coerceAtLeast(1)
            cache.getOrPut(distance) {
                logTransitions(SelfingTransitions.recombinationFraction(distance.toDouble(), probSwitch, referenceDistance))
            }
        }
        return { position -> byPosition[position] }
    }
}
