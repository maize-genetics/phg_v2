package net.maizegenetics.phgv2.pathing.ropebwt

/**
 * The transitions of a `--cross-type` for the ps4g commands, `impute-path-from-ps4g` and
 * `impute-bin-probabilities`, in the state space those commands use: ordered pairs of the sample's chosen
 * parent gametes in sorted gamete-index order, state `first * nParents + second`.
 *
 * An inbred cross has one model, [SelfingTransitions] over the two parents. A heterozygous cross has three,
 * one for each way to split the four parents into two pairs ([PAIRINGS]); the caller runs each and keeps
 * the one the reads favor, as `impute-path-from-vcf` does. A pairing maps [HeterozygousCrossTransitions]'s
 * labels 1a, 1b, 2a and 2b onto sorted parent indices, so the emissions need no reordering: only the
 * transitions and the initial distribution are relabeled.
 *
 * @param crossType one of [CrossType.NAMES]
 * @param generations generations of selfing after the F1
 */
class Ps4gCrossModel(val crossType: String, val generations: Int) {

    /** Parent gametes the cross draws on: 2 or 4. */
    val nParents = CrossType.founderCount(crossType)

    private val nStates = nParents * nParents

    private val heterozygous = if (crossType == CrossType.HETEROZYGOUS) HeterozygousCrossTransitions(generations) else null

    /** Rebuilt by [logMatricesByDistance], since its returned matrix is a shared buffer. */
    private fun inbred() = SelfingTransitions(generations, 2)

    /** The pairings to try, as label orders; one for an inbred cross. */
    val pairings: List<IntArray> = if (heterozygous != null) PAIRINGS else listOf(intArrayOf(0, 1))

    /** For each label state, the sorted-parent state it maps to under [pairing]. */
    private fun stateMap(pairing: IntArray) = IntArray(nStates) { label ->
        pairing[label / nParents] * nParents + pairing[label % nParents]
    }

    private fun relabelVector(values: DoubleArray, map: IntArray) =
        DoubleArray(nStates).also { for (label in 0 until nStates) it[map[label]] = values[label] }

    private fun relabelMatrix(values: DoubleArray, map: IntArray) =
        DoubleArray(nStates * nStates).also {
            for (from in 0 until nStates) for (to in 0 until nStates) {
                it[map[from] * nStates + map[to]] = values[from * nStates + to]
            }
        }

    /** Initial state log probabilities under [pairing], for the Viterbi path. */
    fun initialLogProbabilities(pairing: IntArray): DoubleArray =
        heterozygous?.let { relabelVector(it.initialLogProbabilities(), stateMap(pairing)) }
            ?: inbred().initialLogProbabilities()

    /** Initial state probabilities under [pairing], for the forward-backward recursion. */
    fun initialProbabilities(pairing: IntArray): DoubleArray =
        heterozygous?.let { relabelVector(it.initialProbabilities(), stateMap(pairing)) }
            ?: inbred().initialProbabilities()

    /**
     * Per-position log transition matrices under [pairing] for steps of [distances], for the Viterbi path.
     * The matrix returned may be a buffer reused by the next call, as [SelfingTransitions.logMatricesByDistance]'s is.
     */
    fun logMatricesByDistance(pairing: IntArray, distances: IntArray, probSwitch: Double,
                              referenceDistance: Double): (positionIndex: Int) -> DoubleArray {
        if (heterozygous == null) return inbred().logMatricesByDistance(distances, probSwitch, referenceDistance)
        val map = stateMap(pairing)
        val cache = HashMap<Int, DoubleArray>()
        // As in HeterozygousCrossTransitions.logMatricesByDistance, a zero-length step is floored at one unit.
        val byPosition = Array(distances.size) { position ->
            val distance = distances[position].coerceAtLeast(1)
            cache.getOrPut(distance) {
                relabelMatrix(heterozygous.logTransitions(
                    SelfingTransitions.recombinationFraction(distance.toDouble(), probSwitch, referenceDistance)), map)
            }
        }
        return { position -> byPosition[position] }
    }

    /** The forward-backward transition step under [pairing] for steps of [distances]. */
    fun transitionStep(pairing: IntArray, distances: IntArray, probSwitch: Double,
                       referenceDistance: Double): TransitionStep {
        if (heterozygous == null) return SelfingTransitionStep(inbred(), distances, probSwitch, referenceDistance)
        require(probSwitch > 0.0 && probSwitch < 1.0) { "prob-switch must be between 0 and 1 exclusive" }
        require(referenceDistance > 0.0) { "reference distance must be positive" }
        val map = stateMap(pairing)
        val cache = HashMap<Int, DoubleArray>()
        val byPosition = Array(distances.size) { position ->
            val distance = distances[position].coerceAtLeast(1)
            cache.getOrPut(distance) {
                relabelMatrix(heterozygous.transitions(
                    SelfingTransitions.recombinationFraction(distance.toDouble(), probSwitch, referenceDistance)), map)
            }
        }
        return DenseTransitionStep(nStates, byPosition)
    }

    /** "(a, b) x (c, d)": the parents under [pairing], from the sorted parent names. */
    fun describe(pairing: IntArray, sortedNames: List<String>): String =
        if (heterozygous == null) sortedNames.joinToString(" x ")
        else "(${sortedNames[pairing[0]]}, ${sortedNames[pairing[1]]}) x (${sortedNames[pairing[2]]}, ${sortedNames[pairing[3]]})"
}

/**
 * A forward-backward transition step from a dense matrix per position, flattened `from * nStates + to`.
 * Each step costs O(nStates^2), so this is for the 16 states of a heterozygous cross.
 */
class DenseTransitionStep(private val nStates: Int, private val byPosition: Array<DoubleArray>) : TransitionStep {
    override fun apply(position: Int, vector: DoubleArray, out: DoubleArray, forward: Boolean) {
        val matrix = byPosition[position]
        if (forward) {
            for (to in 0 until nStates) {
                var sum = 0.0
                for (from in 0 until nStates) sum += vector[from] * matrix[from * nStates + to]
                out[to] = sum
            }
        } else {
            for (from in 0 until nStates) {
                var sum = 0.0
                val base = from * nStates
                for (to in 0 until nStates) sum += matrix[base + to] * vector[to]
                out[from] = sum
            }
        }
    }
}
