package net.maizegenetics.phgv2.pathing.ropebwt

import net.maizegenetics.phgv2.pathing.ropebwt.Ps4gFileReader.Ps4gGameteSet
import org.apache.logging.log4j.LogManager
import kotlin.math.exp
import kotlin.math.ln
import kotlin.math.ln1p

/**
 * Emission probabilities for the diploid HMM that classify each read's site as identical-by-state
 * or divergent between the two founders of the candidate state, reading that classification off the
 * observed gamete set rather than from any precomputed sharing estimate.
 *
 * For a candidate state (A, B) and an observed gamete set G, split the reads that mapped correctly
 * by whether A and B carry the same sequence at that site:
 *
 *     P(G | AB) = P(G | AB, A=B) P(A=B) + P(G | AB, A!=B) P(A!=B)
 *
 * A correctly mapped read from an A=B site matches both founders, so it appears as `ab`. A
 * correctly mapped read from an A!=B site matches exactly one, with equal chance of either. With
 * `pc` = [probCorrect] and `pe` = 1 - pc, that gives the whole model:
 *
 * | state | G contains | probability |
 * |---|---|---|
 * | (A, A) | A | pc |
 * | (A, A) | not A | pe |
 * | (A, B) | both A and B | pc |
 * | (A, B) | exactly one of A, B | 0.5 * pc |
 * | (A, B) | neither | pe |
 *
 * A homozygous state is just the case where every site is an A=B site, which is why the first two
 * rows carry no factor of one half.
 *
 * Gamete sets combine as the probability of the single observed *sequence* of gamete sets, i.e. the
 * product of their individual probabilities with no multinomial coefficient.
 *
 * ## Presence/absence correction
 *
 * The rule above assumes both founders have sequence at the site. Where one does not -- a deletion,
 * an assembly gap, or a region where its anchors are not unique -- every correctly mapped read
 * matches the other founder alone, and the model reads that as evidence for homozygosity. Each such
 * read contributes `ln 0.5` = -0.693 toward the homozygous state, so a run of roughly
 * `ln(pnn/psn) / 0.693` one-sided reads forces a false switch: about 32 at a per-step switch
 * probability of 1e-9 (the former `--prob-same` default) with six candidate parents.
 *
 * Given a [PresenceTable], a founder whose anchor presence in the window is at or below
 * [pavThreshold] is treated as absent, and the heterozygous state then predicts exactly what the
 * homozygous state for the *present* founder predicts:
 *
 * | state (A, B), B absent | G contains | probability |
 * |---|---|---|
 * | | A | pc |
 * | | not A | pe |
 *
 * At full strength the two states tie, which is what the evidence supports: with B absent there is
 * genuinely nothing separating (A, A) from (A, B).
 *
 * [pavDamping] scales the correction: the divergent-site probability becomes `0.5^(1 - damping) *
 * pc` where the founder is flagged absent. At 0 the model is unchanged; at 1 the states tie, as
 * above. Intermediate values reduce the per-read penalty -- and so the rate at which a run of
 * one-sided reads accumulates toward a false switch -- while keeping the heterozygous state
 * strictly below the homozygous one.
 *
 * Scoring is monotonic in [pavDamping] and full strength was best on every benchmark tried: F1
 * arms (false-homozygous sequence down 65-90%), a balanced F2 panel where over-correction would
 * show up and does not overwhelm the gain (+0.35 concordance, +11.6 breakpoint F1, against a
 * measured cost of -0.14 AA recall and -1.47 breakpoint recall), and the maize
 * simulated-validation corpus.
 *
 * State (B, B) is unaffected in all cases and still scores badly, correctly, since a B/B individual
 * could not produce reads where B is absent.
 *
 * Instead of a [PresenceTable], a [FounderAbsence] can say directly which founders are absent at
 * each position. A haplotype graph knows this exactly -- a founder with no haplotype in a reference
 * range -- so [pavThreshold] does not apply; [pavDamping] does. Supply one or the other, not both.
 *
 * ## Mappability shares
 *
 * The one half in the one-sided cell assumes each founder of (A, B) contributes half of the reads
 * that separate them. With [mappabilityByPosition], founder A's share at a position is instead
 * `w_A = m_A / (m_A + m_B)`, where m is the founder's mappable length there (the union mappable
 * length U of an [IntervalTable], with its pseudo-count):
 *
 * | state (A, B) | G contains | probability |
 * |---|---|---|
 * | | both A and B | pc |
 * | | A, not B | w_A * pc |
 * | | B, not A | w_B * pc |
 * | | neither | pe |
 *
 * Homozygous states are unchanged. A founder with no mappable sequence gets a share near zero, so
 * shares also do what the presence/absence correction does; the two are not combined.
 *
 * ## Outlier weight
 *
 * With [outlierWeight] δ > 0, each state's emission is mixed with the mean over the states being
 * scored: `E' = (1 - δ) E + δ mean(E)`, computed in log space. The homozygous array (a haploid path)
 * averages over the founders, the diploid array over all ordered pairs. This caps how far a single
 * position can push the path, which otherwise grows without limit with the number of reads. The
 * mixture leaves a position with no reads flat.
 */
class GameteSetEmissionProbability(
    val readMap: Map<Int, MutableList<Ps4gGameteSet>>,
    parentSet: Set<Int>,
    val probCorrect: Double,
    val presenceTable: PresenceTable? = null,
    val contig: String = "",
    val gameteIndexMap: Map<Int, String> = emptyMap(),
    val binSize: Int = 256,
    val pavThreshold: Double = 0.02,
    val pavDamping: Double = 1.0,
    val founderAbsence: FounderAbsence? = null,
    val mappabilityByPosition: Map<Int, DoubleArray>? = null,
    val outlierWeight: Double = 0.0
) {
    val parentList = parentSet.sorted()
    val nParents = parentList.size
    val positionList = readMap.keys.sorted()

    private val myLogger = LogManager.getLogger(GameteSetEmissionProbability::class.java)

    private val parentToLocal = parentList.mapIndexed { index, originalIndex -> Pair(originalIndex, index) }.toMap()

    private val parentNames = parentList.map { gameteIndexMap[it] ?: "" }

    private val lnCorrect = ln(probCorrect)
    private val lnHalfCorrect = ln(0.5 * probCorrect)
    private val lnIncorrect = ln(1.0 - probCorrect)

    private val lnKeep = ln1p(-outlierWeight)
    private val lnOutlier = ln(outlierWeight)

    /**
     * ln(share x pc) for the one-sided cell, indexed `present * nParents + missing`: the founder in G
     * first, the one not in G second. ln(0.5 pc) everywhere without mappability shares.
     */
    private val lnOneSided = DoubleArray(nParents * nParents) { lnHalfCorrect }

    /** Parent-local mappability at the current position, refilled by [setShares]. */
    private val localMappable = DoubleArray(nParents)

    /** ln(0.5^(1-damping) * pc): the divergent-site value where a founder is flagged absent. */
    private val lnDampedCorrect =
        ln(Math.pow(0.5, 1.0 - pavDamping.coerceIn(0.0, 1.0)) * probCorrect)

    /** Reused across positions so no allocation happens per bin. */
    private val inGameteSet = BooleanArray(nParents)
    private val localBuffer = IntArray(nParents)

    private val useTable: Boolean
    private val absent = BooleanArray(nParents)
    private var cachedWindow = Int.MIN_VALUE
    private var flaggedWindows = 0
    private var totalWindows = 0

    /** True when either a presence table or a [FounderAbsence] drives the correction. */
    private val correctAbsence: Boolean

    init {
        require(presenceTable == null || founderAbsence == null) {
            "Supply a presence table or a founder absence source, not both"
        }
        val table = presenceTable
        useTable = table != null && contig.isNotEmpty() && table.hasContig(contig) &&
                parentNames.none { it.isEmpty() } &&
                table.missingTaxa(parentNames).isEmpty()
        if (table != null && !useTable) myLogger.warn(
            "Presence table unusable on $contig; running without the presence/absence correction"
        )
        correctAbsence = useTable || founderAbsence != null
        require(outlierWeight in 0.0..<1.0) { "outlier weight must be at least 0 and below 1" }
        require(mappabilityByPosition == null || !correctAbsence) {
            "Mappability shares replace the presence/absence correction; supply one or the other"
        }
    }

    /** Fills [lnOneSided] from the founders' mappability at [position]. */
    private fun setShares(position: Int) {
        val mappable = mappabilityByPosition!![position]
        require(mappable != null) { "No mappability for position $position" }
        for (local in 0 until nParents) localMappable[local] = mappable[parentList[local]]
        for (present in 0 until nParents) for (missing in 0 until nParents) {
            lnOneSided[present * nParents + missing] =
                ln(localMappable[present] / (localMappable[present] + localMappable[missing])) + lnCorrect
        }
    }

    /**
     * Mixes each emission with the mean over all of them, `E' = (1 - δ) E + δ mean(E)`, in log space.
     */
    private fun applyOutlierWeight(logProbabilities: DoubleArray) {
        if (outlierWeight == 0.0) return
        var maximum = Double.NEGATIVE_INFINITY
        for (value in logProbabilities) if (value > maximum) maximum = value
        var total = 0.0
        for (value in logProbabilities) total += exp(value - maximum)
        val lnBackground = lnOutlier + maximum + ln(total) - ln(logProbabilities.size.toDouble())
        for (index in logProbabilities.indices) {
            logProbabilities[index] = logAddExp(lnKeep + logProbabilities[index], lnBackground)
        }
    }

    private fun logAddExp(first: Double, second: Double): Double {
        val larger = maxOf(first, second)
        return larger + ln1p(exp(minOf(first, second) - larger))
    }

    private fun setWindow(binPosition: Int) {
        val table = presenceTable!!
        val window = (binPosition.toLong() * binSize / table.windowSize).toInt()
        if (window == cachedWindow) return
        cachedWindow = window
        totalWindows++
        var any = false
        for (i in 0 until nParents) {
            val p = table.presence(contig, window, parentNames[i])
            absent[i] = !p.isNaN() && p <= pavThreshold
            if (absent[i]) any = true
        }
        if (any) flaggedWindows++
    }

    /**
     * Natural log emission probabilities at [positionIndex] for the homozygous states only, indexed
     * by the sorted parent list -- the diagonal of [getDiploidEmissionProbabilityArray].
     *
     * A homozygous state has no divergent sites and no absent-founder case, so this reduces to
     * counting reads that hit the founder: `k ln(pc) + (n - k) ln(1 - pc)`. The presence/absence
     * correction never applies, since it only rewrites the one-sided heterozygous cell.
     *
     * Used where only the diagonal can be reached -- a haploid path, or a diploid path at an
     * inbreeding coefficient of 1 -- so that nParents values are computed per bin rather than
     * nParents squared, of which all but nParents would be discarded.
     */
    fun getHomozygousEmissionProbabilityArray(positionIndex: Int): DoubleArray {
        val position = positionList[positionIndex]
        val gameteSets = readMap[position]!!
        val probabilities = DoubleArray(nParents)

        for (gameteSet in gameteSets) {
            val count = gameteSet.count
            var size = 0
            for (gamete in gameteSet.gameteIndices) {
                val index = parentToLocal[gamete]
                if (index != null) {
                    localBuffer[size++] = index
                    inGameteSet[index] = true
                }
            }
            for (i in 0 until nParents) {
                probabilities[i] += count * (if (inGameteSet[i]) lnCorrect else lnIncorrect)
            }
            for (a in 0 until size) inGameteSet[localBuffer[a]] = false
        }
        applyOutlierWeight(probabilities)
        return probabilities
    }

    /**
     * Natural log emission probabilities at [positionIndex], indexed by ordered pairs of the sorted
     * parent list, as [ViterbiHMM.viterbiOptimized] expects.
     */
    fun getDiploidEmissionProbabilityArray(positionIndex: Int): DoubleArray {
        val position = positionList[positionIndex]
        if (useTable) setWindow(position)
        else founderAbsence?.markAbsent(position, absent)
        if (mappabilityByPosition != null) setShares(position)
        val gameteSets = readMap[position]!!
        val probabilities = DoubleArray(nParents * nParents)

        for (gameteSet in gameteSets) {
            val count = gameteSet.count
            var size = 0
            for (gamete in gameteSet.gameteIndices) {
                val index = parentToLocal[gamete]
                if (index != null) {
                    localBuffer[size++] = index
                    inGameteSet[index] = true
                }
            }
            var pointer = 0
            for (i in 0 until nParents) {
                val hasFirst = inGameteSet[i]
                for (j in 0 until nParents) {
                    val hasSecond = inGameteSet[j]
                    // Start from the uncorrected rule, then override the single case the
                    // presence/absence correction is about: exactly one founder in G, and the
                    // MISSING one is the one flagged absent. Every other case is untouched, so
                    // damping 0 reproduces the uncorrected model exactly.
                    val base = when {
                        i == j -> if (hasFirst) lnCorrect else lnIncorrect
                        hasFirst && hasSecond -> lnCorrect          // A = B at this site
                        hasFirst -> lnOneSided[i * nParents + j]    // A != B at this site, read from A
                        hasSecond -> lnOneSided[j * nParents + i]   // A != B at this site, read from B
                        else -> lnIncorrect
                    }
                    val corrected = if (correctAbsence && i != j && (hasFirst != hasSecond) &&
                        ((hasFirst && absent[j] && !absent[i]) || (hasSecond && absent[i] && !absent[j]))
                    ) lnDampedCorrect else base
                    probabilities[pointer++] += count * corrected
                }
            }
            for (a in 0 until size) inGameteSet[localBuffer[a]] = false
        }
        applyOutlierWeight(probabilities)
        return probabilities
    }

    /**
     * Marks which candidate founders are absent at a position, for the presence/absence correction.
     */
    fun interface FounderAbsence {
        /**
         * Sets `absent[i]` for every founder `i` of the sorted parent list at [position], the key of
         * the read map. Every element must be written, since the array is reused across positions.
         */
        fun markAbsent(position: Int, absent: BooleanArray)
    }

    /** Fraction of visited windows in which at least one candidate founder was flagged absent. */
    fun flaggedWindowFraction(): Double =
        if (totalWindows == 0) 0.0 else flaggedWindows.toDouble() / totalWindows
}
