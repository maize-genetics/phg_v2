package net.maizegenetics.phgv2.pathing.ropebwt

import net.maizegenetics.phgv2.pathing.ropebwt.ContigSites.Companion.DELETED
import net.maizegenetics.phgv2.pathing.ropebwt.ContigSites.Companion.MAX_ALLELES_PER_SITE
import net.maizegenetics.phgv2.pathing.ropebwt.ContigSites.Companion.MISSING
import kotlin.math.ln

/**
 * Emission probabilities for a diploid HMM whose observations are **genotypes** rather than reads.
 *
 * A ps4g emission scores read mappings and multiplies its per-read term by a read count. A VCF
 * genotype is one call derived from an unknown depth, so there is no honest count to multiply by;
 * this model therefore scores one observation per site and nothing else. That is the whole reason it
 * exists rather than routing a VCF through a ps4g file.
 *
 * ## The model
 *
 * For a candidate founder pair the panel says what each founder carries, so the genotypes that pair
 * could produce are known by **Mendelian sampling**: each founder contributes one gamete drawn
 * uniformly from its own alleles, and the sample's genotype is the unordered pair of the two gametes.
 * With `pc` = [probCorrect] and `G` the observed genotype,
 *
 *     P(G | state) = pc * P(G | the pair's Mendelian sampling) + (1 - pc)
 *
 * and
 *
 *     P(G | (A,B)) = (1/|A|)(1/|B|) * #{ (alpha, beta) : alpha in A, beta in B, {alpha, beta} == G }
 *
 * where `|A|` counts A's alleles. Under the intended assumption -- a panel that is haploid or mostly
 * homozygous -- each founder has one allele, the pair's genotype is determined, and the inner
 * probability is 1 or 0:
 *
 * | state | predicts | `P(G \| state)` |
 * |---|---|---|
 * | (A, A) | {a, a} | 1 if `G = {a,a}`, else 0 |
 * | (A, B) | {a, b} | 1 if `G = {a,b}`, else 0 |
 *
 * Heterozygous panel sites need no special case, because the same formula covers them: with A
 * heterozygous for {a1, a2} and B homozygous, state (A, B) predicts {a1, b} and {a2, b} at one half
 * each. State (A, A) draws **two** gametes from A, which is selfing A -- {a1,a1}, {a1,a2}, {a2,a2} at
 * a quarter, a half, a quarter -- and is exactly right for an inbred descendant of a founder that was
 * not fully inbred itself.
 *
 * At `pc = 0.98` the resulting log emissions are
 *
 * | `P(G \| state)` | emission | ln |
 * |---|---|---|
 * | 1 | 1.0000 | 0.0000 |
 * | 1/2 | 0.5100 | -0.6733 |
 * | 1/4 | 0.2650 | -1.3280 |
 * | 0 | 0.0200 | -3.9120 |
 *
 * The `(1 - pc)` floor is not normalised over genotypes and does not need to be: it is the same for
 * every state at a position, so it cancels in every Viterbi comparison while keeping a mismatch
 * finite rather than negative infinity. [GameteSetEmissionProbability] uses the same device.
 *
 * ## Deletions
 *
 * A founder allele that deletes the site's base -- `<DEL>` or `*`, stored as [DELETED] -- is a gamete
 * like any other, but one that yields no reads. A sample descending from it is called in one of two
 * ways, depending on how its genotypes were made:
 *
 *  - as a **called deletion**, when the sample was called against the same assemblies as the panel:
 *    (D, B) predicts {DEL, b}, matched literally
 *  - as **hemizygous**, when it was called from reads: the deleted haplotype adds nothing and the other
 *    is read twice, so (D, B) predicts {b, b}
 *
 * Both count as a match. The two readings never apply to the same gamete pair at once -- {DEL, b} and
 * {b, b} differ -- so `matches/total` stays a probability. (D, D) predicts no reads at all, so only a
 * called {DEL, DEL} matches it.
 *
 * Without this, a deletion is just another allele, and every hemizygous call counts as a mismatch
 * against the state that is in fact true. Where a founder is deleted over a run of SNPs, as panels built
 * from assemblies often are, that pulls the path onto the other haplotype for the length of the
 * deletion: a false pair of crossovers.
 *
 * ## Absent data
 *
 * A **missing sample genotype** leaves every state at 0.0, so the site neither favours nor penalises
 * any path -- it simply carries no information.
 *
 * A **missing founder allele** is scored as a founder about which nothing is known: the average over
 * the founders that *are* called at the site. A gap in the panel is evidence neither for nor against
 * a founder, and the two obvious constants each read it as one or the other. A mismatch would count it
 * against the founder. A perfect match -- ln 1, which is what this model once used -- counts it *for*
 * the founder: a founder missing at many sites then tied with the true founder at every one of them
 * and beat every called founder that mismatched, so the path was drawn toward founders with the most
 * missing data, and composition then copied their no-calls into the output.
 *
 * Averaging over the called founders is the same as giving the missing founder each allele at the
 * frequency `f` the called founders carry it, a heterozygous founder contributing half of each:
 *
 * | state | `P(G \| state)` before the `pc` mixing |
 * |---|---|
 * | (M, B), M missing | `(1/\|B\|) * sum over beta in B of f(the allele completing G with beta)` |
 * | (M, M), the same founder | the mean over called founders C of `P(G \| (C, C))` |
 * | (M, N), two missing founders | `f(g)^2` for `G = {g, g}`, `2 f(g1) f(g2)` for `G = {g1, g2}` |
 *
 * At a site where every called founder carries the same allele this is 1 or 0, exactly as for a called
 * founder. Where no founder at all is called, every state stays at 0.0, since there is nothing to
 * average and the site cannot tell any two states apart.
 *
 * A sample allele **no founder carries** needs no handling: every state mismatches, every state gets
 * `ln(1 - pc)`, and the site again discriminates between nothing. The same is true of a site that is
 * monomorphic across the panel, where every state predicts the same genotype. Both cost a little time
 * and could be filtered by the caller, but neither distorts the path.
 *
 * ## Cost
 *
 * `O(nFounders^2)` per site with at most four allele comparisons per state, matching the state space
 * the Viterbi has to scan anyway. Where every founder is homozygous -- the common case -- only one
 * comparison of the four is reached. Each founder's alleles are read once per site, and a site with a
 * missing founder costs `O(nFounders)` more for the averages. A faster form is available if a dense
 * panel ever makes this the bottleneck: precompute per site which founders carry each of the sample's
 * two alleles, reducing the inner work to two array reads, at the cost of a second code path to keep
 * in step with this one.
 *
 * @param sites the panel and sample genotypes for one contig, allele-index encoded
 * @param sampleIndex which sample of [ContigSites.sampleNames] this instance scores
 * @param probCorrect the probability that a genotype call is right
 */
class VcfGenotypeEmissionProbability(
    val sites: ContigSites,
    val sampleIndex: Int,
    val probCorrect: Double
) {
    private val nFounders = sites.nFounders

    /**
     * `ln(pc * matches/total + (1 - pc))` for every ratio the Mendelian count can produce.
     * With at most two alleles per founder, `total` is 1, 2 or 4, so indexing by `[total][matches]`
     * covers every case and keeps `ln` out of the inner loop.
     */
    private val lnEmission: Array<DoubleArray> = Array(5) { total ->
        DoubleArray(total + 1) { matches ->
            ln(probCorrect * matches.toDouble() / total.coerceAtLeast(1) + (1.0 - probCorrect))
        }
    }

    /** Each founder's distinct alleles at the site in hand, and how many: 0 when uncalled. */
    private val gameteCount = IntArray(nFounders)
    private val gamete1 = IntArray(nFounders)
    private val gamete2 = IntArray(nFounders)

    /** Allele frequency among the called founders at the site in hand, indexed by [slot]. */
    private val frequency = DoubleArray(MAX_ALLELES_PER_SITE + 1)

    /** For a missing founder M: the log emission of (M, founder), and of (M, M). */
    private val lnWithMissing = DoubleArray(nFounders)

    /**
     * Natural log emission probabilities at [positionIndex], indexed by ordered pairs of founders as
     * `state = first * nFounders + second`, which is what [ViterbiHMM.viterbiOptimized] and its fast
     * paths expect.
     */
    fun getDiploidEmissionProbabilityArray(positionIndex: Int): DoubleArray {
        val probabilities = DoubleArray(nFounders * nFounders)

        val observed1 = sites.sampleAllele1(positionIndex, sampleIndex)
        val observed2 = sites.sampleAllele2(positionIndex, sampleIndex)
        // A missing genotype says nothing about any state, so every state stays at ln(1) = 0.
        if (observed1 == MISSING || observed2 == MISSING) return probabilities
        val allele1 = observed1.toInt()
        val allele2 = observed2.toInt()

        var missingFounders = 0
        for (founder in 0 until nFounders) {
            gameteCount[founder] = gametesOf(positionIndex, founder)
            if (gameteCount[founder] == 0) missingFounders++
        }
        // No founder is called, so there is nothing to average and every state is alike.
        if (missingFounders == nFounders) return probabilities
        var lnBothMissing = 0.0
        var lnSameMissing = 0.0
        if (missingFounders > 0) {
            val (both, same) = prepareMissing(allele1, allele2)
            lnBothMissing = ln(probCorrect * both + (1.0 - probCorrect))
            lnSameMissing = ln(probCorrect * same + (1.0 - probCorrect))
        }

        var pointer = 0
        for (first in 0 until nFounders) {
            val firstCount = gameteCount[first]
            for (second in 0 until nFounders) {
                val secondCount = gameteCount[second]
                if (firstCount == 0 || secondCount == 0) {
                    probabilities[pointer++] = when {
                        first == second -> lnSameMissing
                        firstCount == 0 && secondCount == 0 -> lnBothMissing
                        firstCount == 0 -> lnWithMissing[second]
                        else -> lnWithMissing[first]
                    }
                    continue
                }
                probabilities[pointer++] =
                    lnEmission[firstCount * secondCount][matches(first, second, allele1, allele2)]
            }
        }
        return probabilities
    }

    /**
     * [getDiploidEmissionProbabilityArray] restricted to the ordered pairs of [founders], indexed
     * `i * founders.size + j` for the pair (founders[i], founders[j]). The values are exactly those of the
     * full array; a missing founder is still averaged over every called founder at the site, not only
     * over [founders]. Costs `O(nFounders + founders.size^2)` per site rather than `O(nFounders^2)`.
     */
    fun getEmissionProbabilityArrayFor(positionIndex: Int, founders: IntArray): DoubleArray {
        val nPairFounders = founders.size
        val probabilities = DoubleArray(nPairFounders * nPairFounders)

        val observed1 = sites.sampleAllele1(positionIndex, sampleIndex)
        val observed2 = sites.sampleAllele2(positionIndex, sampleIndex)
        if (observed1 == MISSING || observed2 == MISSING) return probabilities
        val allele1 = observed1.toInt()
        val allele2 = observed2.toInt()

        var missingFounders = 0
        for (founder in 0 until nFounders) {
            gameteCount[founder] = gametesOf(positionIndex, founder)
            if (gameteCount[founder] == 0) missingFounders++
        }
        if (missingFounders == nFounders) return probabilities
        var lnBothMissing = 0.0
        var lnSameMissing = 0.0
        if (missingFounders > 0) {
            val (both, same) = prepareMissing(allele1, allele2)
            lnBothMissing = ln(probCorrect * both + (1.0 - probCorrect))
            lnSameMissing = ln(probCorrect * same + (1.0 - probCorrect))
        }

        var pointer = 0
        for (first in founders) {
            val firstCount = gameteCount[first]
            for (second in founders) {
                val secondCount = gameteCount[second]
                if (firstCount == 0 || secondCount == 0) {
                    probabilities[pointer++] = when {
                        first == second -> lnSameMissing
                        firstCount == 0 && secondCount == 0 -> lnBothMissing
                        firstCount == 0 -> lnWithMissing[second]
                        else -> lnWithMissing[first]
                    }
                    continue
                }
                probabilities[pointer++] =
                    lnEmission[firstCount * secondCount][matches(first, second, allele1, allele2)]
            }
        }
        return probabilities
    }

    /**
     * How many of the `|A| x |B|` gamete combinations of founders [first] and [second] give the observed
     * genotype {[allele1], [allele2]}. Unordered, since the sample VCF is unphased: {alpha, beta} and
     * {beta, alpha} are the same observation.
     */
    private fun matches(first: Int, second: Int, allele1: Int, allele2: Int): Int {
        var matches = 0
        for (firstGamete in 0 until gameteCount[first]) {
            val alpha = if (firstGamete == 0) gamete1[first] else gamete2[first]
            for (secondGamete in 0 until gameteCount[second]) {
                val beta = if (secondGamete == 0) gamete1[second] else gamete2[second]
                if (explains(alpha, beta, allele1, allele2)) matches++
            }
        }
        return matches
    }

    /**
     * Whether gametes [alpha] and [beta] can be observed as {[allele1], [allele2]}: literally, or as a
     * hemizygote when exactly one of them is [DELETED]. See "Deletions" in the class notes.
     */
    private fun explains(alpha: Int, beta: Int, allele1: Int, allele2: Int): Boolean =
        (alpha == allele1 && beta == allele2) || (alpha == allele2 && beta == allele1) ||
                (allele1 == allele2 && allele1 != DEL &&
                        ((alpha == DEL && beta == allele1) || (beta == DEL && alpha == allele1)))

    /**
     * Fills [frequency] from the called founders and [lnWithMissing] from it, for the site in hand,
     * and returns the probabilities before the `pc` mixing for two different missing founders and for
     * one missing founder paired with itself. See the class notes for the three forms.
     */
    private fun prepareMissing(allele1: Int, allele2: Int): Pair<Double, Double> {
        var called = 0
        var sameSum = 0.0
        for (founder in 0 until nFounders) {
            val count = gameteCount[founder]
            if (count == 0) continue
            called++
            frequency[slot(gamete1[founder])] += 1.0 / count
            if (count == 2) frequency[slot(gamete2[founder])] += 0.5
            sameSum += matches(founder, founder, allele1, allele2).toDouble() / (count * count)
        }
        val allele1Frequency = frequency[slot(allele1)] / called
        val allele2Frequency = frequency[slot(allele2)] / called
        // A hemizygous reading of {g, g}: one gamete is g and the other deleted. Zero at a site with no
        // deletion, which leaves the sums below exactly as they were.
        val hemizygous = allele1 == allele2 && allele1 != DEL
        val deletedFrequency = if (hemizygous) frequency[DELETED_SLOT] / called else 0.0

        for (founder in 0 until nFounders) {
            val count = gameteCount[founder]
            if (count == 0) continue
            // the missing founder supplies whichever allele completes the genotype with beta
            var sum = 0.0
            for (gamete in 0 until count) {
                val beta = if (gamete == 0) gamete1[founder] else gamete2[founder]
                if (beta == allele1) sum += allele2Frequency
                if (beta == allele2 && allele1 != allele2) sum += allele1Frequency
                if (hemizygous && deletedFrequency > 0.0 && beta == allele1) sum += deletedFrequency
                if (hemizygous && beta == DEL) sum += allele1Frequency
            }
            lnWithMissing[founder] = ln(probCorrect * sum / count + (1.0 - probCorrect))
        }

        // reset only what was touched, so the next site starts from zero
        for (founder in 0 until nFounders) {
            val count = gameteCount[founder]
            if (count == 0) continue
            frequency[slot(gamete1[founder])] = 0.0
            if (count == 2) frequency[slot(gamete2[founder])] = 0.0
        }
        var both = if (allele1 == allele2) allele1Frequency * allele1Frequency
                   else 2.0 * allele1Frequency * allele2Frequency
        if (deletedFrequency > 0.0) both += 2.0 * allele1Frequency * deletedFrequency
        return both to sameSum / called
    }

    /**
     * Writes [founder]'s distinct alleles at [site] into [gamete1] and [gamete2] and returns how many
     * there are: 0 when the founder has no call, 1 when it is haploid or homozygous, 2 when
     * heterozygous.
     *
     * Collapsing a homozygous call to one allele is what makes the Mendelian count come out right.
     * Were both halves of `a/a` kept, state (A, B) would enumerate four combinations rather than two
     * and `matches/total` would still be correct, but state (A, A) with A homozygous would report
     * 4/4 rather than 1/1 -- the same probability, yet reached through a `total` of 4, which would
     * then differ from the heterozygous case in a way the lookup table could not distinguish.
     */
    private fun gametesOf(site: Int, founder: Int): Int {
        val allele1 = sites.founderAllele1(site, founder)
        if (allele1 == MISSING) return 0
        val allele2 = sites.founderAllele2(site, founder)
        gamete1[founder] = allele1.toInt()
        if (allele2 == MISSING || allele2 == allele1) return 1
        gamete2[founder] = allele2.toInt()
        return 2
    }

    /** Where [allele] is counted in [frequency]: its index, or the last slot for [DELETED]. */
    private fun slot(allele: Int): Int = if (allele == DEL) DELETED_SLOT else allele

    private companion object {
        const val DEL = DELETED.toInt()
        const val DELETED_SLOT = MAX_ALLELES_PER_SITE
    }
}
