package net.maizegenetics.phgv2.pathing.ropebwt

import net.maizegenetics.phgv2.pathing.ropebwt.ContigSites.Companion.DELETED
import net.maizegenetics.phgv2.pathing.ropebwt.ContigSites.Companion.MISSING
import org.junit.jupiter.api.Assertions.*
import org.junit.jupiter.api.Test
import kotlin.math.abs
import kotlin.math.ln
import kotlin.random.Random

class VcfGenotypeEmissionProbabilityTest {

    private val probCorrect = 0.98
    private val match = 0.0
    private val mismatch = ln(1.0 - probCorrect)
    private val half = ln(0.5 * probCorrect + (1.0 - probCorrect))
    private val quarter = ln(0.25 * probCorrect + (1.0 - probCorrect))

    /**
     * Builds one site. Each founder and each sample is given as a pair of allele indices, with
     * [MISSING] for a no-call; a homozygous or haploid call repeats its allele.
     */
    private fun oneSite(
        founders: List<Pair<Int, Int>>,
        sample: Pair<Int, Int>,
        position: Int = 100
    ): VcfGenotypeEmissionProbability {
        val founderAlleles = ByteArray(founders.size * 2)
        founders.forEachIndexed { index, (first, second) ->
            founderAlleles[index * 2] = first.toByte()
            founderAlleles[index * 2 + 1] = second.toByte()
        }
        val sites = ContigSites(
            contig = "chr1",
            founderNames = founders.indices.map { "founder$it" },
            sampleNames = listOf("sample"),
            positions = intArrayOf(position),
            founderAlleles = founderAlleles,
            sampleAlleles = byteArrayOf(sample.first.toByte(), sample.second.toByte())
        )
        return VcfGenotypeEmissionProbability(sites, 0, probCorrect)
    }

    private fun DoubleArray.state(first: Int, second: Int, nFounders: Int) = this[first * nFounders + second]

    // ---------------------------------------------------------------- the homozygous-panel table

    @Test
    fun aHomozygousPairPredictsExactlyOneGenotype() {
        // founder0 = allele 0, founder1 = allele 1. Sample is heterozygous 0/1, so only the pairs
        // that combine one of each explain it.
        val emissions = oneSite(listOf(0 to 0, 1 to 1), 0 to 1).getDiploidEmissionProbabilityArray(0)
        assertEquals(match, emissions.state(0, 1, 2), 1e-12, "(f0, f1) predicts {0,1}")
        assertEquals(match, emissions.state(1, 0, 2), 1e-12, "the reversed pair predicts the same, unphased")
        assertEquals(mismatch, emissions.state(0, 0, 2), 1e-12, "(f0, f0) predicts {0,0}")
        assertEquals(mismatch, emissions.state(1, 1, 2), 1e-12, "(f1, f1) predicts {1,1}")
    }

    @Test
    fun aHomozygousSampleIsExplainedOnlyByTheMatchingHomozygousPair() {
        val emissions = oneSite(listOf(0 to 0, 1 to 1), 1 to 1).getDiploidEmissionProbabilityArray(0)
        assertEquals(match, emissions.state(1, 1, 2), 1e-12)
        assertEquals(mismatch, emissions.state(0, 0, 2), 1e-12)
        assertEquals(mismatch, emissions.state(0, 1, 2), 1e-12)
        assertEquals(mismatch, emissions.state(1, 0, 2), 1e-12)
    }

    @Test
    fun twoFoundersCarryingTheSameAlleleAreIndistinguishable() {
        // A site monomorphic across the panel discriminates between nothing, which is correct rather
        // than a defect -- it just costs time.
        val emissions = oneSite(listOf(0 to 0, 0 to 0), 0 to 0).getDiploidEmissionProbabilityArray(0)
        assertTrue(emissions.all { it == match }, "every state predicts {0,0}: ${emissions.toList()}")
    }

    // ---------------------------------------------------------------- Mendelian sampling

    @Test
    fun aHeterozygousFounderSplitsItsGameteBetweenTwoAlleles() {
        // founder0 is het {0,1}, founder1 is homozygous 0. State (f0, f1) predicts {0,0} and {1,0},
        // each at one half.
        val founders = listOf(0 to 1, 0 to 0)
        val onZeroZero = oneSite(founders, 0 to 0).getDiploidEmissionProbabilityArray(0)
        assertEquals(half, onZeroZero.state(0, 1, 2), 1e-12, "{0,0} is one of the two outcomes")
        val onZeroOne = oneSite(founders, 0 to 1).getDiploidEmissionProbabilityArray(0)
        assertEquals(half, onZeroOne.state(0, 1, 2), 1e-12, "{0,1} is the other")
        val onOneOne = oneSite(founders, 1 to 1).getDiploidEmissionProbabilityArray(0)
        assertEquals(mismatch, onOneOne.state(0, 1, 2), 1e-12, "{1,1} needs two copies of allele 1")
    }

    @Test
    fun aHomozygousStateOnAHeterozygousFounderIsSelfing() {
        // State (f0, f0) with f0 het {0,1} draws two independent gametes from f0, so it predicts
        // {0,0}, {0,1}, {1,1} at a quarter, a half, a quarter. This is the row most easily got
        // wrong: collapsing it to "predicts {0,1}" would be treating the founder as a single gamete.
        val founders = listOf(0 to 1)
        assertEquals(quarter, oneSite(founders, 0 to 0).getDiploidEmissionProbabilityArray(0)[0], 1e-12)
        assertEquals(half, oneSite(founders, 0 to 1).getDiploidEmissionProbabilityArray(0)[0], 1e-12)
        assertEquals(quarter, oneSite(founders, 1 to 1).getDiploidEmissionProbabilityArray(0)[0], 1e-12)
    }

    @Test
    fun aHomozygousStateOnAHomozygousFounderIsCertain() {
        // The counterpart of the row above: with f0 homozygous there is only one gamete, so the
        // selfed genotype is determined. The gamete collapse is what keeps this at 1/1 rather than
        // arriving at 4/4 through a different denominator.
        val emissions = oneSite(listOf(0 to 0), 0 to 0).getDiploidEmissionProbabilityArray(0)
        assertEquals(match, emissions[0], 1e-12)
        assertEquals(mismatch, oneSite(listOf(0 to 0), 0 to 1).getDiploidEmissionProbabilityArray(0)[0], 1e-12)
    }

    @Test
    fun bothFoundersHeterozygousGivesQuarters() {
        // f0 het {0,1}, f1 het {0,1}. State (f0, f1) has four equally likely gamete combinations:
        // {0,0} once, {0,1} twice, {1,1} once.
        val founders = listOf(0 to 1, 0 to 1)
        assertEquals(quarter, oneSite(founders, 0 to 0).getDiploidEmissionProbabilityArray(0).state(0, 1, 2), 1e-12)
        assertEquals(half, oneSite(founders, 0 to 1).getDiploidEmissionProbabilityArray(0).state(0, 1, 2), 1e-12)
        assertEquals(quarter, oneSite(founders, 1 to 1).getDiploidEmissionProbabilityArray(0).state(0, 1, 2), 1e-12)
    }

    @Test
    fun theMendelianCountMatchesABruteForceEnumeration() {
        // An independent implementation over random sites, including heterozygous founders and
        // multi-allelic sites, so the optimised gamete collapse cannot quietly disagree with the
        // definition it is meant to implement.
        val random = Random(20260924)
        val nFounders = 4
        val nAlleles = 3
        repeat(300) {
            val founders = (0 until nFounders).map {
                if (random.nextInt(4) == 0) MISSING.toInt() to MISSING.toInt()
                else random.nextInt(nAlleles) to random.nextInt(nAlleles)
            }
            val sample = random.nextInt(nAlleles) to random.nextInt(nAlleles)
            val actual = oneSite(founders, sample).getDiploidEmissionProbabilityArray(0)

            // The Mendelian probability, before the pc mixing, of two founders' gamete lists.
            fun mendel(firstGametes: List<Int>, secondGametes: List<Int>): Double {
                var matches = 0
                for (firstAllele in firstGametes) for (secondAllele in secondGametes) {
                    if ((firstAllele == sample.first && secondAllele == sample.second) ||
                        (firstAllele == sample.second && secondAllele == sample.first)) matches++
                }
                return matches.toDouble() / (firstGametes.size * secondGametes.size)
            }
            // A missing founder is replaced by each called founder in turn and the results averaged;
            // two different missing founders by every ordered pair of called founders; one missing
            // founder paired with itself by each called founder paired with itself.
            val called = founders.map { gametesByHand(it) }.filter { it.isNotEmpty() }
            for (first in 0 until nFounders) for (second in 0 until nFounders) {
                val firstGametes = gametesByHand(founders[first])
                val secondGametes = gametesByHand(founders[second])
                val expected = when {
                    called.isEmpty() -> 0.0
                    firstGametes.isNotEmpty() && secondGametes.isNotEmpty() ->
                        ln(probCorrect * mendel(firstGametes, secondGametes) + (1.0 - probCorrect))
                    first == second -> ln(probCorrect * called.map { mendel(it, it) }.average() + (1.0 - probCorrect))
                    firstGametes.isEmpty() && secondGametes.isEmpty() ->
                        ln(probCorrect * called.flatMap { oneFounder ->
                            called.map { otherFounder -> mendel(oneFounder, otherFounder) }
                        }.average() + (1.0 - probCorrect))
                    firstGametes.isEmpty() -> ln(probCorrect * called.map { mendel(it, secondGametes) }.average() + (1.0 - probCorrect))
                    else -> ln(probCorrect * called.map { mendel(firstGametes, it) }.average() + (1.0 - probCorrect))
                }
                assertEquals(expected, actual.state(first, second, nFounders), 1e-12,
                    "founders=$founders sample=$sample state=($first,$second)")
            }
        }
    }

    /** Distinct gametes of a founder, written out longhand for the brute-force check. */
    private fun gametesByHand(founder: Pair<Int, Int>): List<Int> = when {
        founder.first == MISSING.toInt() -> emptyList()
        founder.second == MISSING.toInt() || founder.second == founder.first -> listOf(founder.first)
        else -> listOf(founder.first, founder.second)
    }

    // ---------------------------------------------------------------- deletions

    private val del = DELETED.toInt()

    @Test
    fun aDeletedHaplotypeIsReadAsAHemizygote() {
        // founder0 is deleted over the site, founder1 carries 0, founder2 carries 1. Called from reads, a
        // sample descending from (founder0, founder1) shows only founder1's allele: {0,0}.
        val p = oneSite(listOf(del to del, 0 to 0, 1 to 1), 0 to 0).getDiploidEmissionProbabilityArray(0)
        assertEquals(match, p.state(0, 1, 3), 1e-12, "(deleted, 0) is seen as 0/0")
        assertEquals(match, p.state(1, 0, 3), 1e-12)
        assertEquals(match, p.state(1, 1, 3), 1e-12, "(0, 0) still explains 0/0")
        assertEquals(mismatch, p.state(0, 2, 3), 1e-12, "(deleted, 1) is seen as 1/1")
        assertEquals(mismatch, p.state(0, 0, 3), 1e-12, "(deleted, deleted) gives no reads")
        assertEquals(mismatch, p.state(1, 2, 3), 1e-12)
    }

    @Test
    fun aCalledDeletionMatchesLiterally() {
        // Called against the same assemblies as the panel, the deletion is in the sample's genotype.
        val het = oneSite(listOf(del to del, 0 to 0, 1 to 1), del to 0).getDiploidEmissionProbabilityArray(0)
        assertEquals(match, het.state(0, 1, 3), 1e-12, "(deleted, 0) called as DEL/0")
        assertEquals(mismatch, het.state(1, 1, 3), 1e-12)
        assertEquals(mismatch, het.state(0, 2, 3), 1e-12)
        val hom = oneSite(listOf(del to del, 0 to 0), del to del).getDiploidEmissionProbabilityArray(0)
        assertEquals(match, hom.state(0, 0, 2), 1e-12, "(deleted, deleted) called as DEL/DEL")
        assertEquals(mismatch, hom.state(0, 1, 2), 1e-12, "a called DEL/DEL is not a hemizygote")
    }

    @Test
    fun aHeterozygousFounderWithADeletionGivesHalves() {
        // founder0 is {0, deleted}; founder1 carries 0. State (founder0, founder1) gives {0,0} from the
        // 0 gamete and a hemizygous {0,0} from the deleted one, so 0/0 is certain; 0/1 is impossible.
        val sure = oneSite(listOf(0 to del, 0 to 0), 0 to 0).getDiploidEmissionProbabilityArray(0)
        assertEquals(match, sure.state(0, 1, 2), 1e-12)
        // founder1 carries 1: the 0 gamete gives {0,1}, the deleted one {1,1}, half each.
        val p = oneSite(listOf(0 to del, 1 to 1), 1 to 1).getDiploidEmissionProbabilityArray(0)
        assertEquals(half, p.state(0, 1, 2), 1e-12)
    }

    @Test
    fun theDeletionAwareCountMatchesABruteForceEnumeration() {
        // As theMendelianCountMatchesABruteForceEnumeration, with deleted alleles among the founders and
        // the samples, and the hemizygous reading written out longhand.
        val random = Random(20261209)
        val nFounders = 4
        val alleles = listOf(0, 1, 2, del)
        repeat(500) {
            val founders = (0 until nFounders).map {
                if (random.nextInt(4) == 0) MISSING.toInt() to MISSING.toInt()
                else alleles.random(random) to alleles.random(random)
            }
            val sample = alleles.random(random) to alleles.random(random)
            val actual = oneSite(founders, sample).getDiploidEmissionProbabilityArray(0)

            fun seen(a: Int, b: Int): Boolean {
                val (o1, o2) = sample
                if ((a == o1 && b == o2) || (a == o2 && b == o1)) return true
                // one gamete deleted: the other is read twice
                if (o1 != o2 || o1 == del) return false
                return (a == del && b == o1) || (b == del && a == o1)
            }
            fun mendel(gi: List<Int>, gj: List<Int>): Double =
                gi.sumOf { a -> gj.count { b -> seen(a, b) } }.toDouble() / (gi.size * gj.size)

            val called = founders.map { gametesByHand(it) }.filter { it.isNotEmpty() }
            for (i in 0 until nFounders) for (j in 0 until nFounders) {
                val gi = gametesByHand(founders[i])
                val gj = gametesByHand(founders[j])
                val expected = when {
                    called.isEmpty() -> 0.0
                    gi.isNotEmpty() && gj.isNotEmpty() ->
                        ln(probCorrect * mendel(gi, gj) + (1.0 - probCorrect))
                    i == j -> ln(probCorrect * called.map { mendel(it, it) }.average() + (1.0 - probCorrect))
                    gi.isEmpty() && gj.isEmpty() ->
                        ln(probCorrect * called.flatMap { c -> called.map { d -> mendel(c, d) } }.average() +
                                (1.0 - probCorrect))
                    gi.isEmpty() -> ln(probCorrect * called.map { mendel(it, gj) }.average() + (1.0 - probCorrect))
                    else -> ln(probCorrect * called.map { mendel(gi, it) }.average() + (1.0 - probCorrect))
                }
                assertEquals(expected, actual.state(i, j, nFounders), 1e-12,
                    "founders=$founders sample=$sample state=($i,$j)")
            }
        }
    }

    // ---------------------------------------------------------------- absent data

    @Test
    fun aMissingSampleGenotypeLeavesEveryStateNeutral() {
        val emissions = oneSite(listOf(0 to 0, 1 to 1), MISSING.toInt() to MISSING.toInt())
            .getDiploidEmissionProbabilityArray(0)
        assertTrue(emissions.all { it == 0.0 }, "the site must carry no information: ${emissions.toList()}")
    }

    @Test
    fun aMissingFounderScoresAsTheAverageCalledFounder() {
        // founder1 has no call. The called founders carry 0 and 1 equally, so paired with founder0
        // (allele 0) it completes the sample's {0,1} half the time, and paired with itself it gives a
        // homozygote, which never matches. The pairs that do not involve it are scored normally, or a
        // single gap in the panel would wipe out the whole site.
        val emissions = oneSite(listOf(0 to 0, MISSING.toInt() to MISSING.toInt(), 1 to 1), 0 to 1)
            .getDiploidEmissionProbabilityArray(0)
        assertEquals(half, emissions.state(0, 1, 3), 1e-12, "missing with founder0 matches half the time")
        assertEquals(half, emissions.state(1, 0, 3), 1e-12)
        assertEquals(half, emissions.state(1, 2, 3), 1e-12, "and with founder2")
        assertEquals(mismatch, emissions.state(1, 1, 3), 1e-12, "a missing founder selfed is a homozygote")
        assertEquals(match, emissions.state(0, 2, 3), 1e-12, "founders 0 and 2 still explain {0,1}")
        assertEquals(mismatch, emissions.state(0, 0, 3), 1e-12, "and are still penalised where they do not")
    }

    @Test
    fun missingScoresBetweenAMatchAndAMismatch() {
        // A gap in the panel is evidence neither for nor against a founder. It must score below a
        // founder that is present and right -- or the path is drawn toward founders with missing
        // data -- and above one that is present and wrong, where the panel allows either.
        val emissions = oneSite(listOf(MISSING.toInt() to MISSING.toInt(), 0 to 0, 1 to 1), 1 to 1)
            .getDiploidEmissionProbabilityArray(0)
        val missing = emissions.state(0, 0, 3)
        assertEquals(half, missing, 1e-12, "half the called founders carry the sample's allele")
        assertTrue(missing < emissions.state(2, 2, 3), "missing ($missing) must lose to present-and-right")
        assertTrue(missing > emissions.state(1, 1, 3), "missing ($missing) must beat present-and-wrong")
    }

    @Test
    fun aMissingFounderEqualsAMatchOnlyWhereEveryCalledFounderAgrees() {
        // Every called founder carries 0, so any founder, called or not, explains {0,0}.
        val agree = oneSite(listOf(MISSING.toInt() to MISSING.toInt(), 0 to 0, 0 to 0), 0 to 0)
            .getDiploidEmissionProbabilityArray(0)
        assertTrue(agree.all { abs(it - match) < 1e-12 }, "every state matches: ${agree.toList()}")
    }

    @Test
    fun aSiteWithNoCalledFounderCarriesNoInformation() {
        val emissions = oneSite(listOf(MISSING.toInt() to MISSING.toInt(), MISSING.toInt() to MISSING.toInt()), 0 to 1)
            .getDiploidEmissionProbabilityArray(0)
        assertTrue(emissions.all { it == 0.0 }, "nothing to average: ${emissions.toList()}")
    }

    @Test
    fun anAlleleNoFounderCarriesDiscriminatesBetweenNothing() {
        // Sample carries allele 2, which no founder has. Every state mismatches, so the site is
        // uninformative rather than misleading -- no handling needed, but worth pinning.
        val emissions = oneSite(listOf(0 to 0, 1 to 1), 2 to 2).getDiploidEmissionProbabilityArray(0)
        assertTrue(emissions.all { it == mismatch }, "every state equally wrong: ${emissions.toList()}")
    }

    // ---------------------------------------------------------------- shape and multiple sites

    @Test
    fun theArrayIsIndexedByOrderedPairsAsTheViterbiExpects() {
        val emissions = oneSite(listOf(0 to 0, 1 to 1, 0 to 0), 0 to 1).getDiploidEmissionProbabilityArray(0)
        assertEquals(9, emissions.size, "nFounders squared")
        // founders 0 and 2 both carry allele 0, so (0,1) (1,0) (2,1) (1,2) all explain {0,1}
        assertEquals(match, emissions.state(2, 1, 3), 1e-12)
        assertEquals(match, emissions.state(1, 2, 3), 1e-12)
        assertEquals(mismatch, emissions.state(0, 2, 3), 1e-12, "two copies of allele 0 cannot give {0,1}")
    }

    @Test
    fun eachSiteIsScoredFromItsOwnGenotypes() {
        // Two sites where the answer flips, to catch an index applied to the wrong row.
        val sites = ContigSites(
            contig = "chr1",
            founderNames = listOf("f0", "f1"),
            sampleNames = listOf("s"),
            positions = intArrayOf(10, 20),
            // site 0: f0 = 0/0, f1 = 1/1    site 1: the founders swap, f0 = 1/1, f1 = 0/0
            founderAlleles = byteArrayOf(0, 0, 1, 1, 1, 1, 0, 0),
            // the sample is 0/0 at both sites, so only the founders move and the answer must flip
            sampleAlleles = byteArrayOf(0, 0, 0, 0)
        )
        val emission = VcfGenotypeEmissionProbability(sites, 0, probCorrect)
        val site0 = emission.getDiploidEmissionProbabilityArray(0)
        assertEquals(match, site0.state(0, 0, 2), 1e-12, "site 0: f0 carries the sample's allele")
        assertEquals(mismatch, site0.state(1, 1, 2), 1e-12, "site 0: f1 does not")
        val site1 = emission.getDiploidEmissionProbabilityArray(1)
        assertEquals(mismatch, site1.state(0, 0, 2), 1e-12, "site 1: f0 no longer carries it")
        assertEquals(match, site1.state(1, 1, 2), 1e-12, "site 1: f1 now does")
    }

    @Test
    fun eachSampleIsScoredFromItsOwnGenotypes() {
        val sites = ContigSites(
            contig = "chr1",
            founderNames = listOf("f0", "f1"),
            sampleNames = listOf("s0", "s1"),
            positions = intArrayOf(10),
            founderAlleles = byteArrayOf(0, 0, 1, 1),
            // s0 is 0/0, s1 is 1/1
            sampleAlleles = byteArrayOf(0, 0, 1, 1)
        )
        val first = VcfGenotypeEmissionProbability(sites, 0, probCorrect).getDiploidEmissionProbabilityArray(0)
        val second = VcfGenotypeEmissionProbability(sites, 1, probCorrect).getDiploidEmissionProbabilityArray(0)
        assertEquals(match, first.state(0, 0, 2), 1e-12)
        assertEquals(mismatch, first.state(1, 1, 2), 1e-12)
        assertEquals(mismatch, second.state(0, 0, 2), 1e-12)
        assertEquals(match, second.state(1, 1, 2), 1e-12)
    }

    @Test
    fun repeatedCallsForOnePositionAgree() {
        // The class reuses scratch arrays across calls, so a leak between calls would show here.
        val emission = oneSite(listOf(0 to 1, 1 to 1, MISSING.toInt() to MISSING.toInt()), 0 to 1)
        val first = emission.getDiploidEmissionProbabilityArray(0)
        val second = emission.getDiploidEmissionProbabilityArray(0)
        assertArrayEquals(first, second, 1e-12)
    }

    @Test
    fun probCorrectSetsTheMismatchPenaltyAndNothingElse() {
        for (pc in listOf(0.9, 0.98, 0.999)) {
            val sites = ContigSites("chr1", listOf("f0", "f1"), listOf("s"), intArrayOf(10),
                byteArrayOf(0, 0, 1, 1), byteArrayOf(0, 1))
            val emissions = VcfGenotypeEmissionProbability(sites, 0, pc).getDiploidEmissionProbabilityArray(0)
            assertEquals(0.0, emissions.state(0, 1, 2), 1e-12, "a match is ln(1) whatever pc is")
            assertEquals(ln(1.0 - pc), emissions.state(0, 0, 2), 1e-12, "a mismatch is ln(1 - pc)")
        }
    }

    // ---------------------------------------------------------------- the container's own checks

    @Test
    fun contigSitesRejectsArraysThatDoNotMatchItsDimensions() {
        val tooShort = assertThrows(IllegalArgumentException::class.java) {
            ContigSites("chr1", listOf("f0", "f1"), listOf("s"), intArrayOf(10, 20),
                byteArrayOf(0, 0, 1, 1), byteArrayOf(0, 0, 1, 1))
        }
        assertTrue(tooShort.message!!.contains("founderAlleles"), tooShort.message)

        val sampleTooShort = assertThrows(IllegalArgumentException::class.java) {
            ContigSites("chr1", listOf("f0"), listOf("s0", "s1"), intArrayOf(10),
                byteArrayOf(0, 0), byteArrayOf(0, 0))
        }
        assertTrue(sampleTooShort.message!!.contains("sampleAlleles"), sampleTooShort.message)
    }

    @Test
    fun contigSitesAccessorsReadTheRightCell() {
        val sites = ContigSites(
            contig = "chr1",
            founderNames = listOf("f0", "f1"),
            sampleNames = listOf("s0", "s1"),
            positions = intArrayOf(10, 20),
            // site 0: f0 = 1/2, f1 = 3/4 ; site 1: f0 = 5/6, f1 = 7/8
            founderAlleles = byteArrayOf(1, 2, 3, 4, 5, 6, 7, 8),
            // site 0: s0 = 9/10, s1 = 11/12 ; site 1: s0 = 13/14, s1 = 15/16
            sampleAlleles = byteArrayOf(9, 10, 11, 12, 13, 14, 15, 16)
        )
        assertEquals(1.toByte(), sites.founderAllele1(0, 0)); assertEquals(2.toByte(), sites.founderAllele2(0, 0))
        assertEquals(3.toByte(), sites.founderAllele1(0, 1)); assertEquals(4.toByte(), sites.founderAllele2(0, 1))
        assertEquals(5.toByte(), sites.founderAllele1(1, 0)); assertEquals(6.toByte(), sites.founderAllele2(1, 0))
        assertEquals(8.toByte(), sites.founderAllele2(1, 1))
        assertEquals(9.toByte(), sites.sampleAllele1(0, 0)); assertEquals(12.toByte(), sites.sampleAllele2(0, 1))
        assertEquals(13.toByte(), sites.sampleAllele1(1, 0)); assertEquals(16.toByte(), sites.sampleAllele2(1, 1))
    }
}
