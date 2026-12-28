package net.maizegenetics.phgv2.pathing.ropebwt

import com.github.ajalt.clikt.core.UsageError
import htsjdk.variant.vcf.VCFFileReader
import net.maizegenetics.phgv2.pathing.ropebwt.ContigSites.Companion.MISSING
import net.maizegenetics.phgv2.utils.Position
import org.apache.logging.log4j.LogManager
import org.apache.logging.log4j.Logger
import java.io.File
import java.util.concurrent.Callable
import java.util.concurrent.ExecutionException
import java.util.concurrent.Executors

/**
 * The pedigrees `--cross-type` names, and how many founder haplotypes each draws on:
 *  - `inbred`: an F1 of two inbred lines, selfed `--selfing-generations` (at least 1) times; 2 founders,
 *    with the transitions of [SelfingTransitions].
 *  - `heterozygous`: an F1 of two heterozygous diploids, selfed `--selfing-generations` (at least 0)
 *    times; 4 founder haplotypes in two pairs, with the transitions of [HeterozygousCrossTransitions].
 */
object CrossType {
    const val INBRED = "inbred"
    const val HETEROZYGOUS = "heterozygous"
    val NAMES = listOf(INBRED, HETEROZYGOUS)

    fun founderCount(crossType: String) = when (crossType) {
        INBRED -> 2
        HETEROZYGOUS -> 4
        else -> throw IllegalArgumentException("unknown cross type $crossType")
    }

    fun minimumGenerations(crossType: String) = if (crossType == INBRED) 1 else 0

    /**
     * Checks `--cross-type` and `--selfing-generations` together, as every command that takes them does:
     * each needs the other, they apply to diploid paths only, and the generations must be in range.
     */
    fun validate(pathType: String, crossType: String?, selfingGenerations: Int?) {
        if (crossType == null && selfingGenerations == null) return
        if (selfingGenerations == null) throw UsageError("--cross-type needs --selfing-generations " +
                "(0 for the F1 of a heterozygous cross).")
        if (crossType == null) throw UsageError("--selfing-generations needs --cross-type " +
                "(${NAMES.joinToString(" or ")}).")
        if (pathType != "diploid") throw UsageError("--cross-type and --selfing-generations apply to " +
                "diploid paths only.")
        val minimum = minimumGenerations(crossType)
        if (selfingGenerations < minimum) throw UsageError("--selfing-generations must be at least $minimum " +
                "with --cross-type $crossType, not $selfingGenerations.")
    }

    /**
     * [validate], plus the ps4g commands' `--n-parents`, which with a cross type must be left out (0) or
     * equal the cross type's founder count.
     */
    fun validate(pathType: String, crossType: String?, selfingGenerations: Int?, nParents: Int) {
        validate(pathType, crossType, selfingGenerations)
        if (crossType == null) return
        val count = founderCount(crossType)
        if (nParents != 0 && nParents != count) throw UsageError("--cross-type $crossType uses $count parents; " +
                "leave out --n-parents or set it to $count, not $nParents.")
    }
}

/** Help text for the ps4g commands' `--cross-type`. */
const val PS4G_CROSS_TYPE_HELP = "The pedigree of the sample, for a diploid path, with --selfing-generations. " +
        "'inbred': progeny of a cross of two inbred lines; the 2 most likely parents are chosen and the path " +
        "uses the exact transitions of a selfed line. 'heterozygous': progeny of a cross of two heterozygous " +
        "diploids; the 4 most likely parent gametes are chosen, and the path uses the exact transitions of " +
        "that cross followed by selfing, with the reads deciding which two gametes came from each parent. " +
        "--n-parents may be left out, or must equal 2 or 4 respectively. Default: not set, the " +
        "independent-haplotype model."

/** Help text for `--cross-type`, shared by the commands that take it. */
const val CROSS_TYPE_HELP = "The pedigree of the samples, for a diploid path, with --selfing-generations. " +
        "'inbred': progeny of a cross of two inbred lines; each sample's 2 most likely founders are chosen " +
        "and the path uses the exact transitions of a selfed line. 'heterozygous': progeny of a cross of " +
        "two heterozygous diploids; each sample's 4 most likely founder haplotypes are chosen, and the path " +
        "uses the exact transitions of that cross followed by selfing, with the data deciding which two " +
        "founders came from each parent. Default: not set, the independent-haplotype model over all founders."

/** Help text for `--selfing-generations`, shared by the commands that take it. */
const val SELFING_GENERATIONS_HELP = "Generations of selfing after the F1, with --cross-type: 0 is the F1 " +
        "itself (heterozygous only), 1 the S1 (= F2), 5 an S5 (= F6). Required with --cross-type."

/** The three ways four founders split into two parents, as label orders 1a, 1b, 2a, 2b. */
internal val PAIRINGS = listOf(intArrayOf(0, 1, 2, 3), intArrayOf(0, 2, 1, 3), intArrayOf(0, 3, 1, 2))

/** Upper bound on the sites [selectVcfParents] keeps; the kept sites are thinned evenly to stay below it. */
private const val SELECTION_SITE_LIMIT = 100_000

/**
 * The [count] most likely founders of each sample, by panel founder index, chosen stepwise from the
 * sample's genotypes, as [net.maizegenetics.phgv2.pathing.MostLikelyPs4gParents] chooses from reads.
 *
 * Each distinct called allele of a sample genotype is an observation that hits the founders carrying it;
 * an observation every founder carries is dropped, since it tells them apart not at all. The first
 * founder is the one hit most. Each later founder is the one hit most among the observations no founder
 * chosen so far carries, so it complements those already chosen rather than duplicating them.
 *
 * Selection is genome-wide. It reads the paired sites once and keeps at most about
 * [SELECTION_SITE_LIMIT] of them, evenly thinned, so its memory stays bounded for dense sample VCFs.
 *
 * @return sample name -> founder indices in the order chosen, and the panel's founder names
 */
fun selectVcfParents(
    toImputeVcf: File,
    panelVcf: File,
    contigsToUse: Set<String>,
    count: Int
): Pair<Map<String, IntArray>, List<String>> {
    var founderNames: List<String> = emptyList()
    var sampleNames: List<String> = emptyList()
    // Kept sites: each founder's two allele halves, and each sample's.
    var keptFounders = ArrayList<ByteArray>()
    var keptSamples = ArrayList<ByteArray>()
    var stride = 1
    var seen = 0L
    pairVcfSites(toImputeVcf, panelVcf, contigsToUse) { sites ->
        founderNames = sites.founderNames
        sampleNames = sites.sampleNames
        for (site in 0 until sites.nSites) {
            if (seen++ % stride != 0L) continue
            keptFounders.add(ByteArray(sites.nFounders * 2) {
                if (it % 2 == 0) sites.founderAllele1(site, it / 2) else sites.founderAllele2(site, it / 2)
            })
            keptSamples.add(ByteArray(sites.nSamples * 2) {
                if (it % 2 == 0) sites.sampleAllele1(site, it / 2) else sites.sampleAllele2(site, it / 2)
            })
            if (keptFounders.size >= SELECTION_SITE_LIMIT) {
                keptFounders = ArrayList(keptFounders.filterIndexed { index, _ -> index % 2 == 0 })
                keptSamples = ArrayList(keptSamples.filterIndexed { index, _ -> index % 2 == 0 })
                stride *= 2
            }
        }
    }
    val nFounders = founderNames.size
    require(nFounders >= count) { "--cross-type needs $count founders, but the panel has $nFounders" }

    val chosen = sampleNames.indices.associate { sample ->
        // Observations: the founders each distinct called allele hits.
        val observations = ArrayList<BooleanArray>()
        for (site in keptFounders.indices) {
            val a1 = keptSamples[site][sample * 2]
            val a2 = keptSamples[site][sample * 2 + 1]
            for (allele in if (a1 == a2) listOf(a1) else listOf(a1, a2)) {
                if (allele == MISSING) continue
                val founders = keptFounders[site]
                val hits = BooleanArray(nFounders) { founders[it * 2] == allele || founders[it * 2 + 1] == allele }
                if (hits.all { it }) continue
                observations.add(hits)
            }
        }
        val explained = BooleanArray(observations.size)
        val picked = IntArray(count)
        val isPicked = BooleanArray(nFounders)
        for (step in 0 until count) {
            val tally = IntArray(nFounders)
            for ((index, hits) in observations.withIndex()) {
                if (explained[index]) continue
                for (founder in 0 until nFounders) if (hits[founder]) tally[founder]++
            }
            // Ties, and a step with nothing left unexplained, go to the lowest index not yet chosen.
            var best = -1
            for (founder in 0 until nFounders) {
                if (isPicked[founder]) continue
                if (best < 0 || tally[founder] > tally[best]) best = founder
            }
            picked[step] = best
            isPicked[best] = true
            for ((index, hits) in observations.withIndex()) if (hits[best]) explained[index] = true
        }
        sampleNames[sample] to picked
    }
    return chosen to founderNames
}

/**
 * One sample's paths under each pairing of its founders (one pairing for an inbred cross), accumulated over the
 * contigs: the path's intervals and its total log probability, indexed by pairing.
 */
private class PairingPaths(pairingCount: Int) {
    val lnProbability = DoubleArray(pairingCount)
    val intervals = List(pairingCount) { mutableListOf<DiploidPathInterval>() }
}

/**
 * The founder path of every sample in [toImputeVcf] under [VcfPathParameters.crossType]: each sample's
 * founders are chosen by [selectVcfParents], and the path runs over their ordered pairs with the cross
 * type's transitions and initial distribution.
 *
 * For a heterozygous cross the data must also say which two of the four founders came from the same
 * parent. Each sample's path is found under all three pairings, over every contig, and the pairing with
 * the highest total path log-probability is kept.
 */
fun imputeCrossPaths(
    toImputeVcf: File,
    panelVcf: File,
    parameters: VcfPathParameters,
    logger: Logger = LogManager.getLogger("ImputeCrossPaths")
): VcfPathResult {
    val crossType = requireNotNull(parameters.crossType)
    val generations = requireNotNull(parameters.selfingGenerations)
    val nParents = CrossType.founderCount(crossType)
    val pairings = if (crossType == CrossType.HETEROZYGOUS) PAIRINGS else listOf(intArrayOf(0, 1))
    val heterozygous = if (crossType == CrossType.HETEROZYGOUS) HeterozygousCrossTransitions(generations) else null
    val inbred = if (crossType == CrossType.INBRED) SelfingTransitions(generations, 2) else null
    val initial = heterozygous?.initialLogProbabilities() ?: inbred!!.initialLogProbabilities()

    val (chosen, panelFounders) = selectVcfParents(toImputeVcf, panelVcf, parameters.contigsToUse, nParents)
    for ((sample, founders) in chosen) {
        logger.info("$sample: founders ${founders.joinToString(", ") { panelFounders[it] }}")
    }

    val nSamples = chosen.size
    val concurrentPaths = minOf(parameters.threads, nSamples).coerceAtLeast(1)
    val hmm = ViterbiHMM(0.0, 1.0 - parameters.probSwitch, parameters.probCorrect,
        maxStoredBackPointers = defaultBackPointerBudget(concurrentPaths))
    val contigLengths: Map<String, Int> = VCFFileReader(panelVcf, false).use { reader ->
        reader.fileHeader.contigLines
            .filter { it.genericFields["ID"] != null && it.genericFields["length"] != null }
            .associate { it.genericFields["ID"]!! to it.genericFields["length"]!!.toInt() }
    }

    val bySample = mutableMapOf<String, PairingPaths>()

    val pool = Executors.newFixedThreadPool(concurrentPaths)
    val counts = try {
        pairVcfSites(toImputeVcf, panelVcf, parameters.contigsToUse) { sites ->
            val distances = stepDistances(sites.positions)
            val sharedTransitions = heterozygous?.logMatricesByDistance(
                distances, parameters.probSwitch, parameters.probSwitchDistance)
            val futures = sites.sampleNames.indices.map { sampleIndex ->
                pool.submit(Callable {
                    val founders = chosen.getValue(sites.sampleNames[sampleIndex])
                    // The selection indexed the panel's founders; every contig lists them in the same order.
                    val local = IntArray(nParents) { sites.founderNames.indexOf(panelFounders[founders[it]]) }
                    val emission = VcfGenotypeEmissionProbability(sites, sampleIndex, parameters.probCorrect)
                    val canonical = Array(sites.nSites) { emission.getEmissionProbabilityArrayFor(it, local) }
                    // SelfingTransitions refills one buffer per call, so each task needs its own.
                    val transitions = sharedTransitions ?: inbred!!.logMatricesByDistance(
                        distances, parameters.probSwitch, parameters.probSwitchDistance)
                    pairings.map { order ->
                        val (states, lnProbability) = hmm.findDiploidStatePath(
                            nParents, sites.nSites,
                            { position ->
                                val values = canonical[position]
                                DoubleArray(nParents * nParents) { state ->
                                    values[order[state / nParents] * nParents + order[state % nParents]]
                                }
                            },
                            transitionLogsByPosition = transitions,
                            initialLogProbabilities = initial)
                        val calls = states.mapIndexed { index, state ->
                            Pair(Position(sites.contig, sites.positions[index]),
                                Pair(sites.founderNames[local[order[state / nParents]]],
                                    sites.founderNames[local[order[state % nParents]]]))
                        }
                        lnProbability to applyContigBounds(pathToIntervals(calls, 1), sites.positions.first(),
                            contigLengths[sites.contig], parameters.extendToContigEnds)
                    }
                })
            }
            futures.forEachIndexed { sampleIndex, future ->
                val results = try { future.get() } catch (e: ExecutionException) { throw e.cause ?: e }
                val sample = sites.sampleNames[sampleIndex]
                val sampleResults = bySample.getOrPut(sample) { PairingPaths(pairings.size) }
                results.forEachIndexed { pairing, (lnProbability, intervals) ->
                    sampleResults.lnProbability[pairing] += lnProbability
                    sampleResults.intervals[pairing].addAll(intervals)
                }
            }
            logger.info("${sites.contig}: ${sites.nSites} sites, ${sites.nSamples} samples, " +
                    "$crossType cross, $generations selfing generations")
        }
    } finally {
        pool.shutdownNow()
    }

    val paths = mutableMapOf<String, DiploidPath>()
    for ((sample, sampleResults) in bySample) {
        val total = sampleResults.lnProbability
        val best = total.indices.maxBy { total[it] }
        if (pairings.size > 1) {
            val founders = chosen.getValue(sample).map { panelFounders[it] }
            val order = pairings[best]
            logger.info("$sample: parents (${founders[order[0]]}, ${founders[order[1]]}) x " +
                    "(${founders[order[2]]}, ${founders[order[3]]}); path ln probability by pairing " +
                    total.joinToString(", ") { "%.2f".format(it) })
        }
        paths[sample] = sampleResults.intervals[best]
    }
    return VcfPathResult(paths, counts)
}
