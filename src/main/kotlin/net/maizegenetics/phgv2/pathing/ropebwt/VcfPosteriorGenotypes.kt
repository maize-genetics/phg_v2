package net.maizegenetics.phgv2.pathing.ropebwt

import htsjdk.variant.variantcontext.Allele
import htsjdk.variant.variantcontext.Genotype
import htsjdk.variant.variantcontext.GenotypeBuilder
import htsjdk.variant.variantcontext.VariantContextBuilder
import htsjdk.variant.variantcontext.writer.Options
import htsjdk.variant.variantcontext.writer.VariantContextWriterBuilder
import htsjdk.variant.vcf.VCFFileReader
import htsjdk.variant.vcf.VCFHeaderLine
import htsjdk.variant.vcf.VCFFormatHeaderLine
import htsjdk.variant.vcf.VCFHeaderLineCount
import htsjdk.variant.vcf.VCFHeaderLineType
import net.maizegenetics.phgv2.utils.createGenericHeader
import org.apache.logging.log4j.LogManager
import java.io.File
import java.util.Locale
import java.util.concurrent.Callable
import java.util.concurrent.ExecutionException
import java.util.concurrent.Executors

/**
 * PROTOTYPE: genotypes from the posterior over founder pairs, rather than from the single Viterbi path.
 *
 * At each marker site a forward-backward pass gives the posterior probability of every ordered founder
 * pair, under the same emission ([VcfGenotypeEmissionProbability]) and the same distance-scaled,
 * per-haplotype switch transition the diploid Viterbi uses. Only the pairs that together carry almost
 * all of the probability are kept. Between two markers each pair's probability is interpolated linearly
 * by distance. At a high-density site the pair probabilities are summed by the genotype each pair
 * carries there, and the most probable genotype is written, with its probability as `FORMAT/PP`.
 * The small probability on the pairs that were not kept is spread as the model's prior, two founders
 * drawn uniformly, so a flat posterior gives the panel's genotype frequencies rather than a confident call.
 *
 * A founder with no single allele at a site contributes nothing, so its probability goes to the
 * founders that are called instead of producing a half call.
 */

/** The posterior at a contig's marker sites for one sample, kept sparse: the states of marker i are
 * `states[offsets[i] until offsets[i + 1]]`, state = first * nFounders + second. [probs] are the states' posterior
 * probabilities as computed, not renormalized, so a marker's kept probabilities sum to 1 minus the mass of the
 * states that were dropped. */
class SparsePosterior(val positions: IntArray, val offsets: IntArray, val states: IntArray, val probs: FloatArray)

/** sample -> contig -> posterior */
typealias PosteriorsBySample = Map<String, Map<String, SparsePosterior>>

private const val KEEP_MASS = 0.9999
private const val MIN_STATE_PROB = 1e-5

fun imputeFounderPosteriors(
    toImputeVcf: File,
    panelVcf: File,
    parameters: VcfPathParameters,
    logger: org.apache.logging.log4j.Logger = LogManager.getLogger("ImputeFounderPosteriors")
): Pair<PosteriorsBySample, List<String>> {
    require(parameters.pathType == "diploid") { "the posterior prototype supports --path-type diploid only" }
    val result = mutableMapOf<String, MutableMap<String, SparsePosterior>>()
    var founderNames: List<String> = emptyList()
    val pool = Executors.newFixedThreadPool(parameters.threads)
    try {
        val counts = pairVcfSites(toImputeVcf, panelVcf, parameters.contigsToUse) { sites ->
            founderNames = sites.founderNames
            val distances = stepDistances(sites.positions)
            val (lnNoSwitch, lnSwitch) = transitionLogsByDistance(
                distances, parameters.probSwitch, parameters.probSwitchDistance, sites.nFounders)
            val futures = sites.sampleNames.indices.map { sampleIndex ->
                pool.submit(Callable {
                    val emission = VcfGenotypeEmissionProbability(sites, sampleIndex, parameters.probCorrect)
                    posteriorForSample(sites.nFounders, sites.positions, emission::getDiploidEmissionProbabilityArray,
                        lnNoSwitch, lnSwitch)
                })
            }
            futures.forEachIndexed { sampleIndex, future ->
                val posterior = try { future.get() } catch (failure: ExecutionException) { throw failure.cause ?: failure }
                result.getOrPut(sites.sampleNames[sampleIndex]) { mutableMapOf() }[sites.contig] = posterior
            }
            logger.info("${sites.contig}: posteriors for ${sites.nSamples} samples at ${sites.nSites} sites, " +
                    "${sites.nFounders} founders")
        }
        logPairingCounts(counts, logger)
    } finally {
        pool.shutdownNow()
    }
    return result to founderNames
}

/**
 * The posterior over ordered founder pairs at every marker of one contig for one sample, kept sparse.
 *
 * The forward-backward pass is [PositionalForwardBackward] with a diploid [SwitchTransitionStep] -- the same
 * per-haplotype switch the diploid Viterbi uses -- and uniform initial probabilities, as the Viterbi path has.
 * [PositionalForwardBackward.forEachPosterior] keeps only the forward table, and each posterior is reduced
 * to its few likely states as it arrives, so the full posterior table is never held.
 *
 * @param lnNoSwitch per-marker log probability that one haplotype stays on its founder, from
 *   [transitionLogsByDistance]
 * @param lnSwitch per-marker log probability that one haplotype switches to one particular other founder
 */
fun posteriorForSample(
    nFounders: Int,
    positions: IntArray,
    lnEmission: (Int) -> DoubleArray,
    lnNoSwitch: DoubleArray,
    lnSwitch: DoubleArray
): SparsePosterior {
    val nMarkers = positions.size
    val nStates = nFounders * nFounders
    val keptStates = arrayOfNulls<IntArray>(nMarkers)
    val keptProbs = arrayOfNulls<FloatArray>(nMarkers)
    // A SwitchTransitionStep holds a working buffer, so each sample gets its own.
    PositionalForwardBackward(nStates, nMarkers, DoubleArray(nStates) { 1.0 / nStates },
        SwitchTransitionStep(nFounders, true, lnNoSwitch, lnSwitch), lnEmission)
        .forEachPosterior { marker, posterior ->
            val (states, probs) = sparsify(posterior)
            keptStates[marker] = states
            keptProbs[marker] = probs
        }

    val offsets = IntArray(nMarkers + 1)
    for (marker in 0 until nMarkers) offsets[marker + 1] = offsets[marker] + keptStates[marker]!!.size
    val states = IntArray(offsets[nMarkers])
    val probs = FloatArray(offsets[nMarkers])
    for (marker in 0 until nMarkers) {
        keptStates[marker]!!.copyInto(states, offsets[marker])
        keptProbs[marker]!!.copyInto(probs, offsets[marker])
    }
    return SparsePosterior(positions.copyOf(), offsets, states, probs)
}

/**
 * The most probable states holding [KEEP_MASS] of the probability, each at least [MIN_STATE_PROB], with their
 * probabilities unchanged; the single most probable state when none reaches the floor. Not renormalized: in a large
 * model a flat posterior (an uninformative stretch, an all-missing sample) has every state below the floor, and
 * renormalizing the one state kept would make it certain.
 */
internal fun sparsify(posterior: DoubleArray): Pair<IntArray, FloatArray> {
    val candidates = posterior.indices.filter { posterior[it] >= MIN_STATE_PROB }.sortedByDescending { posterior[it] }
    val kept = ArrayList<Int>()
    var mass = 0.0
    for (state in candidates) {
        kept.add(state); mass += posterior[state]
        if (mass >= KEEP_MASS) break
    }
    if (kept.isEmpty()) kept.add(posterior.indices.maxBy { posterior[it] })
    return kept.toIntArray() to FloatArray(kept.size) { index -> posterior[kept[index]].toFloat() }
}

/**
 * Adds one sample's genotype probabilities at a site into [genotypeProb] (indexed `lowAllele * nAlleles + highAllele`)
 * and returns the called mass: the probability on founder pairs whose founders both have a single allele here, which
 * [genotypeProb] is later divided by. 0.0 means no kept pair is called, and the genotype is missing.
 *
 * The site takes the states of [leftMarker] and [rightMarker], weighted 1 - [rightWeight] and [rightWeight]. The mass a
 * marker dropped when it was made sparse (1 minus its kept probabilities) is given the model's prior, two founders
 * drawn uniformly: each ordered allele pair gets the product of the alleles' shares in [alleleShare].
 *
 * @param founderAllele each founder's single allele index at the site, or -1
 * @param alleleShare each allele's share of all founders at the site (uncalled founders count in the total)
 */
internal fun addGenotypeProbabilities(
    posterior: SparsePosterior,
    leftMarker: Int,
    rightMarker: Int,
    rightWeight: Double,
    founderAllele: IntArray,
    alleleShare: DoubleArray,
    genotypeProb: DoubleArray
): Double {
    val nFounders = founderAllele.size
    val nAlleles = alleleShare.size
    var calledMass = 0.0
    var droppedMass = 0.0
    fun addMarker(marker: Int, weight: Double) {
        if (weight == 0.0) return
        var keptMass = 0.0
        for (entry in posterior.offsets[marker] until posterior.offsets[marker + 1]) {
            keptMass += posterior.probs[entry]
            val state = posterior.states[entry]
            val firstAllele = founderAllele[state / nFounders]
            val secondAllele = founderAllele[state % nFounders]
            if (firstAllele < 0 || secondAllele < 0) continue
            val probability = weight * posterior.probs[entry]
            genotypeProb[minOf(firstAllele, secondAllele) * nAlleles + maxOf(firstAllele, secondAllele)] += probability
            calledMass += probability
        }
        droppedMass += weight * maxOf(0.0, 1.0 - keptMass)
    }
    addMarker(leftMarker, 1.0 - rightWeight)
    if (rightMarker != leftMarker) addMarker(rightMarker, rightWeight)
    // With no kept pair called the site stays missing, rather than a call made from the prior alone.
    if (calledMass == 0.0 || droppedMass == 0.0) return calledMass
    for (firstAllele in 0 until nAlleles) {
        for (secondAllele in 0 until nAlleles) {
            val probability = droppedMass * alleleShare[firstAllele] * alleleShare[secondAllele]
            genotypeProb[minOf(firstAllele, secondAllele) * nAlleles + maxOf(firstAllele, secondAllele)] += probability
            calledMass += probability
        }
    }
    return calledMass
}

/** Formats [value] with four decimals, independent of the default locale. */
private fun format4(value: Double) = String.format(Locale.ROOT, "%.4f", value)

/**
 * `FORMAT/GP` and `FORMAT/DS` for one sample at one site, from [genotypeProb] (indexed `lowAllele * nAlleles + highAllele`)
 * divided by [calledMass].
 *
 * GP lists every unordered genotype in VCF order -- genotype (j, k), j <= k, at index `k(k+1)/2 + j` -- as
 * probabilities between 0 and 1. DS is the expected count of each ALT allele (Number=A), so a biallelic site
 * gets the usual single dosage between 0 and 2.
 */
internal fun gpAndDs(genotypeProb: DoubleArray, nAlleles: Int, calledMass: Double): Pair<String, String> {
    val gp = DoubleArray(nAlleles * (nAlleles + 1) / 2)
    val dosage = DoubleArray(nAlleles)
    for (lowAllele in 0 until nAlleles) {
        for (highAllele in lowAllele until nAlleles) {
            val probability = genotypeProb[lowAllele * nAlleles + highAllele] / calledMass
            gp[highAllele * (highAllele + 1) / 2 + lowAllele] = probability
            dosage[lowAllele] += probability
            dosage[highAllele] += probability
        }
    }
    return gp.joinToString(",") { format4(it) } to
            (1 until nAlleles).joinToString(",") { altAllele -> format4(dosage[altAllele]) }
}

/**
 * Streams [panelVcf] and writes, for every sample, the most probable genotype under its interpolated
 * posterior, with `FORMAT/PP` the probability of that genotype among the called mass. With
 * [writeProbabilities], every called genotype also carries `FORMAT/GP` and `FORMAT/DS`; see [gpAndDs].
 *
 * [panelVcf] must be coordinate sorted within each contig; a site out of order fails.
 */
fun writePosteriorVcf(
    panelVcf: File,
    posteriors: PosteriorsBySample,
    founderNames: List<String>,
    outputFile: File,
    extendToContigEnds: Boolean,
    writeProbabilities: Boolean = false,
    logger: org.apache.logging.log4j.Logger = LogManager.getLogger("WritePosteriorVcf")
) {
    val samples = posteriors.keys.sorted()
    val nFounders = founderNames.size
    val outputType = if (outputFile.name.endsWith("gz")) VariantContextWriterBuilder.OutputType.BLOCK_COMPRESSED_VCF
                     else VariantContextWriterBuilder.OutputType.VCF
    val ppLine = VCFFormatHeaderLine("PP", 1, VCFHeaderLineType.Float,
        "Posterior probability of the called genotype, from the founder-pair posterior")
    var sites = 0L
    // per sample, the index of the first marker at or after the current site, reset per contig
    val cursor = IntArray(samples.size)
    var currentContig = ""
    var lastPosition = 0
    VariantContextWriterBuilder()
        .unsetOption(Options.INDEX_ON_THE_FLY)
        .setOutputFile(outputFile)
        .setOutputFileType(outputType)
        .setOption(Options.ALLOW_MISSING_FIELDS_IN_HEADER)
        .build().use { writer ->
            val formatLines = if (!writeProbabilities) setOf(ppLine) else setOf(ppLine,
                VCFFormatHeaderLine("GP", VCFHeaderLineCount.G, VCFHeaderLineType.Float,
                    "Genotype posterior probabilities in the range 0 to 1, in the VCF genotype order"),
                VCFFormatHeaderLine("DS", VCFHeaderLineCount.A, VCFHeaderLineType.Float,
                    "Expected count of each ALT allele (dosage), from the genotype posterior probabilities"))
            VCFFileReader(panelVcf, false).use { reader ->
                writer.writeHeader(createGenericHeader(samples,
                    outputContigLines(panelVcf, reader.fileHeader, logger).toSet<VCFHeaderLine>() + formatLines))
                val founderAllele = IntArray(nFounders)
                for (variant in reader) {
                    if (variant.contig != currentContig) { currentContig = variant.contig; cursor.fill(0); lastPosition = 0 }
                    // The cursors only move forward, so a site before the last one would be placed between
                    // the wrong markers, with a negative interpolation weight and a PP above 1.
                    require(variant.start >= lastPosition) {
                        "${panelVcf.name} is not coordinate sorted: ${variant.contig}:${variant.start} follows " +
                                "position $lastPosition, so its sites could not be placed between the path's markers."
                    }
                    lastPosition = variant.start
                    // each founder's single allele index at this site, or -1
                    val alleleIndexByFounder = HashMap<String, Int>(variant.nSamples * 2)
                    for (panelGenotype in variant.genotypes) {
                        val called = panelGenotype.alleles.filterNot { it.isNoCall }.distinct()
                        if (called.size == 1) {
                            alleleIndexByFounder[panelGenotype.sampleName] = variant.getAlleleIndex(called[0])
                        }
                    }
                    for (founder in 0 until nFounders) {
                        founderAllele[founder] = alleleIndexByFounder[founderNames[founder]] ?: -1
                    }
                    val nAlleles = variant.nAlleles
                    val alleleShare = DoubleArray(nAlleles)
                    for (allele in founderAllele) if (allele >= 0) alleleShare[allele] += 1.0 / nFounders
                    val genotypeProb = DoubleArray(nAlleles * nAlleles)
                    val genotypes = ArrayList<Genotype>(samples.size)
                    val position = variant.start
                    for ((sampleIndex, sample) in samples.withIndex()) {
                        val samplePosterior = posteriors[sample]?.get(variant.contig) ?: continue
                        val markerPositions = samplePosterior.positions
                        val nMarkers = markerPositions.size
                        var nextMarker = cursor[sampleIndex]
                        while (nextMarker < nMarkers && markerPositions[nextMarker] < position) nextMarker++
                        cursor[sampleIndex] = nextMarker
                        // the markers bracketing this site, and the right one's interpolation weight
                        val (leftMarker, rightMarker, rightWeight) = when {
                            nextMarker < nMarkers && markerPositions[nextMarker] == position ->
                                Triple(nextMarker, nextMarker, 0.0)
                            nextMarker == 0 -> if (extendToContigEnds) Triple(0, 0, 0.0) else null
                            nextMarker == nMarkers ->
                                if (extendToContigEnds) Triple(nMarkers - 1, nMarkers - 1, 0.0) else null
                            else -> {
                                val leftPosition = markerPositions[nextMarker - 1]
                                Triple(nextMarker - 1, nextMarker,
                                    (position - leftPosition).toDouble() / (markerPositions[nextMarker] - leftPosition))
                            }
                        } ?: continue
                        genotypeProb.fill(0.0)
                        val calledMass = addGenotypeProbabilities(samplePosterior, leftMarker, rightMarker,
                            rightWeight, founderAllele, alleleShare, genotypeProb)
                        if (calledMass <= 0.0) {
                            genotypes.add(GenotypeBuilder(sample).alleles(listOf(Allele.NO_CALL, Allele.NO_CALL)).make())
                            continue
                        }
                        var best = 0
                        for (genotypeIndex in genotypeProb.indices) {
                            if (genotypeProb[genotypeIndex] > genotypeProb[best]) best = genotypeIndex
                        }
                        val alleles = listOf(variant.getAlleles()[best / nAlleles], variant.getAlleles()[best % nAlleles])
                        val builder = GenotypeBuilder(sample).alleles(alleles)
                            .attribute("PP", format4(genotypeProb[best] / calledMass))
                        if (writeProbabilities) {
                            val (gp, ds) = gpAndDs(genotypeProb, nAlleles, calledMass)
                            builder.attribute("GP", gp)
                            // a site with no ALT allele has no dosage to report (DS is Number=A)
                            if (nAlleles > 1) builder.attribute("DS", ds)
                        }
                        genotypes.add(builder.make())
                    }
                    sites++
                    writer.add(VariantContextBuilder(variant).genotypes(genotypes).make())
                }
            }
        }
    logger.info("Wrote $outputFile: $sites sites, ${samples.size} samples (posterior genotypes)")
}
