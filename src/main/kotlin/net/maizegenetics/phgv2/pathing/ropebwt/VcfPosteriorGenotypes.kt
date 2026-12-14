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
 *
 * A founder with no single allele at a site contributes nothing, so its probability goes to the
 * founders that are called instead of producing a half call.
 */

/** The posterior at a contig's marker sites for one sample, kept sparse: the states of marker i are
 * `states[offsets[i] until offsets[i + 1]]`, state = first * nFounders + second. */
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
                val posterior = try { future.get() } catch (e: ExecutionException) { throw e.cause ?: e }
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
    k: Int,
    positions: IntArray,
    lnEmission: (Int) -> DoubleArray,
    lnNoSwitch: DoubleArray,
    lnSwitch: DoubleArray
): SparsePosterior {
    val n = positions.size
    val nStates = k * k
    val keptStates = arrayOfNulls<IntArray>(n)
    val keptProbs = arrayOfNulls<FloatArray>(n)
    // A SwitchTransitionStep holds a working buffer, so each sample gets its own.
    PositionalForwardBackward(nStates, n, DoubleArray(nStates) { 1.0 / nStates },
        SwitchTransitionStep(k, true, lnNoSwitch, lnSwitch), lnEmission)
        .forEachPosterior { marker, posterior ->
            val (states, probs) = sparsify(posterior)
            keptStates[marker] = states
            keptProbs[marker] = probs
        }

    val offsets = IntArray(n + 1)
    for (i in 0 until n) offsets[i + 1] = offsets[i] + keptStates[i]!!.size
    val states = IntArray(offsets[n])
    val probs = FloatArray(offsets[n])
    for (i in 0 until n) {
        keptStates[i]!!.copyInto(states, offsets[i])
        keptProbs[i]!!.copyInto(probs, offsets[i])
    }
    return SparsePosterior(positions.copyOf(), offsets, states, probs)
}

/** The most probable states holding [KEEP_MASS] of the probability (each at least [MIN_STATE_PROB]), renormalized. */
private fun sparsify(posterior: DoubleArray): Pair<IntArray, FloatArray> {
    val candidates = posterior.indices.filter { posterior[it] >= MIN_STATE_PROB }.sortedByDescending { posterior[it] }
    val kept = ArrayList<Int>()
    var mass = 0.0
    for (s in candidates) {
        kept.add(s); mass += posterior[s]
        if (mass >= KEEP_MASS) break
    }
    if (kept.isEmpty()) { kept.add(posterior.indices.maxBy { posterior[it] }); mass = posterior[kept[0]] }
    return kept.toIntArray() to FloatArray(kept.size) { (posterior[kept[it]] / mass).toFloat() }
}

/** Formats [value] with four decimals, independent of the default locale. */
private fun format4(value: Double) = String.format(Locale.ROOT, "%.4f", value)

/**
 * `FORMAT/GP` and `FORMAT/DS` for one sample at one site, from [genotypeProb] (indexed `lo * nAlleles + hi`)
 * divided by [calledMass].
 *
 * GP lists every unordered genotype in VCF order -- genotype (j, k), j <= k, at index `k(k+1)/2 + j` -- as
 * probabilities between 0 and 1. DS is the expected count of each ALT allele (Number=A), so a biallelic site
 * gets the usual single dosage between 0 and 2.
 */
internal fun gpAndDs(genotypeProb: DoubleArray, nAlleles: Int, calledMass: Double): Pair<String, String> {
    val gp = DoubleArray(nAlleles * (nAlleles + 1) / 2)
    val dosage = DoubleArray(nAlleles)
    for (lo in 0 until nAlleles) {
        for (hi in lo until nAlleles) {
            val p = genotypeProb[lo * nAlleles + hi] / calledMass
            gp[hi * (hi + 1) / 2 + lo] = p
            dosage[lo] += p
            dosage[hi] += p
        }
    }
    return gp.joinToString(",") { format4(it) } to (1 until nAlleles).joinToString(",") { format4(dosage[it]) }
}

/**
 * Streams [panelVcf] and writes, for every sample, the most probable genotype under its interpolated
 * posterior, with `FORMAT/PP` the probability of that genotype among the called mass. With
 * [writeProbabilities], every called genotype also carries `FORMAT/GP` and `FORMAT/DS`; see [gpAndDs].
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
    val k = founderNames.size
    val outputType = if (outputFile.name.endsWith("gz")) VariantContextWriterBuilder.OutputType.BLOCK_COMPRESSED_VCF
                     else VariantContextWriterBuilder.OutputType.VCF
    val ppLine = VCFFormatHeaderLine("PP", 1, VCFHeaderLineType.Float,
        "Posterior probability of the called genotype, from the founder-pair posterior")
    var sites = 0L
    // per sample, the index of the first marker at or after the current site, reset per contig
    val cursor = IntArray(samples.size)
    var currentContig = ""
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
                val alleleOf = IntArray(k)
                for (variant in reader) {
                    if (variant.contig != currentContig) { currentContig = variant.contig; cursor.fill(0) }
                    // each founder's single allele index at this site, or -1
                    val byName = HashMap<String, Int>(variant.nSamples * 2)
                    for (g in variant.genotypes) {
                        val called = g.alleles.filterNot { it.isNoCall }.distinct()
                        if (called.size == 1) byName[g.sampleName] = variant.getAlleleIndex(called[0])
                    }
                    for (f in 0 until k) alleleOf[f] = byName[founderNames[f]] ?: -1
                    val nAlleles = variant.nAlleles
                    val genotypeProb = DoubleArray(nAlleles * nAlleles)
                    val genotypes = ArrayList<Genotype>(samples.size)
                    val position = variant.start
                    for ((si, sample) in samples.withIndex()) {
                        val post = posteriors[sample]?.get(variant.contig) ?: continue
                        val pos = post.positions
                        var c = cursor[si]
                        while (c < pos.size && pos[c] < position) c++
                        cursor[si] = c
                        // bracketing markers and weights
                        val (left, right, wRight) = when {
                            c < pos.size && pos[c] == position -> Triple(c, c, 0.0)
                            c == 0 -> if (extendToContigEnds) Triple(0, 0, 0.0) else null
                            c == pos.size -> if (extendToContigEnds) Triple(pos.size - 1, pos.size - 1, 0.0) else null
                            else -> Triple(c - 1, c, (position - pos[c - 1]).toDouble() / (pos[c] - pos[c - 1]))
                        } ?: continue
                        genotypeProb.fill(0.0)
                        var calledMass = 0.0
                        fun add(marker: Int, weight: Double) {
                            if (weight == 0.0) return
                            for (j in post.offsets[marker] until post.offsets[marker + 1]) {
                                val s = post.states[j]
                                val a = alleleOf[s / k]
                                val b = alleleOf[s % k]
                                if (a < 0 || b < 0) continue
                                val p = weight * post.probs[j]
                                val lo = minOf(a, b); val hi = maxOf(a, b)
                                genotypeProb[lo * nAlleles + hi] += p
                                calledMass += p
                            }
                        }
                        add(left, 1.0 - wRight)
                        if (right != left) add(right, wRight)
                        if (calledMass <= 0.0) {
                            genotypes.add(GenotypeBuilder(sample).alleles(listOf(Allele.NO_CALL, Allele.NO_CALL)).make())
                            continue
                        }
                        var best = 0
                        for (g in genotypeProb.indices) if (genotypeProb[g] > genotypeProb[best]) best = g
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
