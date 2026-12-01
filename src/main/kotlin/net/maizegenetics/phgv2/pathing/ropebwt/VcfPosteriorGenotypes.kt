package net.maizegenetics.phgv2.pathing.ropebwt

import htsjdk.variant.variantcontext.Allele
import htsjdk.variant.variantcontext.Genotype
import htsjdk.variant.variantcontext.GenotypeBuilder
import htsjdk.variant.variantcontext.VariantContextBuilder
import htsjdk.variant.variantcontext.writer.Options
import htsjdk.variant.variantcontext.writer.VariantContextWriterBuilder
import htsjdk.variant.vcf.VCFFileReader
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
import kotlin.math.exp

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
            val stay = DoubleArray(sites.nSites) { exp(lnNoSwitch[it]) }
            val switch = DoubleArray(sites.nSites) { exp(lnSwitch[it]) }
            val futures = sites.sampleNames.indices.map { sampleIndex ->
                pool.submit(Callable {
                    val emission = VcfGenotypeEmissionProbability(sites, sampleIndex, parameters.probCorrect)
                    posteriorForSample(sites.nFounders, sites.positions, emission::getDiploidEmissionProbabilityArray,
                        stay, switch)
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
 * One haploid switch step applied along both haplotypes of a K x K vector, in place through [scratch]:
 * h(a -> c) is [stay] for c == a and [switch] otherwise, so for each row the step is
 * `stay * v + switch * (rowSum - v)`. The diploid transition at F = 0 is the Kronecker product of two such
 * steps, and it is symmetric, so the same function serves the forward and the backward pass.
 */
private fun switchStep(k: Int, vector: DoubleArray, out: DoubleArray, scratch: DoubleArray, stay: Double, switch: Double) {
    for (a in 0 until k) {
        var sum = 0.0
        val base = a * k
        for (b in 0 until k) sum += vector[base + b]
        for (d in 0 until k) scratch[base + d] = stay * vector[base + d] + switch * (sum - vector[base + d])
    }
    val columnSums = DoubleArray(k)
    for (a in 0 until k) {
        val base = a * k
        for (d in 0 until k) columnSums[d] += scratch[base + d]
    }
    for (c in 0 until k) {
        val base = c * k
        for (d in 0 until k) out[base + d] = stay * scratch[base + d] + switch * (columnSums[d] - scratch[base + d])
    }
}

private fun scaledEmission(lnEmission: DoubleArray, out: DoubleArray) {
    val max = lnEmission.max()
    for (i in out.indices) out[i] = exp(lnEmission[i] - max)
}

fun posteriorForSample(
    k: Int,
    positions: IntArray,
    lnEmission: (Int) -> DoubleArray,
    stay: DoubleArray,
    switch: DoubleArray
): SparsePosterior {
    val n = positions.size
    val nStates = k * k
    val forward = Array(n) { DoubleArray(nStates) }
    val emission = DoubleArray(nStates)
    val scratch = DoubleArray(nStates)

    scaledEmission(lnEmission(0), emission)
    var total = 0.0
    for (s in 0 until nStates) { forward[0][s] = emission[s] / nStates; total += forward[0][s] }
    for (s in 0 until nStates) forward[0][s] /= total
    for (i in 1 until n) {
        switchStep(k, forward[i - 1], forward[i], scratch, stay[i], switch[i])
        scaledEmission(lnEmission(i), emission)
        total = 0.0
        for (s in 0 until nStates) { forward[i][s] *= emission[s]; total += forward[i][s] }
        for (s in 0 until nStates) forward[i][s] /= total
    }

    // Backward, turning each forward row into the posterior as it goes and sparsifying it.
    val keptStates = arrayOfNulls<IntArray>(n)
    val keptProbs = arrayOfNulls<FloatArray>(n)
    var backward = DoubleArray(nStates) { 1.0 }
    val weighted = DoubleArray(nStates)
    val next = DoubleArray(nStates)
    for (i in n - 1 downTo 0) {
        if (i < n - 1) {
            scaledEmission(lnEmission(i + 1), emission)
            for (s in 0 until nStates) weighted[s] = emission[s] * backward[s]
            switchStep(k, weighted, next, scratch, stay[i + 1], switch[i + 1])
            var sum = 0.0
            for (s in 0 until nStates) sum += next[s]
            for (s in 0 until nStates) next[s] /= sum
            backward = next.copyOf()
        }
        val posterior = forward[i]
        var sum = 0.0
        for (s in 0 until nStates) { posterior[s] *= backward[s]; sum += posterior[s] }
        for (s in 0 until nStates) posterior[s] /= sum
        val (states, probs) = sparsify(posterior)
        keptStates[i] = states
        keptProbs[i] = probs
        forward[i] = DoubleArray(0) // free the row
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
            val extraLines = if (!writeProbabilities) setOf(ppLine) else setOf(ppLine,
                VCFFormatHeaderLine("GP", VCFHeaderLineCount.G, VCFHeaderLineType.Float,
                    "Genotype posterior probabilities in the range 0 to 1, in the VCF genotype order"),
                VCFFormatHeaderLine("DS", VCFHeaderLineCount.A, VCFHeaderLineType.Float,
                    "Expected count of each ALT allele (dosage), from the genotype posterior probabilities"))
            writer.writeHeader(createGenericHeader(samples, extraLines))
            VCFFileReader(panelVcf, false).use { reader ->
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
