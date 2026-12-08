package net.maizegenetics.phgv2.pathing.ropebwt

import com.github.ajalt.clikt.core.CliktCommand
import com.github.ajalt.clikt.core.UsageError
import com.github.ajalt.clikt.parameters.groups.mutuallyExclusiveOptions
import com.github.ajalt.clikt.parameters.groups.required
import com.github.ajalt.clikt.parameters.groups.single
import com.github.ajalt.clikt.parameters.options.check
import com.github.ajalt.clikt.parameters.options.convert
import com.github.ajalt.clikt.parameters.options.default
import com.github.ajalt.clikt.parameters.options.option
import com.github.ajalt.clikt.parameters.options.required
import com.github.ajalt.clikt.parameters.options.validate
import com.github.ajalt.clikt.parameters.types.choice
import com.github.ajalt.clikt.parameters.types.double
import com.github.ajalt.clikt.parameters.types.int
import net.maizegenetics.phgv2.cli.logCommand
import net.maizegenetics.phgv2.pathing.MostLikelyPs4gParents
import net.maizegenetics.phgv2.pathing.PathInputFile
import net.maizegenetics.phgv2.utils.getBufferedWriter
import org.apache.logging.log4j.LogManager
import java.io.File
import java.nio.file.Paths
import kotlin.io.path.createDirectories

/**
 * CLI command that computes posterior haplotype (bin) probabilities from PS4G read-mapping data
 * using the forward-backward algorithm.
 *
 * Unlike [ImputePathFromPs4g], which uses Viterbi to infer a single most-likely path, this command
 * runs a positional forward-backward HMM to produce per-position posterior probabilities over the
 * candidate haplotype states. It supports both `haploid` imputation (states are individual parents)
 * and `diploid` imputation (states are ordered parent pairs).
 *
 * Input is one or more PS4G files produced by `align-reads`, supplied either through a tab-delimited
 * key file (`--path-keyfile`) or directly (`--read-file`). For each sample, a per-contig HMM is
 * built from the same model as [ImputePathFromPs4g], so the posteriors describe the model whose
 * most likely path that command reports:
 *  - a uniform initial state distribution,
 *  - transitions from [SwitchTransitionStep], charged for the base pairs between consecutive bins
 *    with reads at [probSwitch] per [probSwitchDistance]; a diploid path's two haplotypes switch
 *    independently,
 *  - or, for a diploid path with [crossType] and [selfingGenerations], the transitions and initial
 *    distribution of that cross followed by selfing ([Ps4gCrossModel]), at the same distance-scaled
 *    rate; for a heterozygous cross, under the pairing of the four parents with the highest likelihood,
 *  - emission probabilities from [GameteSetEmissionProbability] driven by [probCorrect], with the
 *    presence/absence correction when [presenceFile] is supplied (diploid only).
 *
 * Results are written per sample to `<outputDir>/<sampleName>_imputed_probabilities.txt`.
 */
class ImputeBinProbabilities: CliktCommand(help = "Calculate posterior haplotype probabilities from a Ps4g file using an HMM.")  {

    val readInputFiles: PathInputFile by mutuallyExclusiveOptions<PathInputFile>(
        option(
            "--path-keyfile", help = "Name of tab-delimited key file.  Columns for samplename and filename" +
                    " are required. Files must be ps4g files created by align-reads. A value must be entered for " +
                    "either --path-keyfile or --read-files."
        )
            .convert { PathInputFile.KeyFile(it) },
        option("--read-file", help = "The name of a ps4g file created by align-reads.")
            .convert { PathInputFile.ReadFiles(it) }
    ).single().required()

    val outputDir by option(
        help = "The directory where the haplotype probabilities will be written for each sample. " +
                "File names will be <sampleName>_imputed_probabilities.txt."
    )
        .required()

    val imputeType by option(
        help = "The type of genotype probabilities to calculate. Must be lower case 'haploid' or 'diploid' (without quotes)."
    )
        .choice("haploid", "diploid")
        .default("haploid")

    val probCorrect by option(help = "The probability that a read maps to correct haplotype. Default = 0.98")
        .double()
        .default(0.98)
        .check { it in 0.5..1.0 }

    val probSwitch by option(
        help = "The probability of a path switch (a recombination) across --prob-switch-distance, " +
                "scaled to each step's actual distance: the base pairs between consecutive bins with " +
                "reads. A smoothing parameter more than a recombination rate, so it does not change " +
                "meaning with --bin-size or with read coverage. Default = 1e-16"
    )
        .double()
        .default(1e-16)
        .validate { require(it > 0.0 && it < 1.0) { "prob-switch must be between 0 and 1 exclusive" } }

    val probSwitchDistance by option(help = "The distance --prob-switch is quoted over, in base " +
            "pairs. Default = 1000000")
        .double()
        .default(1_000_000.0)
        .validate { require(it > 0.0) { "prob-switch-distance must be positive" } }

    val crossType by option(help = PS4G_CROSS_TYPE_HELP + " The posteriors are then over the ordered " +
            "pairs of those parents.").choice(*CrossType.NAMES.toTypedArray())

    val selfingGenerations by option(help = SELFING_GENERATIONS_HELP + " --prob-switch still sets the " +
            "overall smoothing.").int()

    val nParents by option(help = "Restrict the number of parents used for imputation to this number. " +
            "With --cross-type, leave it out or set it to the cross type's 2 or 4 parents. " +
            "Default = 0 will use all parents, or the cross type's.")
        .int()
        .default(0)

    val presenceFile by option(help = "Optional per-founder anchor presence table built from a " +
            "ropebwt3 lift file by `phg build-presence-table`. Used by diploid imputation only. Where a " +
            "founder has no alignable sequence in a window, every read matches the other founder " +
            "alone and the model would otherwise read that as evidence for homozygosity; supplying " +
            "this table lets the heterozygous state tie with the homozygous one instead, leaving " +
            "the transition prior to decide.")
        .default("")

    val pavThreshold by option(help = "A founder whose anchor presence in a window is at or below " +
            "this fraction is treated as absent there, for --presence-file. Between 0.0 and 1.0.  Default = 0.02.")
        .double()
        .default(0.02)
        .validate { require(it in 0.0..1.0) { "pav-threshold must be between 0 and 1" } }

    val pavDamping by option(help = "Strength of the presence/absence correction, 0 to 1. A value of 0 gives " +
            "no correction. A value of 1 is full correction: when one founder is absent, the probability of a homozygote " +
            "equals the probability of a heterozygote. Default = 1.0.")
        .double()
        .default(1.0)
        .validate { require(it in 0.0..1.0) { "pav-damping must be between 0 and 1" } }

    val minProbRatio by option(help = "At each position only probabilities > min-prob-ratio * max probability will be reported. Default = 0.05")
        .double()
        .default(0.05)

    val binSize by option(help = "The size of the bin used for imputation.")
        .int()
        .default(256)
        .validate { require(it > 0.0) { "bin size must be > 0" } }

    val contigsToUse by option(help = "A list of contigs to be imputed. If no list is supplied, all contigs in the ps4g" +
            " file will be imputed. The value can be a comma-separated list or a file containing the list," +
            " with a single contig per line.")
        .default("")

    val myLogger = LogManager.getLogger(ImputeBinProbabilities::class.java)

    private var loadedPresenceTable: PresenceTable? = null

    /**
     * Clikt entry point. Logs the invocation, reports available JVM memory, ensures the
     * [outputDir] exists, and then delegates the imputation work to [imputeProbabilities].
     */
    override fun run() {
        logCommand(this)

        val maxMemory = Runtime.getRuntime().maxMemory()
        println("Max memory is ${maxMemory/1024/1024}mb")

        //create the outParentsDir, if it does not already exist
        if (outputDir.isNotBlank()) File(outputDir).mkdirs()

        CrossType.validate(imputeType, crossType, selfingGenerations, nParents)

        //Get or create the output directory
        val pathToOutputDir = Paths.get(outputDir)
        pathToOutputDir.createDirectories()

        if (presenceFile.isNotBlank()) {
            require(File(presenceFile).exists()) { "--presence-file $presenceFile does not exist." }
            if (imputeType == "haploid") myLogger.warn("--presence-file is ignored for haploid imputation")
            myLogger.info("Loading founder presence table $presenceFile")
            loadedPresenceTable = PresenceTable(File(presenceFile))
            myLogger.info("Presence table window size = ${loadedPresenceTable!!.windowSize}, " +
                    "${loadedPresenceTable!!.nTaxa} taxa, PAV threshold = $pavThreshold")
        }

        imputeProbabilities()

    }

    /**
     * Runs the forward-backward HMM for every input PS4G file and writes posterior probabilities
     * to disk.
     *
     * For each sample this:
     *  1. Reads the PS4G file and collects its contigs, restricted to [contigsToUse] when that
     *     option is supplied.
     *  2. Determines the parent (state) set — restricted to the [nParents] most likely parents via
     *     [MostLikelyPs4gParents] when `nParents > 0`, otherwise every gamete present in the file.
     *  3. Builds the initial state probabilities -- uniform, or the cross's genotype
     *     frequencies with [crossType] -- and, per contig, the distance-scaled transitions
     *     ([SwitchTransitionStep], or [Ps4gCrossModel.transitionStep]) and the emission probabilities
     *     ([GameteSetEmissionProbability]: the homozygous diagonal for a haploid path, every ordered
     *     pair for a diploid one, with the presence/absence correction when a presence table is loaded).
     *  4. Runs [PositionalForwardBackward] over each contig's positions and writes the result to
     *     `<outputDir>/<sampleName>_imputed_probabilities.txt`.
     *
     * @throws IllegalArgumentException if no input read files are provided.
     */
    fun imputeProbabilities() {
        val keyFileLines = readInputFiles.getReadFiles()
        require(keyFileLines.isNotEmpty()) { "Must provide either --path-keyfile or --read-files." }
        val isHaploid = imputeType == "haploid"

        for (fileData in keyFileLines) {
            myLogger.info("Finding $imputeType probabilities for ${fileData.sampleName}")
            val ps4gReader = Ps4gFileReader(fileData.file1, ImputePathFromPs4g.buildContigSet(contigsToUse))

            //the reader has already dropped any contigs not in --contigs-to-use
            val contigs = ps4gReader.contigSet()
            myLogger.info("Contigs: $contigs")

            //if nParents > 0 (or a cross type sets it) find most likely parents, otherwise use the full parent set
            val count = crossType?.let { CrossType.founderCount(it) } ?: nParents
            val numberOfGenomes = ps4gReader.gameteIndexMap().size
            if (crossType != null && numberOfGenomes < count) throw UsageError("--cross-type $crossType needs " +
                    "$count parent gametes, but the ps4g file has $numberOfGenomes.")
            val parentSet = if (count in 1..<numberOfGenomes) {
                MostLikelyPs4gParents(ps4gReader, contigs).bestParents(count)
            } else {
                ps4gReader.gameteIndexMap().keys
            }

            //create a sorted parent list from the set
            val parentList = parentSet.sorted()

            //get the states names for the parent list, because that will be needed to write the output
            val gameteIndexMap = ps4gReader.gameteIndexMap()
            val stateNames = if (isHaploid) {
                parentList.map { gameteIndexMap[it] }
            } else {
                parentList.flatMap { parent1 -> parentList.map { parent2 -> "(${gameteIndexMap[parent1]},${gameteIndexMap[parent2]})" } }

            }

            val numberOfParents = parentSet.size
            myLogger.info("Parent set: $parentSet")

            val numberOfStates = if (isHaploid) numberOfParents else numberOfParents * numberOfParents
            // run() has already refused --cross-type for haploid imputation.
            val cross = crossType?.let { Ps4gCrossModel(it, selfingGenerations!!) }

            /** The model's emissions and transitions for one contig, under [pairing] with a cross type. */
            fun forwardBackward(contig: String, pairing: IntArray?): Pair<PositionalForwardBackward, List<Int>> {
                //Generate list of (index, gamete name) in order by index
                val readMapForContig = ps4gReader.readMapForContig(contig)
                check(readMapForContig != null) { "read data for contig $contig was null for ${fileData.sampleName}" }

                // the presence/absence correction only rewrites heterozygous cells, so a haploid path never uses it
                val emissionProbability = GameteSetEmissionProbability(readMapForContig, parentSet, probCorrect,
                    if (isHaploid) null else loadedPresenceTable, contig, gameteIndexMap, binSize,
                    pavThreshold, pavDamping)
                val lnEmissionArray = if (isHaploid) {
                    {ndx: Int -> emissionProbability.getHomozygousEmissionProbabilityArray(ndx)}
                } else {
                    {ndx: Int -> emissionProbability.getDiploidEmissionProbabilityArray(ndx)}
                }

                val distances = binDistances(readMapForContig.keys)
                val transition = if (cross != null) {
                    cross.transitionStep(pairing!!, distances, probSwitch, probSwitchDistance)
                } else {
                    val (lnNoSwitch, lnSwitch) = transitionLogsByDistance(distances,
                        probSwitch, probSwitchDistance, numberOfParents)
                    SwitchTransitionStep(numberOfParents, !isHaploid, lnNoSwitch, lnSwitch)
                }
                // Uniform, as in ViterbiHMM: no state is favored before the reads are seen. A cross starts
                // from its genotype frequencies, as impute-path-from-ps4g does.
                val initialStateProbs = cross?.initialProbabilities(pairing!!)
                    ?: DoubleArray(numberOfStates) { 1.0 / numberOfStates }
                return PositionalForwardBackward(numberOfStates, readMapForContig.size,
                    initialStateProbs, transition, lnEmissionArray) to readMapForContig.keys.sorted()
            }

            // With a heterozygous cross, the pairing of the four parents with the highest likelihood over the
            // whole genome is kept. The likelihoods come from a pass that keeps no posteriors.
            val pairing = cross?.let {
                if (it.pairings.size == 1) return@let it.pairings[0]
                val totals = it.pairings.map { pairing ->
                    contigs.sumOf { contig -> forwardBackward(contig, pairing).first.forEachPosterior { _, _ -> } }
                }
                val best = totals.indices.maxBy { index -> totals[index] }
                myLogger.info("${fileData.sampleName}: $crossType cross, parents " +
                        "${it.describe(it.pairings[best], parentList.map { p -> gameteIndexMap[p] ?: "none" })}; " +
                        "ln likelihood by pairing ${totals.joinToString(", ") { t -> "%.2f".format(t) }}")
                it.pairings[best]
            }

            val outputFilepath = Paths.get(outputDir).resolve("${fileData.sampleName}_imputed_probabilities.txt")
            val header = "contig\tposition\tstate\tprobability\n"

            getBufferedWriter(outputFilepath.toFile()).use { writer ->
                writer.write(header)

                for (contig in contigs) {
                    val (model, positionList) = forwardBackward(contig, pairing)
                    val positionProbabilities = model.run().posteriorStateProbabilities
                    positionList.mapIndexed { index, positionIndex ->
                        val probabilityArray = positionProbabilities[index]
                        val maxProb = probabilityArray.max()
                        val minProb = maxProb * minProbRatio
                        for (stateIndex in 0 until numberOfStates) {
                            if (probabilityArray[stateIndex] > minProb) {
                                val start = binSize * positionIndex
                                writer.write("$contig\t$start\t${stateNames[stateIndex]}\t${probabilityArray[stateIndex]}")
                                writer.newLine()

                            }
                        }
                    }

                }
            }
        }
    }

    /**
     * Base pairs between consecutive bins with reads, in position order, as [ImputePathFromPs4g]
     * charges them; see [stepDistances].
     */
    private fun binDistances(binPositions: Collection<Int>): IntArray {
        val basePositions = binPositions.sorted().map { bin ->
            val position = bin.toLong() * binSize
            check(position <= Int.MAX_VALUE) { "bin $bin at --bin-size $binSize is beyond ${Int.MAX_VALUE} bp" }
            position.toInt()
        }.toIntArray()
        return stepDistances(basePositions)
    }

}
