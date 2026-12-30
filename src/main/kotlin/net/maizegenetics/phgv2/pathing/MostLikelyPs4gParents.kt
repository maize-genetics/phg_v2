package net.maizegenetics.phgv2.pathing

import net.maizegenetics.phgv2.pathing.ropebwt.Ps4gFileReader
import org.apache.logging.log4j.LogManager

/**
 * Given the read mappings in a PS4G file, finds the most likely parents (gametes) in a stepwise fashion, as a greedy
 * cover of the reads. The gamete hit by the most reads is chosen first. Each later parent is the gamete hit by the
 * most reads that no parent chosen so far hits, so it explains the reads the chosen parents leave unexplained rather
 * than duplicating them. This is the same rule `selectVcfParents` uses for genotypes.
 *
 * Counting the remaining reads, not every read, matters when a parent contributes only a small part of the genome.
 * Most of a founder's raw count is reads it shares with the founders already chosen, so by raw count a founder that
 * resembles the main parents outscores a true parent that carries only a few percent of the genome.
 *
 * Once the chosen parents hit every read, the remaining parents are filled in by decreasing raw count. A parent with
 * few or no remaining reads of its own cannot be told apart from the other founders on these contigs; its remaining
 * read count is logged so that such a choice can be recognized.
 *
 * Parents are identified by their gamete index, as used in the PS4G file. [Ps4gFileReader.gameteIndexMap] maps
 * those indices back to gamete names.
 *
 * @param ps4gReader    a reader for the PS4G file holding the read mappings to be counted
 * @param chromosomeSet the names of the contigs whose read mappings will be used. Every name must be present in
 *                      the PS4G file; small contigs or scaffolds are typically excluded.
 */
class MostLikelyPs4gParents(val ps4gReader: Ps4gFileReader, val chromosomeSet: Set<String>) {

    private val myLogger = LogManager.getLogger(MostLikelyPs4gParents::class.java)

    /**
     * Returns the gamete indices of the [numberOfParents] most likely parents, in the order chosen, using the read
     * mappings for the contigs in [chromosomeSet].
     *
     * @param numberOfParents the number of parents to choose. Must be greater than 1.
     * @throws IllegalArgumentException if [numberOfParents] is not greater than 1.
     * @throws IllegalStateException if a contig in [chromosomeSet] is not in the PS4G file, if every read hits the
     * first parent, or if the file does not contain mappings to enough distinct gametes to choose [numberOfParents]
     * parents.
     */
    fun bestParents(numberOfParents: Int) : Set<Int> {
        require(numberOfParents > 1) {"Number of best parents must be greater than 1."}
        val gameteSets = mutableListOf<Ps4gFileReader.Ps4gGameteSet>()
        for (contig in chromosomeSet) {
            val contigReadMap = ps4gReader.readMapForContig(contig)
            check(contigReadMap != null) { "contigReadMap is null for contig = $contig" +
                    " caused by an incorrect contig name passed to MostLikelyParents." }

            gameteSets.addAll(contigReadMap.entries.flatMap { it.value })
        }

        val rawCounts = gameteCountsFromGameteSets(gameteSets)
        val firstParent = rawCounts.maxByOrNull { it.value }?.key
        check(firstParent != null) { "chosen Parent is null in MostLikelyParents." }
        val bestParentSet = linkedSetOf(firstParent)
        val remainingReadCounts = mutableListOf(rawCounts.getValue(firstParent))

        // The second parent must explain some reads the first misses, or there is no diploid signal at all.
        var remainingSets = gameteSets.filter { !it.gameteIndices.contains(firstParent) }
        check(remainingSets.isNotEmpty()) { "next Parent is null in MostLikelyParents." }

        while (bestParentSet.size < numberOfParents) {
            val remainingCounts = gameteCountsFromGameteSets(remainingSets)
            val nextParent = remainingCounts.maxByOrNull { it.value }?.key
                ?: rawCounts.filterKeys { it !in bestParentSet }.maxByOrNull { it.value }?.key
            check(nextParent != null) {"Could only choose ${bestParentSet.size} best parents."}
            bestParentSet.add(nextParent)
            remainingReadCounts.add(remainingCounts[nextParent] ?: 0)
            remainingSets = remainingSets.filter { !it.gameteIndices.contains(nextParent) }
        }

        val gameteNames = ps4gReader.gameteIndexMap()
        myLogger.info("Parents chosen, with the reads each explains that earlier parents do not: " +
                bestParentSet.zip(remainingReadCounts).joinToString(", ") { (parent, count) ->
                    "${gameteNames[parent] ?: parent} $count"
                } + " (of ${gameteSets.sumOf { it.count }})")
        return bestParentSet
    }

    /**
     * Tallies the read mapping hits to each gamete in [gameteSets].
     *
     * @return a map of gamete index to the sum of the counts of the gamete sets containing that index.
     */
    fun gameteCountsFromGameteSets(gameteSets: List<Ps4gFileReader.Ps4gGameteSet>): Map<Int, Int> {
        return gameteSets.flatMap { gameteSet ->
            gameteSet.gameteIndices.map { index ->
                Pair(
                    index,
                    gameteSet.count
                )
            }
        }.groupingBy { it.first }.fold(0) { acc, pair -> acc + pair.second }

    }

}