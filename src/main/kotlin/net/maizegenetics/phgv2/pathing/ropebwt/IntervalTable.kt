package net.maizegenetics.phgv2.pathing.ropebwt

import net.maizegenetics.phgv2.pathing.ropebwt.Ps4gFileReader.Ps4gGameteSet
import net.maizegenetics.phgv2.utils.getBufferedReader
import java.io.File

/**
 * The anchor intervals of an interval PS4G, with each founder's union mappable length.
 *
 * An interval PS4G is a PS4G whose position column holds the reference start of an anchor interval
 * rather than a binned position. It carries a union read set per interval: every read with at least
 * one founder hit and at most one hit in every founder, counted once in every interval where a
 * founder that hits it places it. Its gamete set is every founder that hits it anywhere.
 *
 * The table is tab-delimited with a header line. The first three columns are contig, start and end
 * (reference coordinates, 0-based half-open). Any further columns are founders, named as the PS4G's
 * gametes, holding that founder's union mappable length U in the interval: the base pairs of the
 * founder's own sequence whose reads land in the interval's union set. A table without founder
 * columns supplies intervals only.
 *
 * The HMM runs over every interval of a contig, including intervals with no reads, whose emission is
 * flat. Steps are charged by the distance between interval midpoints.
 *
 * Heterozygous states use the founders' shares of an interval's reads, U_a / (U_a + U_b), in place
 * of one half. Each U gets a pseudo-count of [mappabilityPseudoCount] times the interval's mean U
 * over every founder in the table, so a founder with no mappable sequence keeps a small share.
 */
class IntervalTable(file: File, val mappabilityPseudoCount: Double = 0.02) {

    /** One anchor interval: reference [start, end) and, when the table has them, U per founder column. */
    data class AnchorInterval(val start: Int, val end: Int, val unionMappable: DoubleArray?) {
        val midpoint: Double get() = (start.toDouble() + end) / 2
    }

    /** Founder names of the U columns, in table order; empty when the table has none. */
    val founders: List<String>

    private val intervalsByContig: Map<String, List<AnchorInterval>>

    init {
        val contigLists = linkedMapOf<String, MutableList<AnchorInterval>>()
        getBufferedReader(file.path).use { reader ->
            val header = reader.readLine()?.split("\t")
            require(header != null && header.size >= 3) {
                "Interval table ${file.path} must start with a header line: contig, start, end, then any founders."
            }
            founders = header.drop(3)
            var lineNumber = 1
            reader.lineSequence().filter { it.isNotBlank() }.forEach { line ->
                lineNumber++
                val fields = line.split("\t")
                require(fields.size == header.size) {
                    "Interval table ${file.path} line $lineNumber has ${fields.size} columns; the header has ${header.size}."
                }
                val start = fields[1].toInt()
                val end = fields[2].toInt()
                require(end > start) { "Interval table ${file.path} line $lineNumber: end $end is not after start $start." }
                val mappable = if (founders.isEmpty()) null
                else DoubleArray(founders.size) { fields[3 + it].toDouble() }
                contigLists.getOrPut(fields[0]) { mutableListOf() }.add(AnchorInterval(start, end, mappable))
            }
        }
        for ((contig, intervals) in contigLists) {
            for (index in 1 until intervals.size) require(intervals[index].start >= intervals[index - 1].end) {
                "Interval table ${file.path}: intervals on $contig must be sorted and not overlap " +
                        "(${intervals[index - 1].start}-${intervals[index - 1].end} then " +
                        "${intervals[index].start}-${intervals[index].end})."
            }
        }
        intervalsByContig = contigLists
    }

    /** True when the table has founder columns, so heterozygous states can use mappability shares. */
    val hasMappability: Boolean get() = founders.isNotEmpty()

    /** The intervals of [contig] in order, or an empty list if the table does not have it. */
    fun intervals(contig: String): List<AnchorInterval> = intervalsByContig[contig] ?: emptyList()

    /**
     * The read map of [contig] with an entry for every interval of the table, keyed by interval
     * start; intervals with no reads get an empty list. Every position in [readMap] must be the start
     * of an interval, since anything else means the PS4G was not written for this table.
     */
    fun completeReadMap(contig: String, readMap: Map<Int, MutableList<Ps4gGameteSet>>): Map<Int, MutableList<Ps4gGameteSet>> {
        val intervals = intervals(contig)
        require(intervals.isNotEmpty()) { "The interval table has no intervals on contig $contig." }
        val starts = intervals.map { it.start }.toHashSet()
        val unknown = readMap.keys.filter { it !in starts }
        require(unknown.isEmpty()) {
            "${unknown.size} PS4G positions on $contig are not interval starts in the interval table " +
                    "(first: ${unknown.min()}). Was the PS4G written with these intervals?"
        }
        return intervals.associate { interval -> interval.start to (readMap[interval.start] ?: mutableListOf()) }
    }

    /** Distance between consecutive interval midpoints of [contig]; element 0 is 0. */
    fun midpointDistances(contig: String): DoubleArray {
        val intervals = intervals(contig)
        return DoubleArray(intervals.size) { index ->
            if (index == 0) 0.0 else intervals[index].midpoint - intervals[index - 1].midpoint
        }
    }

    /**
     * Smoothed union mappable length per interval start of [contig], indexed by PS4G gamete index:
     * U + [mappabilityPseudoCount] x the interval's mean U over every founder in the table. Every gamete
     * of [gameteIndexMap] must be a founder column of the table.
     */
    fun mappabilityByPosition(contig: String, gameteIndexMap: Map<Int, String>): Map<Int, DoubleArray> {
        require(hasMappability) { "The interval table has no founder columns." }
        val column = founders.withIndex().associate { it.value to it.index }
        val missing = gameteIndexMap.values.filter { it !in column }
        require(missing.isEmpty()) { "Gametes missing from the interval table's founder columns: $missing" }
        val gameteCount = (gameteIndexMap.keys.maxOrNull() ?: -1) + 1
        return intervals(contig).associate { interval ->
            val mappable = interval.unionMappable!!
            val pseudoCount = mappabilityPseudoCount * mappable.average()
            val byGamete = DoubleArray(gameteCount)
            for ((gameteIndex, name) in gameteIndexMap) byGamete[gameteIndex] = mappable[column.getValue(name)] + pseudoCount
            interval.start to byGamete
        }
    }

    /**
     * Converts an interval path of [contig] -- one call per interval, in order -- to BED records,
     * merging runs of equal calls. A run spans from its first interval's start to the next run's first
     * interval start, so records are gapless; the last ends at the last interval's end.
     */
    fun <T> pathToRecords(contig: String, calls: List<T>, mergeAdjacent: Boolean = true): List<PathInterval<T>> {
        val intervals = intervals(contig)
        require(calls.size == intervals.size) { "Path has ${calls.size} calls for ${intervals.size} intervals on $contig." }
        val records = mutableListOf<PathInterval<T>>()
        var runStart = 0
        for (index in calls.indices) {
            val isLast = index == calls.lastIndex
            if (!isLast && mergeAdjacent && calls[index] == calls[index + 1]) continue
            val end = if (isLast) intervals[index].end else intervals[index + 1].start
            records.add(PathInterval(contig, intervals[runStart].start, end, calls[runStart]))
            runStart = index + 1
        }
        return records
    }
}
