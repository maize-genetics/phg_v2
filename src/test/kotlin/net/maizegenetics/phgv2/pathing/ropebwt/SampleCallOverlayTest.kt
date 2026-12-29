package net.maizegenetics.phgv2.pathing.ropebwt

import htsjdk.variant.variantcontext.Allele
import htsjdk.variant.vcf.VCFFileReader
import org.junit.jupiter.api.Assertions.assertEquals
import org.junit.jupiter.api.Assertions.assertNull
import org.junit.jupiter.api.Test
import org.junit.jupiter.api.io.TempDir
import java.io.File

class SampleCallOverlayTest {

    private fun writeVcf(file: File, sample: String, records: List<String>): File {
        file.writeText(
            "##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n" +
                    "##contig=<ID=chr1,length=1000>\n" +
                    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t$sample\n" +
                    records.joinToString("") { "$it\n" })
        return file
    }

    /**
     * htsjdk gives every symbolic allele the same empty base string, so the overlay compares symbolic
     * alleles by name ([alleleKey]), as the path pairing does: a sample's `<INS>` is the panel's `<INS>`,
     * not the first symbolic allele the panel lists, and a `<CNV>` the panel lacks is not matched at all.
     */
    @Test
    fun symbolicAllelesAreMatchedByNameNotByTheirEmptyBases(@TempDir dir: File) {
        val panel = writeVcf(File(dir, "panel.vcf"), "founder", listOf(
            "chr1\t300\t.\tA\t<DEL>,<INS>\t.\t.\t.\tGT\t1",
            "chr1\t400\t.\tA\t<INS>\t.\t.\t.\tGT\t1"))
        val sample = writeVcf(File(dir, "sample.vcf"), "sample", listOf(
            "chr1\t300\t.\tA\t<INS>\t.\t.\t.\tGT\t1/1",
            "chr1\t400\t.\tA\t<CNV>\t.\t.\t.\tGT\t1/1"))
        val panelRecords = VCFFileReader(panel, false).use { it.toList() }
        val deletion = Allele.create("<DEL>")

        SampleCallOverlay(sample, mapOf("chr1" to 0)).use { overlay ->
            val atInsertion = panelRecords[0]
            val written = overlay.overlay(atInsertion, overlay.recordAt(atInsertion), "sample",
                listOf(deletion, deletion))
            assertEquals(listOf("<INS>", "<INS>"), written!!.alleles.map { it.displayString },
                "the sample's <INS> is written as the panel's <INS>, not its <DEL>")

            val atCnv = panelRecords[1]
            val kept = overlay.overlay(atCnv, overlay.recordAt(atCnv), "sample", null)
            assertNull(kept, "a <CNV> the panel record lacks is not matched to its <INS>")

            val counts = overlay.counts.getValue("sample")
            assertEquals(1, counts.sampleCalls)
            assertEquals(1, counts.overwritten, "<INS>/<INS> differs from the composed <DEL>/<DEL>")
            assertEquals(0, counts.agreed)
            assertEquals(1, counts.unmatchedAlleles)
        }
    }
}
