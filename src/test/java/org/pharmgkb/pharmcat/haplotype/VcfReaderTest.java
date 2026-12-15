package org.pharmgkb.pharmcat.haplotype;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.TestInfo;
import org.pharmgkb.common.util.PathUtils;
import org.pharmgkb.parser.vcf.VcfFormatException;
import org.pharmgkb.pharmcat.TestUtils;
import org.pharmgkb.pharmcat.VcfFile;
import org.pharmgkb.pharmcat.definition.DefinitionReader;

import static org.junit.jupiter.api.Assertions.*;


/**
 * JUnit test for {@link VcfReader}.
 *
 * @author Mark Woon
 */
class VcfReaderTest {

  @Test
  void testCompressed() throws Exception {

    VcfReader reader = new VcfReader(PathUtils.getPathToResource("org/pharmgkb/pharmcat/multisample.vcf.bgz"));
    assertEquals(2, reader.getVcfMetadata().getNumSamples());
    Map<String, SampleAllele> alleleMap = reader.getAlleleMap();
    assertEquals(15, alleleMap.size());
  }


  @Test
  void testHaploidOnAutosomeWarning(TestInfo testInfo) throws Exception {
    Path vcfFile = TestUtils.getTestOutputDir(testInfo, false).resolve("haploidOnAutosome.vcf");
    Files.writeString(vcfFile, """
        ##fileformat=VCFv4.2
        ##contig=<ID=chr6,assembly=GRCh38.p13,species="Homo sapiens">
        ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSample_1
        chr6\t18130687\trs1142345\tT\tC\t.\tPASS\t.\tGT\t1
        """);

    VcfReader reader = new VcfReader(vcfFile);

    assertEquals(List.of("Only 1 allele found (GT=1), expecting 2. Treating the other allele as missing (like 1|.)."),
        List.copyOf(reader.getWarnings().get("chr6:18130687")));
  }


  /**
   * A haploid genotype on a chromosome that always has two copies is kept if it is a variant allele and discarded as a
   * missing position if it is a reference allele.  A discarded reference allele still has a say if its record is
   * given again with a different genotype.
   */
  @Test
  void testHaploidOnDiploidChromosome(TestInfo testInfo) throws Exception {
    Path vcfFile = TestUtils.getTestOutputDir(testInfo, false).resolve("haploidOnDiploidChromosome.vcf");
    Files.writeString(vcfFile, """
        ##fileformat=VCFv4.2
        ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSample_1
        chr6\t100\t.\tT\tC\t.\tPASS\t.\tGT\t1
        chr6\t101\t.\tT\tC\t.\tPASS\t.\tGT\t0
        chr6\t102\t.\tT\tC\t.\tPASS\t.\tGT\t0
        chr6\t102\t.\tT\tC\t.\tPASS\t.\tGT\t0/1
        chr6\t103\t.\tT\tC\t.\tPASS\t.\tGT\t1/.
        chr6\t104\t.\tT\tC\t.\tPASS\t.\tGT\t.
        chrX\t105\t.\tT\tC\t.\tPASS\t.\tGT\t1
        """);

    VcfReader reader = new VcfReader(vcfFile);

    assertEquals(List.of("chr6:100", "chr6:103", "chrX:105"), List.copyOf(reader.getAlleleMap().keySet()));
    assertEquals(List.of("chr6:102"), List.copyOf(reader.getConflictingRecords().keySet()));
  }


  private static VcfReader readChrX(TestInfo testInfo, String... genotypes) throws IOException {
    StringBuilder builder = new StringBuilder("""
        ##fileformat=VCFv4.2
        ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSample_1
        """);
    for (int x = 0; x < genotypes.length; x += 1) {
      builder.append("chrX\t").append(100 + x).append("\t.\tC\tT\t.\tPASS\t.\tGT\t").append(genotypes[x]).append("\n");
    }
    Path vcfFile = TestUtils.getTestOutputDir(testInfo, false).resolve("chrX.vcf");
    Files.writeString(vcfFile, builder.toString());
    return new VcfReader(vcfFile);
  }

  /**
   * chrX is haploid when every genotype is a bare single allele.
   */
  @Test
  void testChrXAllHaploid(TestInfo testInfo) throws Exception {
    VcfReader reader = readChrX(testInfo, "0", "1");

    assertEquals(0, reader.getWarnings().size());
    assertEquals("C", reader.getAlleleMap().get("chrX:100").getVcfCall());
    assertNull(reader.getAlleleMap().get("chrX:100").getComputedAllele2());
    assertEquals("T", reader.getAlleleMap().get("chrX:101").getVcfCall());
    assertNull(reader.getAlleleMap().get("chrX:101").getComputedAllele2());
  }

  /**
   * chrX with a mix of haploid and two-allele genotypes is left alone (the gene will not be called).
   */
  @Test
  void testChrXMixedPloidy(TestInfo testInfo) throws Exception {
    VcfReader reader = readChrX(testInfo, "0/0", "1", "0", "./1", "./0");
    Map<String, SampleAllele> alleleMap = reader.getAlleleMap();

    assertEquals(0, reader.getWarnings().size());
    assertEquals(List.of("C/C", "T", "C", "./T", "./C"), alleleMap.values().stream().map(SampleAllele::getVcfCall).toList());
  }

  /**
   * chrX is diploid when every genotype has two alleles: partial genotypes are then handled as on an autosome.
   */
  @Test
  void testChrXDiploidPartial(TestInfo testInfo) throws Exception {
    VcfReader reader = readChrX(testInfo, "0/0", "./1", "./0");
    Map<String, SampleAllele> alleleMap = reader.getAlleleMap();

    assertEquals("C/C", alleleMap.get("chrX:100").getVcfCall());
    assertFalse(reader.getWarnings().containsKey("chrX:100"));

    // half-missing ALT
    assertEquals("./T", alleleMap.get("chrX:101").getVcfCall());
    assertEquals(List.of("1 genotype found (GT=./1), expecting 2."), List.copyOf(reader.getWarnings().get("chrX:101")));

    // half-missing reference is a missing position
    assertFalse(alleleMap.containsKey("chrX:102"));
    assertEquals(List.of("Ignoring: only a single genotype found (GT=./0).  Since it's reference, treating this as a " +
            "missing position."),
        List.copyOf(reader.getWarnings().get("chrX:102")));
  }

  /**
   * A partial reference genotype and a different genotype in a record given again cannot both be right, whichever
   * comes first.  This must work the same way on chrX as on an autosome.
   */
  @Test
  void testDuplicateAfterPartialReference(TestInfo testInfo) throws Exception {
    StringBuilder builder = new StringBuilder()
        .append("##fileformat=VCFv4.2\n")
        .append("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n")
        .append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n");
    for (String chr : List.of("chr1", "chrX")) {
      // partial reference, then valid
      builder.append(chr).append("\t100\t.\tC\tT\t.\tPASS\t.\tGT\t./0\n");
      builder.append(chr).append("\t100\t.\tC\tT\t.\tPASS\t.\tGT\t0/1\n");
      // valid, then partial reference
      builder.append(chr).append("\t101\t.\tC\tT\t.\tPASS\t.\tGT\t0/1\n");
      builder.append(chr).append("\t101\t.\tC\tT\t.\tPASS\t.\tGT\t./0\n");
      // partial reference, then no call
      builder.append(chr).append("\t102\t.\tC\tT\t.\tPASS\t.\tGT\t./0\n");
      builder.append(chr).append("\t102\t.\tC\tT\t.\tPASS\t.\tGT\t./.\n");
    }
    Path vcfFile = TestUtils.getTestOutputDir(testInfo, false).resolve("duplicates.vcf");
    Files.writeString(vcfFile, builder.toString());
    VcfReader reader = new VcfReader(vcfFile);
    Map<String, SampleAllele> alleleMap = reader.getAlleleMap();

    String singleRefWarning = "Ignoring: only a single genotype found (GT=./0).  Since it's reference, treating this " +
        "as a missing position.";
    for (String chr : List.of("chr1", "chrX")) {
      for (String chrPos : List.of(chr + ":100", chr + ":101")) {
        assertFalse(alleleMap.containsKey(chrPos), chrPos);
        assertTrue(reader.getConflictingRecords().containsKey(chrPos), chrPos);
      }

      assertFalse(alleleMap.containsKey(chr + ":102"), chr);
      assertEquals(List.of("Ignoring: no call (./.)", singleRefWarning),
          List.copyOf(reader.getWarnings().get(chr + ":102")), chr);
    }
  }

  /**
   * A record given more than once with the same genotype is read from a later copy if the first copy was discarded
   * for something other than its genotype (here, the AD check).
   */
  @Test
  void testDuplicateAfterDiscardedCopy(TestInfo testInfo) throws Exception {
    String vcf = "##fileformat=VCFv4.2\n" +
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n" +
        "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">\n" +
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n" +
        "chr1\t100\t.\tC\tT\t.\tPASS\t.\tGT:AD\t0/1:20,0\n" +
        "chr1\t100\t.\tC\tT\t.\tPASS\t.\tGT:AD\t0/1:12,8\n";
    Path vcfFile = TestUtils.getTestOutputDir(testInfo, false).resolve("duplicates.vcf");
    Files.writeString(vcfFile, vcf);
    VcfReader reader = new VcfReader(vcfFile);

    assertTrue(reader.getAlleleMap().containsKey("chr1:100"));
    assertEquals("C/T", reader.getAlleleMap().get("chr1:100").getVcfCall());
    assertFalse(reader.getConflictingRecords().containsKey("chr1:100"));
    assertEquals(List.of(
            "Discarding genotype at this position because GT field indicates heterozygous (0/1) but AD field " +
                "indicates homozygous (20,0)",
            "Duplicate entry found in VCF; this entry trumps previous invalid entry."),
        List.copyOf(reader.getWarnings().get("chr1:100")));
  }

  /**
   * A genotype with more than two alleles is not supported: the position is treated as missing.
   */
  @Test
  void testMoreThanTwoAlleles(TestInfo testInfo) throws Exception {
    List<String> genotypes = List.of("././1", "0/1/1", "1|1|0", "./././.", "0/0/0");
    StringBuilder builder = new StringBuilder()
        .append("##fileformat=VCFv4.2\n")
        .append("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n")
        .append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n");
    for (String chr : List.of("chr1", "chrX", "chrM")) {
      for (int x = 0; x < genotypes.size(); x += 1) {
        builder.append(chr).append("\t").append(100 + x).append("\t.\tC\tT\t.\tPASS\t.\tGT\t")
            .append(genotypes.get(x)).append("\n");
      }
      // so that there is something valid on each chromosome
      builder.append(chr).append("\t200\t.\tC\tT\t.\tPASS\t.\tGT\t").append(chr.equals("chrM") ? "1" : "0/1")
          .append("\n");
    }
    Path vcfFile = TestUtils.getTestOutputDir(testInfo, false).resolve("polyploid.vcf");
    Files.writeString(vcfFile, builder.toString());
    VcfReader reader = new VcfReader(vcfFile);

    assertEquals(List.of("chr1:200", "chrM:200", "chrX:200"), List.copyOf(reader.getAlleleMap().keySet()));
    for (String chr : List.of("chr1", "chrX", "chrM")) {
      for (int x = 0; x < genotypes.size(); x += 1) {
        String gt = genotypes.get(x);
        String expected = switch (gt) {
          case "./././." -> "Ignoring: no call (./././.)";
          case "0/0/0" -> "Ignoring: 3 genotypes found (GT=0/0/0), only 1 or 2 are supported.  " +
              "Since it's reference, treating this as a missing position.";
          default -> "3 genotypes found (GT=" + gt + "), only 1 or 2 are supported.  Its gene will not be called.";
        };
        assertEquals(List.of(expected), List.copyOf(reader.getWarnings().get(chr + ":" + (100 + x))), chr + " " + gt);
      }
    }
    // only those with a variant allele
    Map<String, String> expectedUnsupported = new HashMap<>();
    for (String chr : List.of("chr1", "chrX", "chrM")) {
      expectedUnsupported.put(chr + ":100", "././1");
      expectedUnsupported.put(chr + ":101", "0/1/1");
      expectedUnsupported.put(chr + ":102", "1|1|0");
    }
    assertEquals(expectedUnsupported, reader.getUnsupportedGenotypes());
    assertFalse(reader.isFromUncombinedRecords("chr1:101"));
  }

  @Test
  void testUncombinedRecords(TestInfo testInfo) throws Exception {
    Path vcfFile = TestUtils.getTestOutputDir(testInfo, false).resolve("uncombined.vcf");
    Files.writeString(vcfFile, """
        ##fileformat=VCFv4.2
        ##FILTER=<ID=PCATxCONFLICT,Description="Records for the position cannot be combined for every sample">
        ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
        chr1\t100\t.\tC\tT,G\t.\tPCATxCONFLICT\t.\tGT\t1/1/2
        chr1\t200\t.\tC\tT,G\t.\tPCATxCONFLICT\t.\tGT\t1/2
        """);
    VcfReader reader = new VcfReader(vcfFile);

    assertEquals(Map.of("chr1:100", "1/1/2"), reader.getUnsupportedGenotypes());
    assertTrue(reader.isFromUncombinedRecords("chr1:100"));
    assertEquals(List.of("PharmCAT preprocessor could not combine the records for this position (filter " +
            "PCATxCONFLICT): the sample's genotypes in them contradict each other (GT=1/1/2).  Its gene will not be " +
            "called."),
        List.copyOf(reader.getWarnings().get("chr1:100")));
    // the filter is for the record: this sample's genotype is fine
    assertEquals(List.of("chr1:200"), List.copyOf(reader.getAlleleMap().keySet()));
    assertEquals(List.of(), List.copyOf(reader.getWarnings().get("chr1:200")));
  }

  @Test
  void testRepeatedRecords(TestInfo testInfo) throws Exception {
    Path vcfFile = TestUtils.getTestOutputDir(testInfo, false).resolve("repeated.vcf");
    Files.writeString(vcfFile, """
        ##fileformat=VCFv4.2
        ##FILTER=<ID=PCATxCONFLICT,Description="Records for the position cannot be combined for every sample">
        ##FILTER=<ID=PCATxDUPLICATE,Description="Position has a record that is given more than once">
        ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
        chr1\t100\t.\tC\tT\t.\tPCATxDUPLICATE\t.\tGT\t0/1
        chr1\t200\t.\tC\tT\t.\tPCATxCONFLICT;PCATxDUPLICATE\t.\tGT\t1/./.
        """);
    VcfReader reader = new VcfReader(vcfFile);

    String repeated = "PharmCAT preprocessor found a record for this position more than once in the VCF (filter " +
        "PCATxDUPLICATE).  A sample with the same genotype in each of them is not affected.";
    // the genotype is used
    assertEquals(List.of("chr1:100"), List.copyOf(reader.getAlleleMap().keySet()));
    assertEquals(List.of(repeated), List.copyOf(reader.getWarnings().get("chr1:100")));
    // the sample did not have the same genotype in each of them
    assertEquals(Map.of("chr1:200", "1/./."), reader.getUnsupportedGenotypes());
    assertEquals(List.of("PharmCAT preprocessor could not combine the records for this position (filter " +
            "PCATxCONFLICT): the sample's genotypes in them contradict each other (GT=1/./.).  Its gene will not be " +
            "called.", repeated),
        List.copyOf(reader.getWarnings().get("chr1:200")));
  }

  @Test
  void testAlleleOrder() throws Exception {
    VcfReader reader = new VcfReader(PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/VcfReaderTest-alleleOrder.vcf"));
    Map<String, SampleAllele> alleleMap = reader.getAlleleMap();

    // only expect 4 because 0|. and .|0 will be ignored
    assertEquals(4, alleleMap.size());

    reader.getWarnings().keySet()
        .forEach(p -> {
          System.out.println(p);
          for (String warning : reader.getWarnings().get(p)) {
            System.out.println(" * " + warning);
          }
        });

    // .|1
    String chrPos = "chr1:97079005";
    assertTrue(reader.getWarnings().containsKey(chrPos));
    assertEquals(1, reader.getWarnings().get(chrPos).size());
    assertTrue(reader.getWarnings().get(chrPos).contains("1 genotype found (GT=.|1), expecting 2."));
    SampleAllele sa = alleleMap.get(chrPos);
    assertNotNull(sa);
    assertNull(sa.getAllele1());
    assertEquals("T", sa.getAllele2());

    // 1|.
    chrPos = "chr1:97079071";
    assertTrue(reader.getWarnings().containsKey(chrPos));
    assertEquals(1, reader.getWarnings().get(chrPos).size());
    assertTrue(reader.getWarnings().get(chrPos).contains("1 genotype found (GT=1|.), expecting 2."));
    assertTrue(alleleMap.containsKey(chrPos));

    // 0|.
    chrPos = "chr1:97079076";
    assertTrue(reader.getWarnings().containsKey(chrPos));
    assertEquals(1, reader.getWarnings().get(chrPos).size());
    assertTrue(reader.getWarnings().get(chrPos).contains("Ignoring: only a single genotype found (GT=0|.).  Since it's reference, treating this as a missing position."));
    assertFalse(alleleMap.containsKey(chrPos));
    // .|0
    chrPos = "chr1:97079077";
    assertTrue(reader.getWarnings().containsKey(chrPos));
    assertEquals(1, reader.getWarnings().get("chr1:97079077").size());
    assertTrue(reader.getWarnings().get("chr1:97079077").contains("Ignoring: only a single genotype found (GT=.|0).  Since it's reference, treating this as a missing position."));
    assertFalse(alleleMap.containsKey(chrPos));
  }


  @Test
  void testPhasing() throws Exception {

    VcfReader reader = new VcfReader(PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/VcfReaderTest-phasing.vcf"));
    Map<String, SampleAllele> alleleMap = reader.getAlleleMap();
    assertEquals(6, alleleMap.size());
    for (String chrPos : alleleMap.keySet()) {
      SampleAllele sa = alleleMap.get(chrPos);
      assertEquals(chrPos, sa.getChrPosition());
      if (sa.getChromosome().equals("chr3")) {
        // we treat homogeneous as phased
        assertTrue(sa.isEffectivelyPhased());
      } else {
        assertFalse(sa.isEffectivelyPhased());
      }
    }
  }


  private void printWarnings(VcfReader reader) {
    for (String key : reader.getWarnings().keySet()) {
      System.out.println(key);
      System.out.println("\t" + reader.getWarnings().get(key));
    }
  }


  @Test
  void testGvcfAlt() throws Exception {

    VcfReader reader = new VcfReader(PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/VcfReaderTest-structuralAlt.vcf"));
    assertNotNull(reader.getWarnings());
    printWarnings(reader);

    assertEquals(6, reader.getWarnings().size());
    assertEquals(1, reader.getWarnings().get("chr1:1").size());
    assertFalse((reader.getWarnings().get("chr1:1")).iterator().next().contains("Discarded"));
    assertEquals(1, reader.getWarnings().get("chr1:2").size());
    assertFalse((reader.getWarnings().get("chr1:2")).iterator().next().contains("Discarded"));
    assertEquals(1, reader.getWarnings().get("chr1:3").size());
    assertFalse((reader.getWarnings().get("chr1:3")).iterator().next().contains("Discarded"));
    assertEquals(1, reader.getWarnings().get("chr1:4").size());
    assertTrue((reader.getWarnings().get("chr1:4")).iterator().next().contains("Discarded"));
    assertEquals(1, reader.getWarnings().get("chr1:5").size());
    assertTrue((reader.getWarnings().get("chr1:5")).iterator().next().contains("Discarded"));
    assertEquals(1, reader.getWarnings().get("chr1:6").size());
    assertTrue((reader.getWarnings().get("chr1:6")).iterator().next().contains("Discarded"));

    Map<String, SampleAllele> alleleMap = reader.getAlleleMap();
    assertEquals(3, alleleMap.size());
    assertNotNull(alleleMap.get("chr1:1"));
    assertNotNull(alleleMap.get("chr1:2"));
    assertNotNull(alleleMap.get("chr1:3"));
  }

  @Test
  void testFilters() throws Exception {

    Path definitionFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/VcfReaderTest-filters.json");
    DefinitionReader definitionReader = new DefinitionReader(List.of(definitionFile), null);

    Path vcfFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/VcfReaderTest-filters.vcf");
    VcfReader reader = new VcfReader(definitionReader, vcfFile);

    assertNotNull(reader.getWarnings());
    printWarnings(reader);

    assertNotNull(reader.getWarnings().get("chr10:94938828"));
    assertEquals(1, reader.getWarnings().get("chr10:94938828").size());
    assertEquals("The genetic variation at this position does not match what is in the allele definition (expected G, found T in VCF)",
        reader.getWarnings().get("chr10:94938828").iterator().next());

    assertNotNull(reader.getWarnings().get("chr10:94938683"));
    assertEquals(1, reader.getWarnings().get("chr10:94938683").size());
    assertEquals("Discarded genotype at this position because REF in VCF (G) does not match expected reference (A)",
        reader.getWarnings().get("chr10:94938683").iterator().next());

    assertNotNull(reader.getWarnings().get("chr10:94941982"));
    assertEquals(1, reader.getWarnings().get("chr10:94941982").size());
    assertEquals("Discarded genotype at this position because REF in VCF (GA) does not match expected reference (G)",
        reader.getWarnings().get("chr10:94941982").iterator().next());

    assertNotNull(reader.getWarnings().get("chr10:94941897"));
    assertEquals(1, reader.getWarnings().get("chr10:94941897").size());
    assertEquals("PharmCAT preprocessor detected REF mismatch (filter PCATxREF) but this does not match " +
            "current data.  Was the VCF preprocessed with a different version of PharmCAT?",
        reader.getWarnings().get("chr10:94941897").iterator().next());

    assertNotNull(reader.getWarnings().get("chr10:94941915"));
    assertEquals(1, reader.getWarnings().get("chr10:94941915").size());
    assertEquals("PharmCAT preprocessor detected ALT mismatch (filter PCATxALT) but this does not match " +
            "current data (expected A and got A).  Was the VCF preprocessed with a different version of PharmCAT?",
        reader.getWarnings().get("chr10:94941915").iterator().next());

    assertNotNull(reader.getWarnings().get("chr10:94949281"));
    assertEquals(1, reader.getWarnings().get("chr10:94949281").size());
    assertEquals("ALT uses structural variation '<*>'",
        reader.getWarnings().get("chr10:94949281").iterator().next());

    assertEquals(6, reader.getWarnings().size());
  }

  @Test
  void testAdField() throws Exception {

    Path definitionFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/VcfReaderTest-filters.json");
    DefinitionReader definitionReader = new DefinitionReader(List.of(definitionFile), null);

    Path vcfFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/VcfReaderTest-AD.vcf");
    VcfReader reader = new VcfReader(definitionReader, vcfFile);

    assertNotNull(reader.getWarnings());
    printWarnings(reader);

    String pos = "chr10:94942254";
    assertNotNull(reader.getWarnings().get(pos));
    assertEquals(1, reader.getWarnings().get(pos).size());
    assertEquals("Discarding genotype at this position because GT field indicates heterozygous (0/1) but AD field indicates homozygous (91,0)",
        reader.getWarnings().get(pos).iterator().next());

    pos = "chr10:94942255";
    assertNotNull(reader.getWarnings().get(pos));
    assertEquals(1, reader.getWarnings().get(pos).size());
    assertEquals("Discarding genotype at this position because GT field indicates heterozygous (0/1) but AD field indicates homozygous (0,91)",
        reader.getWarnings().get(pos).iterator().next());

    assertEquals(2, reader.getWarnings().size());
  }

  @Test
  void testAdFieldUnknown() throws Exception {

    Path definitionFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/VcfReaderTest-filters.json");
    DefinitionReader definitionReader = new DefinitionReader(List.of(definitionFile), null);

    Path vcfFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/VcfReaderTest-AD-unknown.vcf");
    VcfReader reader = new VcfReader(definitionReader, vcfFile);

    assertNotNull(reader.getWarnings());
    printWarnings(reader);
    assertEquals(0, reader.getWarnings().size());
  }

  @Test
  void testAdFieldInvalid() throws Exception {

    Path definitionFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/VcfReaderTest-filters.json");
    DefinitionReader definitionReader = new DefinitionReader(List.of(definitionFile), null);

    Path vcfFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/VcfReaderTest-AD-invalid.vcf");
    VcfReader reader = new VcfReader(definitionReader, vcfFile);

    assertNotNull(reader.getWarnings());
    printWarnings(reader);
    assertEquals(1, reader.getWarnings().size());
    assertEquals(1, reader.getWarnings().get("VCF").size());
    assertEquals("INFO header for AD has unexpected number (f). Expecting 'R'. Treating number as '.' and ignoring AD field.",
        reader.getWarnings().get("VCF").first());
  }

  @Test
  void testAdFieldMissing() throws Exception {

    Path definitionFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/VcfReaderTest-filters.json");
    DefinitionReader definitionReader = new DefinitionReader(List.of(definitionFile), null);

    Path vcfFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/VcfReaderTest-AD-missing.vcf");
    VcfReader reader = new VcfReader(definitionReader, vcfFile);

    assertNotNull(reader.getWarnings());
    printWarnings(reader);

    String pos = "chr10:94942254";
    assertNotNull(reader.getWarnings().get(pos));
    assertEquals(1, reader.getWarnings().get(pos).size());
    assertEquals("Discarding genotype at this position because GT field indicates heterozygous (0/1) but AD field indicates homozygous (91,0)",
        reader.getWarnings().get(pos).iterator().next());

    pos = "chr10:94942255";
    assertNotNull(reader.getWarnings().get(pos));
    assertEquals(1, reader.getWarnings().get(pos).size());
    assertEquals("Discarding genotype at this position because GT field indicates heterozygous (0/1) but AD field indicates homozygous (0,91)",
        reader.getWarnings().get(pos).iterator().next());

    assertEquals(3, reader.getWarnings().size());
    assertEquals(1, reader.getWarnings().get("VCF").size());
    assertEquals(VcfReader.MSG_AD_FORMAT_MISSING, reader.getWarnings().get("VCF").first());
  }



  @Test
  void testFiltersNoDefinition() throws Exception {

    Path vcfFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/VcfReaderTest-filters.vcf");
    VcfReader reader = new VcfReader(vcfFile);

    assertNotNull(reader.getWarnings());

    assertNotNull(reader.getWarnings().get("chr10:94938828"));
    assertEquals(1, reader.getWarnings().get("chr10:94938828").size());
    assertTrue(reader.getWarnings().get("chr10:94938828")
        .contains("The genetic variation at this position does not match what is in the allele definition"));

    assertNotNull(reader.getWarnings().get("chr10:94938683"));
    assertEquals(1, reader.getWarnings().get("chr10:94938683").size());
    assertTrue(reader.getWarnings().get("chr10:94938683")
        .contains("Discarded genotype at this position because REF in VCF (G) does not match expected reference"));

    assertNotNull(reader.getWarnings().get("chr10:94941982"));
    assertEquals(1, reader.getWarnings().get("chr10:94941982").size());
    assertTrue(reader.getWarnings().get("chr10:94941982")
        .contains("Discarded genotype at this position because REF in VCF (GA) does not match expected reference"));

    assertNotNull(reader.getWarnings().get("chr10:94941897"));
    assertEquals(1, reader.getWarnings().get("chr10:94941897").size());
    assertEquals("Discarded genotype at this position because REF in VCF (G) does not match expected reference",
        reader.getWarnings().get("chr10:94941897").iterator().next());

    assertNotNull(reader.getWarnings().get("chr10:94941915"));
    assertEquals(1, reader.getWarnings().get("chr10:94941915").size());
    assertEquals("The genetic variation at this position does not match what is in the allele definition",
        reader.getWarnings().get("chr10:94941915").iterator().next());

    assertNotNull(reader.getWarnings().get("chr10:94949281"));
    assertEquals(1, reader.getWarnings().get("chr10:94949281").size());
    assertEquals("ALT uses structural variation '<*>'",
        reader.getWarnings().get("chr10:94949281").iterator().next());

    assertEquals(6, reader.getWarnings().size());
  }


  @Test
  void testIsVcf(TestInfo testInfo) throws IOException {
    Path file = TestUtils.createTempFile(testInfo, ".vcf");
    assertFalse(VcfFile.isVcfFile(file.getParent()));
    assertTrue(VcfFile.isVcfFile(file));
    assertTrue(VcfFile.isVcfFile(TestUtils.createTempFile(testInfo, ".vcf.gz")));
    assertTrue(VcfFile.isVcfFile(TestUtils.createTempFile(testInfo, ".vcf.bgz")));

    assertFalse(VcfFile.isVcfFile(TestUtils.createTempFile(testInfo, ".txt")));
    assertFalse(VcfFile.isVcfFile(TestUtils.createTempFile(testInfo, ".txt.gz")));
  }


  @Test
  void testBadAllele() {

    assertThrows(VcfFormatException.class, () -> {
      VcfReader reader = new VcfReader(PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/VcfReaderTest-badAllele.vcf"));
      assertNotNull(reader.getWarnings());
      printWarnings(reader);
    });
  }

  @Test
  void phaseSet() throws IOException {
    Path vcfFile = PathUtils.getPathToResource("org/pharmgkb/pharmcat/haplotype/VcfReaderTest-phaseSet.vcf");

    VcfReader vcfReader = new VcfReader(vcfFile, "Sample_1");
    assertEquals(0, vcfReader.getWarnings().size());
    assertNotNull(vcfReader.getAlleleMap().get("chr19:40991367").getPhaseSet());
    assertNull(vcfReader.getAlleleMap().get("chr19:40991381").getPhaseSet());
    assertEquals(6, vcfReader.getAlleleMap().entrySet().stream()
        .filter(sa -> sa.getValue().getPhaseSet() != null)
        .count()
    );

    vcfReader = new VcfReader(vcfFile, "Sample_2");
    assertEquals(0, vcfReader.getWarnings().size());
    assertEquals(0, vcfReader.getAlleleMap().entrySet().stream()
        .filter(sa -> sa.getValue().getPhaseSet() != null)
        .count()
    );
  }
}
