package org.pharmgkb.pharmcat.haplotype;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStreamReader;
import java.lang.invoke.MethodHandles;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.SortedMap;
import java.util.TreeMap;
import java.util.regex.Pattern;
import java.util.zip.GZIPInputStream;
import com.google.common.base.Preconditions;
import com.google.common.collect.ImmutableMap;
import com.google.common.collect.ImmutableSet;
import com.google.common.collect.SortedSetMultimap;
import com.google.common.collect.TreeMultimap;
import org.jspecify.annotations.Nullable;
import org.pharmgkb.common.comparator.ChromosomePositionComparator;
import org.pharmgkb.parser.vcf.VcfFormatException;
import org.pharmgkb.parser.vcf.VcfLineParser;
import org.pharmgkb.parser.vcf.VcfParser;
import org.pharmgkb.parser.vcf.model.ContigMetadata;
import org.pharmgkb.parser.vcf.model.FormatMetadata;
import org.pharmgkb.parser.vcf.model.VcfMetadata;
import org.pharmgkb.parser.vcf.model.VcfPosition;
import org.pharmgkb.parser.vcf.model.VcfSample;
import org.pharmgkb.pharmcat.ParseException;
import org.pharmgkb.pharmcat.VcfFile;
import org.pharmgkb.pharmcat.definition.DefinitionReader;
import org.pharmgkb.pharmcat.definition.model.VariantLocus;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;

import static org.pharmgkb.pharmcat.Constants.isLowestFunctionGene;


/**
 * This class reads a VCF file and pulls the alleles for positions of interest (i.e., is necessary to make a haplotype
 * call) for a single sample.
 *
 * @author Mark Woon
 */
public class VcfReader implements VcfLineParser {
  public static final String MSG_AD_FORMAT_MISSING = "AD format is not defined.  Assuming AD field is valid.";
  public static final Pattern GT_DELIMITER = Pattern.compile("[|/]");
  private static final Logger sf_logger = LoggerFactory.getLogger(MethodHandles.lookup().lookupClass());
  private static final Set<String> sf_haploidChromosomes = ImmutableSet.of("chrY", "chrM");
  private static final Pattern sf_allelePattern = Pattern.compile("^[AaCcGgTt]+$");
  private static final String sf_filterCodeRef = "PCATxREF";
  private static final String sf_filterCodeAlt = "PCATxALT";
  private static final String sf_filterCodeIndel = "PCATxINDEL";
  private static final String sf_filterCodeConflict = "PCATxCONFLICT";
  private static final String sf_filterCodeDuplicate = "PCATxDUPLICATE";
  private final @Nullable ImmutableMap<String, VariantLocus> m_locationsOfInterest;
  private final @Nullable ImmutableMap<String, String> m_locationsByGene;
  private final boolean m_findCombinations;
  private @Nullable String m_sampleId;
  private int m_sampleIdx = -1;
  private @Nullable VcfMetadata m_vcfMetadata;
  private boolean m_adFormatDefined;
  private boolean m_useAdFormat = true;
  private @Nullable String m_genomeBuild;
  // <chr:position, allele>
  private final SortedMap<String, SampleAllele> m_alleleMap = new TreeMap<>(ChromosomePositionComparator.getComparator());
  // <chr:position, warning>
  private final SortedSetMultimap<String, String> m_warnings = TreeMultimap.create();
  private final Set<String> m_discardedPositions = new HashSet<>();
  // <chr:position, GT>
  private final SortedMap<String, String> m_unsupportedGenotypes = new TreeMap<>(ChromosomePositionComparator.getComparator());
  private final Set<String> m_uncombinedPositions = new HashSet<>();
  // <chr:position, description>
  private final SortedMap<String, String> m_conflictingRecords = new TreeMap<>(ChromosomePositionComparator.getComparator());
  // <chr:position, the first record for the position that has a genotype>
  private final Map<String, CalledRecord> m_calledRecords = new HashMap<>();

  /**
   * A record's REF and ALT (e.g. {@code C>T}), the sample's genotype in it, and whether it is for SNPs (see
   * {@link #isSnpRecord(VcfPosition)}).
   */
  private record CalledRecord(String alleles, String gt, @Nullable Boolean isSnp) {
  }


  /**
   * Constructor.
   * Reads in a VCF file and pulls the sample's alleles at positions of interest.
   *
   * @throws ParseException if there are no samples in the VCF file
   */
  public VcfReader(DefinitionReader definitionReader, BufferedReader vcfReader, @Nullable String sampleId,
      boolean findCombinations) throws IOException, ParseException {
    m_locationsOfInterest = definitionReader.getLocationsOfInterest();
    m_locationsByGene = definitionReader.getLocationsByGene();
    m_sampleId = sampleId;
    m_findCombinations = findCombinations;
    read(vcfReader);
  }


  /**
   * Constructor.  Primarily used for testing.
   * This will read in the VCF file and pull the (first) sample's alleles at positions of interest.
   *
   * @throws ParseException if there are no samples in the VCF file
   */
  public VcfReader(DefinitionReader definitionReader, Path vcfFile) throws IOException {
    m_locationsOfInterest = definitionReader.getLocationsOfInterest();
    m_locationsByGene = definitionReader.getLocationsByGene();
    m_sampleId = null;
    m_findCombinations = false;
    read(vcfFile);
  }

  /**
   * Constructor.  Primarily for testing.
   * This will read in the VCF file and pull the (first) sample's alleles at <em>ALL</em> positions.
   *
   * @throws ParseException if there are no samples in the VCF file
   */
  VcfReader(Path vcfFile) throws IOException {
    this(vcfFile, null);
  }

  /**
   * Constructor.  Primarily for testing.
   * This will read in the VCF file and pull the sample's alleles at <em>ALL</em> positions.
   *
   * @throws ParseException if there are no samples in the VCF file
   */
  VcfReader(Path vcfFile, @Nullable String sampleId) throws IOException {
    m_locationsOfInterest = null;
    m_locationsByGene = null;
    m_sampleId = sampleId;
    m_findCombinations = false;
    read(vcfFile);
  }


  /**
   * Gets the Sample ID the alleles are for.
   * This is either specified when the reader is constructed or will be the first sample in the VCF file.
   */
  public String getSampleId() {
    if (m_sampleId == null) {
      throw new IllegalStateException("No Sample ID specified - must read() before Sample ID is available");
    }
    // this should never be null after read() is called
    return m_sampleId;
  }


  public @Nullable VcfMetadata getVcfMetadata() {
    return m_vcfMetadata;
  }


  /**
   * Gets the genome build the VCF file is using.
   * This is pulled from the VCF contig assembly metadata.
   */
  public @Nullable String getGenomeBuild() {
    return m_genomeBuild;
  }


  /**
   * Gets sample data.
   *
   * @return map of {@code <chr:position, SampleAllele>}
   */
  public SortedMap<String, SampleAllele> getAlleleMap() {
    return m_alleleMap;
  }


  /**
   * Gets genotypes that cannot be interpreted but have a variant allele (e.g. {@code 0/1/1}).
   * A gene with one of these cannot be called.
   *
   * @return map of {@code <chr:position, GT>}
   */
  public SortedMap<String, String> getUnsupportedGenotypes() {
    return m_unsupportedGenotypes;
  }


  /**
   * Checks if the unsupported genotype at {@code chrPos} (see {@link #getUnsupportedGenotypes()}) is from records that
   * the PharmCAT VCF Preprocessor could not combine.
   */
  public boolean isFromUncombinedRecords(String chrPos) {
    return m_uncombinedPositions.contains(chrPos);
  }


  /**
   * Gets positions with records that cannot be combined (only the PharmCAT VCF Preprocessor combines records for a
   * position): a record given more than once with genotypes that are not the same, or records for different ALT
   * alleles that each have a genotype.  A gene with one of these cannot be called.
   *
   * @return map of {@code <chr:position, description>}
   */
  public SortedMap<String, String> getConflictingRecords() {
    return m_conflictingRecords;
  }


  /**
   * Gets warnings from reading data, keyed to chromosomal position.
   */
  public SortedSetMultimap<String, String> getWarnings() {
    return m_warnings;
  }


  /**
   * Reads the VCF file.
   *
   * @throws ParseException if there are no samples in the VCF file
   */
  private void read(Path vcfFile) throws IOException, ParseException {
    Preconditions.checkNotNull(vcfFile);
    Preconditions.checkArgument(VcfFile.isVcfFile(vcfFile), "%s is not a VCF file", vcfFile);

    try (BufferedReader reader = openVcfFile(vcfFile)) {
      read(reader);
    }
  }

  /**
   * Read VCF data via reader.
   *
   * @throws ParseException if there are no samples in the VCF file
   */
  private void read(BufferedReader reader) throws IOException, ParseException {
    // read VCF
    try (VcfParser vcfParser = new VcfParser.Builder()
        .fromReader(reader)
        .parseWith(this)
        .build()) {
      m_vcfMetadata = vcfParser.parseMetadata();
      FormatMetadata adFormat = m_vcfMetadata.getFormats().get("AD");
      if (adFormat != null) {
        m_adFormatDefined = true;
        String number = adFormat.getPropertiesRaw().get("Number");
        if (!"R".equals(number)) {
          m_useAdFormat = false;
          if (!".".equals(number)) {
            addWarning("VCF", "INFO header for AD has unexpected number (" + number +
                "). Expecting 'R'. Treating number as '.' and ignoring AD field.");
          }
        }
      }
      if (m_sampleId != null) {
        for (int x = 0; x < m_vcfMetadata.getNumSamples(); x += 1) {
          if (m_sampleId.equals(m_vcfMetadata.getSampleName(x))) {
            m_sampleIdx = x;
            break;
          }
        }
        if (m_sampleIdx == -1) {
          throw new IllegalStateException("Cannot find sample '" + m_sampleId + "'");
        }
      } else {
        m_sampleId = m_vcfMetadata.getSampleName(0);
        m_sampleIdx = 0;
      }
      for (ContigMetadata cm : m_vcfMetadata.getContigs().values()) {
        if (cm.getAssembly() != null) {
          if (m_genomeBuild == null) {
            m_genomeBuild = cm.getAssembly();
          } else if (!m_genomeBuild.equals(cm.getAssembly())) {
            throw new IllegalStateException("VCF file uses different assemblies (" + m_genomeBuild + " vs " +
                cm.getAssembly() + " for contig)");
          }
        }
      }
      vcfParser.parse();
    }
    resolveChrXPloidy();
  }

  /**
   * chrX is only diploid if every genotype (of a gene) has two alleles.
   * Single alleles are then handled the same way as on any other diploid chromosome.
   * <p>
   * If every genotype is a bare single allele (e.g. {@code 0}) it is haploid, and if there is a mix the gene will not
   * be called (see {@link MatchData#hasMixedPloidy()}), so nothing is done for either.
   */
  private void resolveChrXPloidy() {
    Map<String, List<String>> chrPosByGene = new HashMap<>();
    for (String chrPos : m_alleleMap.keySet()) {
      if (m_alleleMap.get(chrPos).getChromosome().equals("chrX")) {
        String gene = m_locationsByGene == null ? null : m_locationsByGene.get(chrPos);
        chrPosByGene.computeIfAbsent(gene == null ? "" : gene, g -> new ArrayList<>())
            .add(chrPos);
      }
    }
    for (List<String> chrPositions : chrPosByGene.values()) {
      if (chrPositions.stream().anyMatch(cp -> m_alleleMap.get(cp).isHaploidGt())) {
        continue;
      }
      for (String chrPos : chrPositions) {
        String gt = m_alleleMap.get(chrPos).getGt();
        List<String> gtNonMissing = Arrays.stream(GT_DELIMITER.split(gt))
            .filter(g -> !g.equals("."))
            .toList();
        if (gtNonMissing.size() != 1) {
          continue;
        }
        if (gtNonMissing.get(0).equals("0")) {
          warnSingleReference(chrPos, gt);
          m_alleleMap.remove(chrPos);
          m_discardedPositions.add(chrPos);
        } else {
          warnSingleAllele(chrPos, gt);
        }
      }
    }
  }

  private void warnSingleReference(String chrPos, String gt) {
    // treating "./0" or "0/." like any other missing position
    addWarning(chrPos, "Ignoring: only a single genotype found (GT=" + gt +
        ").  Since it's reference, treating this as a missing position.");
  }

  private void warnHaploid(String chrPos, String gt) {
    addWarning(chrPos, "Only 1 allele found (GT=" + gt + getGeneForWarning(chrPos) +
        "), expecting 2. Treating the other allele as missing (like " + gt + "|.).");
  }

  private void warnSingleAllele(String chrPos, String gt) {
    addWarning(chrPos, "1 genotype found (GT=" + gt + getGeneForWarning(chrPos) + "), expecting 2.");
  }


  private void addWarning(String chrPos, String msg) {
    addWarning(chrPos, msg, msg);
  }

  private void addWarning(String chrPos, String reportMsg, String clMsg) {
    // saved to report
    m_warnings.put(chrPos, reportMsg);
    // prints to the command line
    sf_logger.warn(clMsg);
  }


  /**
   * Parses a single line from VCF.
   *
   * @throws ParseException if there are no samples in the VCF file
   */
  @Override
  public void parseLine(VcfMetadata metadata, VcfPosition position, List<VcfSample> sampleData) throws ParseException {

    if (sampleData.isEmpty()) {
      throw new ParseException("VCF does not contain sample data");
    }

    final String chrPos = position.getChromosome() + ":" + position.getPosition();
    // only care about locations of interest
    VariantLocus varLoc = null;
    if (m_locationsOfInterest != null) {
      varLoc = m_locationsOfInterest.get(chrPos);
      if (varLoc == null) {
        sf_logger.warn("Ignoring {}", chrPos);
        return;
      }
    }

    SampleAllele existing = m_alleleMap.get(chrPos);
    // a partial reference genotype on chrX is never used (see resolveChrXPloidy), so it's not a valid entry
    boolean replacesPartialReference = existing != null && isChrXPartialReference(existing);
    boolean hasValidEntry = existing != null && !replacesPartialReference;
    // The preprocessor will split out PGx variants and non-PGx variants into 2 separate lines and add a filter code
    // on the second entry.
    boolean isNonPgxRecord = position.getFilters().contains(sf_filterCodeRef) ||
        position.getFilters().contains(sf_filterCodeAlt) ||
        position.getFilters().contains(sf_filterCodeIndel);
    // a record with the expected REF is checked against the other records for the position (see checkRepeatedRecord)
    boolean isForPosition = !isNonPgxRecord && (varLoc == null || position.getRef().equals(varLoc.getRef()));
    if (hasValidEntry && !isForPosition) {
      // Don't bother printing warning for the preprocessor's non-PGx record.
      if (!isNonPgxRecord) {
        addWarning(chrPos, "Duplicate entry found in VCF; first valid entry trumps others.",
            "Duplicate entry: first valid position wins");
      }
      return;
    }

    if (varLoc != null) {
      if (!position.getRef().equals(varLoc.getRef())) {
        addWarning(chrPos, "Discarded genotype at this position because REF in VCF (" + position.getRef() +
            ") does not match expected reference (" + varLoc.getRef() + ")");
        m_discardedPositions.add(chrPos);
        return;
      } else if (position.getFilters().contains(sf_filterCodeRef)) {
        addWarning(chrPos, "PharmCAT preprocessor detected REF mismatch (filter " + sf_filterCodeRef +
            ") but this does not match current data.  Was the VCF preprocessed with a different version of PharmCAT?");
      }
    } else {
      // for some reason we don't have locations of interest, so pass on warnings from preprocessor
      if (position.getFilters().contains(sf_filterCodeRef)) {
        addWarning(chrPos, "Discarded genotype at this position because REF in VCF (" + position.getRef() +
            ") does not match expected reference");
        m_discardedPositions.add(chrPos);
        return;
      }
      if (position.getFilters().contains(sf_filterCodeAlt)) {
        addWarning(chrPos, "The genetic variation at this position does not match what is in the allele definition");
      }
      if (position.getFilters().contains(sf_filterCodeIndel)) {
        addWarning(chrPos, "Genotype at this position uses unexpected format for INDEL");
      }
    }

    if (position.getFilters().contains(sf_filterCodeDuplicate)) {
      addWarning(chrPos, "PharmCAT preprocessor found a record for this position more than once in the VCF (filter " +
          sf_filterCodeDuplicate + ").  A sample with the same genotype in each of them is not affected.");
    }

    String gt = sampleData.get(m_sampleIdx).getProperty("GT");
    if (isForPosition && !checkRepeatedRecord(chrPos, position, gt, hasValidEntry)) {
      return;
    }
    if (gt == null) {
      addWarning(chrPos, "Ignoring: no genotype");
      m_discardedPositions.add(chrPos);
      return;
    }
    String[] gtArray = GT_DELIMITER.split(gt);
    List<Integer> gtNonMissing = Arrays.stream(gtArray)
        .filter(g -> !g.equals("."))
        .map(Integer::parseInt)
        .toList();
    if (gtNonMissing.isEmpty()) {
      addWarning(chrPos, "Ignoring: no call (" + gt + ")");
      m_discardedPositions.add(chrPos);
      return;
    }

    if (gtArray.length > 2) {
      String msg = gtArray.length + " genotypes found (GT=" + gt + getGeneForWarning(chrPos) +
          "), only 1 or 2 are supported.";
      if (gtNonMissing.stream().allMatch(g -> g == 0)) {
        addWarning(chrPos, "Ignoring: " + msg + "  Since it's reference, treating this as a missing position.");
      } else {
        if (position.getFilters().contains(sf_filterCodeConflict)) {
          addWarning(chrPos, "PharmCAT preprocessor could not combine the records for this position (filter " +
              sf_filterCodeConflict + "): the sample's genotypes in them contradict each other (GT=" + gt +
              getGeneForWarning(chrPos) + ").  Its gene will not be called.");
          m_uncombinedPositions.add(chrPos);
        } else {
          addWarning(chrPos, msg + "  Its gene will not be called.");
          m_uncombinedPositions.remove(chrPos);
        }
        m_unsupportedGenotypes.put(chrPos, gt);
      }
      m_discardedPositions.add(chrPos);
      return;
    }

    if (sf_haploidChromosomes.contains(position.getChromosome())) {
      // expect a single allele
      if (gtNonMissing.size() > 1) {
        addWarning(chrPos, gtNonMissing.size() + " genotypes found (GT=" + gt + getGeneForWarning(chrPos) +
            ") for haploid chromosome. Will only use first non-missing genotype.");
      }
    } else {
      // diploid chromosome
      if (gtNonMissing.size() == 1) {
        if (!position.getChromosome().equals("chrX")) {
          // A lone reference allele (0, 0/. or ./0) is not kept the way a lone variant (1) is, even for the
          // lowest-function genes.  With its partner unknown it says no more than a missing position does; keeping it
          // would add an unknown allele to the call (Reference/g.97450058?) without changing the result, and a gene
          // with nothing but lone reference alleles would be called as reference from half of the data.
          if (gtNonMissing.get(0) == 0) {
            warnSingleReference(chrPos, gt);
            m_discardedPositions.add(chrPos);
            return;
          }
          if (gtArray.length == 1) {
            warnHaploid(chrPos, gt);
          } else {
            warnSingleAllele(chrPos, gt);
          }
        }
      }
    }

    Set<String> undocumentedVariations = new HashSet<>();
    Set<Integer> gtUnique = new HashSet<>(gtNonMissing);
    if (varLoc != null) {
      // strip out structural alts (e.g. <*>)
      List<String> altBases = position.getAltBases().stream()
          .filter(a -> !a.startsWith("<"))
          .toList();
      boolean expectMultiBase = varLoc.getAlts().stream().anyMatch(a -> a.length() > 1);
      boolean hasMultiBase = altBases.stream().anyMatch(a -> a.length() > 1);
      if (expectMultiBase && !hasMultiBase) {
        if (altBases.isEmpty()) {
          addWarning(chrPos, "Genotype at this position has no ALT allele and an indel or repeat is expected. " +
              "PharmCAT cannot validate this position");
        } else {
          addWarning(chrPos, "Genotype at this position has SNP" +
              (position.getAltBases().size() > 1 ? "s" : "") + " (" +
              String.join("/", position.getAltBases()) + ") but PharmCAT expects indel or repeat (" +
              String.join("/", varLoc.getAlts()) + ")");
        }
      } else {
        for (int x = 0; x < altBases.size(); x += 1) {
          if (gtUnique.contains(x + 1)) {
            String alt = altBases.get(x);
            if (!varLoc.getAlts().contains(alt)) {
              undocumentedVariations.add(alt);
            }
          }
        }
        if (!undocumentedVariations.isEmpty()) {
          StringBuilder msgBuilder = new StringBuilder()
              .append("The genetic variation at this position does not match what is in the allele definition " +
                  "(expected ")
              .append(String.join("/", varLoc.getAlts()))
              .append(", found ")
              .append(String.join("/", undocumentedVariations))
              .append(" in VCF)");
          if (treatUndocumentedAsReference(chrPos)) {
            msgBuilder.append(".  Undocumented variations will be replaced with reference.");
          }
          addWarning(chrPos, msgBuilder.toString());
        } else if (position.getFilters().contains(sf_filterCodeAlt) && sampleData.size() == 1) {
          addWarning(chrPos, "PharmCAT preprocessor detected ALT mismatch (filter " + sf_filterCodeAlt +
              ") but this does not match current data (expected " + String.join("/", varLoc.getAlts()) +
              " and got " + String.join("/", position.getAltBases()) +
              ").  Was the VCF preprocessed with a different version of PharmCAT?");
        }
      }
    }

    if (sampleData.size() > 1 && m_sampleId == null) {
      // only warn once
      if (m_alleleMap.isEmpty()) {
        addWarning(chrPos, "Multiple samples found, only using first entry.");
      }
    }

    // normalize alleles to use the same syntax as haplotype definition
    List<String> alleles = new ArrayList<>();
    if (position.getAltBases().isEmpty()) {
      String gt1 = position.getAllele(0);
      if (!validateAlleles(chrPos, gt1, null, false)) {
        m_discardedPositions.add(chrPos);
        return;
      }

      String[] g = normalizeAlleles(gt1, null);
      alleles.add(g[0]);

    } else {
      String gt1 = position.getAllele(0);
      for (int x = 1; x <= position.getAltBases().size(); x += 1) {
        String gt2 = position.getAllele(x);
        boolean isSelected = gtNonMissing.contains(x);
        if (!validateAlleles(chrPos, gt1, gt2, isSelected)) {
          m_discardedPositions.add(chrPos);
          return;
        }

        String[] g = normalizeAlleles(gt1, gt2);
        String g1 = g[0];
        String g2 = g[1];
        if (alleles.isEmpty()) {
          alleles.add(g1);
          alleles.add(g2);
        } else {
          if (!alleles.get(0).equals(g1)) {
            throw new IllegalArgumentException("Getting different reference allele for " + chrPos);
          }
          alleles.add(g2);
        }
      }
    }


    if (m_useAdFormat) {
      // reference: https://gatk.broadinstitute.org/hc/en-us/articles/360035531692-VCF-Variant-Call-Format
      String allelicDepth = sampleData.get(m_sampleIdx).getProperty("AD");
      if (allelicDepth != null) {
        if (!m_adFormatDefined) {
          addWarning("VCF", MSG_AD_FORMAT_MISSING);
        }
        if (!".".equals(allelicDepth)) {
          // try to catch reference overlap style VCF where
          // VCF always specifies heterozygous GT and uses AD field to determine actual alleles
          // see https://github.com/PharmGKB/PharmCAT/issues/90 for details
          try {
            List<Integer> depths = Arrays.stream(allelicDepth.split(","))
                .filter(a -> !a.equals("."))
                .map(Integer::parseInt)
                .toList();
            Map<Integer, Integer> genotype = new HashMap<>();
            gtNonMissing.forEach(g -> genotype.merge(g, 1, Integer::sum));
            // GT is het, but AD is not (only one side has any reads)
            if (genotype.size() != 1 && depths.stream().filter(d -> d > 0).count() == 1) {
              addWarning(chrPos, "Discarding genotype at this position because GT field indicates heterozygous (" +
                  gt + ") but AD field indicates homozygous (" + allelicDepth + ")");
              m_discardedPositions.add(chrPos);
              return;
            }
          } catch (NumberFormatException ex) {
            addWarning(chrPos, "Invalid allelic depth (AD) field: " + allelicDepth);
          }
        }
      }
    }

    for (int alleleIdx : gtNonMissing) {
      if (alleleIdx >= alleles.size()) {
        throw new VcfFormatException("Invalid GT allele value (" + alleleIdx + ") for " + chrPos +
            " (only " + (alleles.size() - 1) + " ALT allele" + (alleles.size() > 1 ? "s" : "") + " specified)");
      }
    }

    String a1 = null;
    if (!gtArray[0].equals(".")) {
      a1 = alleles.get(Integer.parseInt(gtArray[0]));
    }
    String a2 = null;
    if (!sf_haploidChromosomes.contains(position.getChromosome()) || a1 == null) {
      if (gtArray.length > 1 && !gtArray[1].equals(".")) {
        a2 = alleles.get(Integer.parseInt(gtArray[1]));
      }
    }

    // genotype divided by "|" if phased and "/" if unphased
    boolean isPhased = true;
    boolean isEffectivelyPhased = true;
    Integer phaseSet = null;
    if (gt.contains("/")) {
      isPhased = false;
      if (gtUnique.size() > 1) {
        // we'll also treat homozygous as phased
        isEffectivelyPhased = false;
       }
    } else {
      String p = sampleData.get(m_sampleIdx).getProperty("PS");
      if (p != null && !p.equals(".")) {
        phaseSet = Integer.valueOf(p);
        if (gtUnique.size() > 1) {
          isEffectivelyPhased = false;
        }
      }
    }

    List<String> vcfAlleles = new ArrayList<>();
    vcfAlleles.add(position.getRef());
    vcfAlleles.addAll(position.getAltBases());

    boolean treatUndocumentedAsReference = m_locationsByGene != null && treatUndocumentedAsReference(chrPos);
    SampleAllele sampleAllele = new SampleAllele(position.getChromosome(), position.getPosition(), a1, a2, isPhased,
        isEffectivelyPhased, phaseSet, vcfAlleles, gt, undocumentedVariations, treatUndocumentedAsReference);
    if (replacesPartialReference) {
      warnSingleReference(chrPos, m_alleleMap.get(chrPos).getGt());
    }
    m_alleleMap.put(chrPos, sampleAllele);
    if (m_discardedPositions.contains(chrPos) || replacesPartialReference) {
      addWarning(chrPos, "Duplicate entry found in VCF; this entry trumps previous invalid entry.",
          "Duplicate entry: first valid position wins");
    }
  }

  /**
   * Checks a record against the first record for its position that has a genotype, the same way the PharmCAT VCF
   * Preprocessor combines them:
   * <ul>
   *   <li>A record given more than once (same REF and ALT) is used once if the genotypes are the same: they have the
   *   same alleles, and if both are phased, in the same order.  If the first copy was discarded for something other
   *   than its genotype (e.g. the AD check), a later copy is read; the preprocessor keeps the first.  If the
   *   genotypes are not the same, the gene is not called if either has an ALT allele, and the position is missing if
   *   not.</li>
   *   <li>Records for different ALT alleles can only be combined by the preprocessor, so the gene is not called.
   *   This is only for records of the same type: bcftools does not join a SNP record with an INDEL record, so the
   *   preprocessor's output can have both, and the first one is used.</li>
   *   <li>A record without a genotype (e.g. {@code ./.}) has no say.</li>
   * </ul>
   *
   * @param hasValidEntry true if a valid entry for this position has been read
   * @return true if this record is to be read, false if it has been dealt with
   */
  private boolean checkRepeatedRecord(String chrPos, VcfPosition position, @Nullable String gt,
      boolean hasValidEntry) {
    if (gt == null || Arrays.stream(GT_DELIMITER.split(gt)).allMatch(a -> a.equals("."))) {
      if (hasValidEntry) {
        addWarning(chrPos, "Duplicate entry found in VCF; first valid entry trumps others.",
            "Duplicate entry: first valid position wins");
        return false;
      }
      return true;
    }

    String alleles = position.getRef() + ">" +
        (position.getAltBases().isEmpty() ? "." : String.join(",", position.getAltBases()));
    Boolean isSnp = isSnpRecord(position);
    CalledRecord first = m_calledRecords.get(chrPos);
    if (first == null) {
      if (hasValidEntry) {
        // the valid entry is the preprocessor's non-PGx record
        addWarning(chrPos, "Duplicate entry found in VCF; first valid entry trumps others.",
            "Duplicate entry: first valid position wins");
        return false;
      }
      m_calledRecords.put(chrPos, new CalledRecord(alleles, gt, isSnp));
      return true;
    }

    if (m_conflictingRecords.containsKey(chrPos)) {
      addWarning(chrPos, "Duplicate entry found in VCF (" + alleles + ", GT=" + gt + ").");
      return false;
    }
    if (!first.alleles().equals(alleles) && (first.isSnp() == null || !first.isSnp().equals(isSnp))) {
      // not records that the preprocessor joins
      if (hasValidEntry) {
        addWarning(chrPos, "Duplicate entry found in VCF; first valid entry trumps others.",
            "Duplicate entry: first valid position wins");
        return false;
      }
      return true;
    }
    if (!first.alleles().equals(alleles)) {
      m_conflictingRecords.put(chrPos, chrPos + " has records for different ALT alleles (" + first.alleles() +
          " with GT=" + first.gt() + ", " + alleles + " with GT=" + gt +
          "), which only the PharmCAT VCF Preprocessor can combine");
      m_alleleMap.remove(chrPos);
      addWarning(chrPos, "Another entry found in VCF for different ALT alleles (" + alleles + ", GT=" + gt +
          ", first entry is " + first.alleles() + ", GT=" + first.gt() + getGeneForWarning(chrPos) +
          ").  Only the PharmCAT VCF Preprocessor can combine them, so its gene will not be called.");
      return false;
    }
    if (isSameGenotype(first.gt(), gt)) {
      if (!hasValidEntry) {
        // the first copy was discarded (e.g. by the AD check), so this one is read
        return true;
      }
      addWarning(chrPos, "Duplicate entry found in VCF with the same genotype (GT=" + gt + "); using it once.");
      return false;
    }
    m_alleleMap.remove(chrPos);
    String msg = "Duplicate entry found in VCF with a different genotype (GT=" + gt + ", first entry has GT=" +
        first.gt() + getGeneForWarning(chrPos) + ").";
    if (hasAltAllele(first.gt()) || hasAltAllele(gt)) {
      m_conflictingRecords.put(chrPos, chrPos + " is in the VCF more than once (" + alleles +
          ") with genotypes that are not the same (GT=" + first.gt() + " and GT=" + gt + ")");
      addWarning(chrPos, msg + "  Its gene will not be called.");
    } else {
      addWarning(chrPos, msg + "  Since neither has an ALT allele, treating this as a missing position.");
    }
    return false;
  }

  /**
   * Checks if two genotypes are the same: they have the same alleles, and if both are phased, in the same order.
   */
  private static boolean isSameGenotype(String gt1, String gt2) {
    if (gt1.equals(gt2)) {
      return true;
    }
    if (gt1.contains("|") && gt2.contains("|")) {
      return false;
    }
    return Arrays.stream(GT_DELIMITER.split(gt1)).sorted().toList()
        .equals(Arrays.stream(GT_DELIMITER.split(gt2)).sorted().toList());
  }

  private static boolean hasAltAllele(String gt) {
    return Arrays.stream(GT_DELIMITER.split(gt)).anyMatch(a -> !a.equals("0") && !a.equals("."));
  }

  /**
   * Checks if a record is for SNPs (every ALT allele is as long as REF) or for INDELs.
   *
   * @return null if the record has no ALT allele apart from symbolic ones (e.g. {@code <*>})
   */
  private static @Nullable Boolean isSnpRecord(VcfPosition position) {
    List<String> alts = position.getAltBases().stream()
        .filter(a -> !a.startsWith("<") && !a.equals("*"))
        .toList();
    if (alts.isEmpty()) {
      return null;
    }
    return alts.stream().allMatch(a -> a.length() == position.getRef().length());
  }

  /**
   * Checks if this is a partial genotype on chrX with a reference allele (e.g. {@code ./0}).
   * It is either discarded as a missing position or belongs to a gene that will not be called (see
   * {@link #resolveChrXPloidy()}).
   */
  private static boolean isChrXPartialReference(SampleAllele sampleAllele) {
    if (!sampleAllele.getChromosome().equals("chrX") || sampleAllele.isHaploidGt()) {
      return false;
    }
    List<String> gtNonMissing = Arrays.stream(GT_DELIMITER.split(sampleAllele.getGt()))
        .filter(g -> !g.equals("."))
        .toList();
    return gtNonMissing.size() == 1 && gtNonMissing.get(0).equals("0");
  }

  /**
   * Checks if a chromosome can legitimately have a single copy (and so a haploid GT).
   */
  public static boolean canBeHaploid(String chromosome) {
    return chromosome.equals("chrX") || sf_haploidChromosomes.contains(chromosome);
  }

  /**
   * Gets gene {@code chrPos} is in surrounded by parentheses for use in warnings.
   * <p>
   * Example: {@code " (TPMT)"}
   */
  private String getGeneForWarning(String chrPos) {
    if (m_locationsByGene == null) {
      return "";
    }
    return ", for " + m_locationsByGene.get(chrPos);
  }

  private boolean treatUndocumentedAsReference(String chrPos) {
    if (m_locationsByGene == null) {
      return false;
    }
    String gene = m_locationsByGene.get(chrPos);
    if (gene != null && NamedAlleleMatcher.TREAT_UNDOCUMENTED_VARIATIONS_AS_REFERENCE.contains(gene)) {
      if (isLowestFunctionGene(gene)) {
        // lowest-function genes ignore find-combinations mode
        return true;
      }
      // if finding combinations, don't treat as reference so that the exact change is reflected
      return !m_findCombinations;
    }
    return false;
  }


  /**
   * Normalize alleles from VCF to match syntax from allele definitions.
   */
  private String[] normalizeAlleles(String refAllele, @Nullable String varAllele) {
    Preconditions.checkNotNull(refAllele);

    refAllele = refAllele.toUpperCase();

    if (varAllele != null) {
      varAllele = varAllele.toUpperCase();
      return new String[] { refAllele, varAllele };
    } else {
      return new String[] { refAllele };
    }
  }


  /**
   * Validate GT input per VCF 4.2 specification.
   */
  private boolean validateAlleles(String chrPos, String gt1, @Nullable String gt2, boolean isG2Selected) {

    boolean isValid = true;
    if (gt1.startsWith("<")) {
      addWarning(chrPos, "Discarded genotype at this position because REF uses structural variation '" + gt1 + "'");
      isValid = false;
    } else if (gt1.toUpperCase().contains("N")) {
      addWarning(chrPos, "Discarded genotype at this position because REF uses ambiguous allele in '" + gt1 + "'");
      isValid = false;
    } else if (!sf_allelePattern.matcher(gt1).matches()) {
      addWarning(chrPos, "Discarded genotype at this position because REF uses unknown base in '" + gt1 + "'");
      isValid = false;
    }

    if (gt2 != null) {
      String prefix = isG2Selected ? "Discarded genotype at this position because " : "";
      if (gt2.startsWith("<")) {
        if (isG2Selected) {
          isValid = false;
        }
        addWarning(chrPos, prefix + "ALT uses structural variation '" + gt2 + "'");
      } else if (gt2.toUpperCase().contains("N")) {
        if (isG2Selected) {
          isValid = false;
        }
        addWarning(chrPos, prefix + "ALT uses ambiguous allele in '" + gt2 + "'");

      } else if (gt2.contains("*")) {
        if (isG2Selected) {
          isValid = false;
        }
        addWarning(chrPos, prefix + "ALT uses missing allele in '" + gt2 + "'");
      } else if (!sf_allelePattern.matcher(gt2).matches()) {
        if (isG2Selected) {
          isValid = false;
        }
        addWarning(chrPos, prefix + "ALT uses unknown base in '" + gt2 + "'");
      }
    }

    return isValid;
  }


  static BufferedReader openVcfFile(Path vcfFile) throws  IOException {
    String filename = vcfFile.toString();
    if (filename.endsWith(".vcf.bgz") || filename.endsWith(".vcf.gz")) {
      return new BufferedReader(new InputStreamReader(new GZIPInputStream(Files.newInputStream(vcfFile))));
    }
    return Files.newBufferedReader(vcfFile);
  }
}
