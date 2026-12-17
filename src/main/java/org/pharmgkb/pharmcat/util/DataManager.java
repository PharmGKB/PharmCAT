package org.pharmgkb.pharmcat.util;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.Writer;
import java.lang.invoke.MethodHandles;
import java.net.MalformedURLException;
import java.net.URL;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Collection;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.Set;
import java.util.SortedMap;
import java.util.SortedSet;
import java.util.TreeMap;
import java.util.TreeSet;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import java.util.stream.Stream;
import org.apache.commons.io.FileUtils;
import org.jspecify.annotations.Nullable;
import org.pharmgkb.common.util.AnsiConsole;
import org.pharmgkb.common.util.CliHelper;
import org.pharmgkb.common.util.PathUtils;
import org.pharmgkb.pharmcat.definition.DefinitionReader;
import org.pharmgkb.pharmcat.definition.model.DefinitionExemption;
import org.pharmgkb.pharmcat.definition.model.DefinitionFile;
import org.pharmgkb.pharmcat.definition.model.InternalWrapper;
import org.pharmgkb.pharmcat.definition.model.NamedAllele;
import org.pharmgkb.pharmcat.definition.model.VariantLocus;
import org.pharmgkb.pharmcat.phenotype.PhenotypeMap;
import org.pharmgkb.pharmcat.phenotype.model.GenePhenotype;
import org.pharmgkb.pharmcat.reporter.MessageHelper;
import org.pharmgkb.pharmcat.reporter.PgkbGuidelineCollection;
import org.pharmgkb.pharmcat.reporter.model.DataSource;
import org.pharmgkb.pharmcat.reporter.model.MessageAnnotation;
import org.pharmgkb.pharmcat.reporter.model.PrescribingGuidanceSource;
import org.pharmgkb.pharmcat.reporter.model.pgkb.DosingGuideline;
import org.pharmgkb.pharmcat.reporter.model.pgkb.GuidelinePackage;


/**
 * This class manages external resources (e.g. allele definition files, dosing guideline annotations).
 *
 * @author Mark Woon
 */
public class DataManager {
  public static final Path DEFAULT_DEFINITION_DIR = PathUtils.getPathToResource("org/pharmgkb/pharmcat/definition/alleles");
  public static final String EXEMPTIONS_JSON_FILE_NAME = "exemptions.json";
  public static final Path DEFAULT_EXEMPTIONS_FILE = DEFAULT_DEFINITION_DIR.resolve(EXEMPTIONS_JSON_FILE_NAME);
  public static final String POSITIONS_VCF = "pharmcat_positions.vcf";
  public static final String UNIALLELIC_POSITIONS_VCF = "pharmcat_positions.uniallelic.vcf";
  private static final String ALLELES_FILE_NAME = "allele_translations.json";
  private static final String PHENOYTPES_NAME = "phenotypes.json";
  private static final String sf_zipFileName = "pharmcat.zip";
  /** Matches a "+" (and any whitespace around it) that is followed by a star allele. */
  private static final Pattern sf_plusJoinPattern = Pattern.compile("(\\s*\\+\\s*)\\*");
  private static final String sf_googleSheetUrlFmt = "https://docs.google.com/spreadsheets/d/%s/export?format=tsv";

  private final DataSerializer m_dataSerializer = new DataSerializer();
  private final boolean m_verbose;


  private DataManager(boolean verbose) {
    m_verbose = verbose;
  }


  public static void main(String[] args) {

    try {
      CliHelper cliHelper = new CliHelper(MethodHandles.lookup().lookupClass())
          .addOption("dl", "download-dir", "directory to save downloaded files", false, "dl")
          .addOption("sdl", "skip-download", "skip download")
          .addOption("a", "alleles-dir", "directory to save generated allele definition files", false, "a")
          .addOption("sa", "skip-alleles", "skip alleles")
          .addOption("g", "guidelines-dir", "directory to save guidelines data to", false, "dir")
          .addOption("sg", "skip-drugs", "skip drugs")
          .addOption("m", "messages-dir", "directory to write messages to", false, "m")
          .addOption("sm", "skip-messages", "skip messages")
          .addOption("p", "phenotypes-dir", "directory to save phenotypes to", false, "p")
          .addOption("sp", "skip-phenotypes", "skip phenotype files")
          .addOption("doc", "documentation-dir", "directory to save documentation to", false, "dir")
          ;


      if (!cliHelper.parse(args)) {
        System.exit(1);
      }

      boolean skipDownload = cliHelper.hasOption("sdl");
      Path downloadDir;
      if (cliHelper.hasOption("dl")) {
        downloadDir = cliHelper.getValidDirectory("dl", true);
        System.out.println("Downloading to " + downloadDir);
      } else {
        if (skipDownload) {
          System.out.println("Cannot skip download without providing download directory containing necessary files");
          System.exit(1);
        }
        downloadDir = Files.createTempDirectory("pharmcat");
        downloadDir.toFile().deleteOnExit();
      }

      try {
        DataManager manager = new DataManager(cliHelper.isVerbose());

        if (!cliHelper.hasOption("sm")) {
          Path messagesTsv = downloadDir.resolve("messages.tsv");
          if (!skipDownload) {
            // download messages
            FileUtils.copyURLToFile(resolveSheetUrl("1MkWV6TlJTnw-KRNWeylyUJAUocCgupcJLlmV2fRdtcM", null),
                messagesTsv.toFile());
          }

          Path messageDir = cliHelper.getValidDirectory("m", true);
          Path messagesJson = messageDir.resolve(MessageHelper.MESSAGES_JSON_FILE_NAME);
          manager.transformMessages(messagesTsv, messagesJson);
        }

        boolean skipGuidelines = cliHelper.hasOption("sg");
        boolean skipPhenotypes = cliHelper.hasOption("sp");
        boolean skipAlleles = cliHelper.hasOption("sa");

        // this will download all the data for allele definitions, phenotypes, and drug guidelines
        if (!skipGuidelines || !skipPhenotypes || !skipAlleles) {
          Path zipFile = downloadDir.resolve(sf_zipFileName);
          if (!skipDownload) {
            System.out.println("Downloading data...");
            // download DPWG data
            FileUtils.copyURLToFile(
                new URL("https://s3.pgkb.org/data/" + sf_zipFileName),
                zipFile.toFile());
            ZipUtils.unzip(zipFile, downloadDir);
          }
          if (Files.exists(zipFile)) {
            ZipUtils.unzip(zipFile, downloadDir);
          } else {
            printWarning("Cannot find " + zipFile + " - will have to rely on unpacked content");
          }
        }

        // must get guidelines before alleles
        PgkbGuidelineCollection pgkbGuidelineCollection;
        if (!skipGuidelines) {
          Path drugsDir = cliHelper.getValidDirectory("g", true);
          Path updatedGuidancePath = manager.transformGuidelines(downloadDir, drugsDir);
          pgkbGuidelineCollection = new PgkbGuidelineCollection(updatedGuidancePath);
        } else {
          // if we're skipping new drug data, then use the default data
          pgkbGuidelineCollection = new PgkbGuidelineCollection();
        }

        PhenotypeMap phenotypeMap;
        if (!skipPhenotypes) {
          // transform phenotypes
          Path phenoDir = cliHelper.getValidDirectory("p", true);
          if (!phenoDir.getFileName().endsWith("phenotype")) {
            phenoDir = phenoDir.resolve("phenotype");
          }
          manager.transformPhenotypes(downloadDir, phenoDir);
          phenotypeMap = new PhenotypeMap(phenoDir);
        } else {
          // if we're skipping new phenotype data, then use the default data
          phenotypeMap = new PhenotypeMap();
        }

        DefinitionReader definitionReader;
        if (!skipAlleles) {
          Path allelesDir = cliHelper.getValidDirectory("a", true);

          Path exemptionsTsv = downloadDir.resolve("exemptions.tsv");
          Path unphasedPrioritiesTsv = downloadDir.resolve("unphasedPriorities.tsv");
          if (!skipDownload) {
            // download exemptions
            FileUtils.copyURLToFile(resolveSheetUrl("1xHvvXQIMv3xbqNhuN7zG6WP4DB7lpQDmLvz18w-u_lk", null),
                exemptionsTsv.toFile());
            FileUtils.copyURLToFile(resolveSheetUrl("1xHvvXQIMv3xbqNhuN7zG6WP4DB7lpQDmLvz18w-u_lk", "21299471"),
                unphasedPrioritiesTsv.toFile());
          }
          // transform exemptions
          Path exemptionsJson = allelesDir.resolve(EXEMPTIONS_JSON_FILE_NAME);
          Map<String, DefinitionExemption> exemptionsMap = manager.transformExemptions(exemptionsTsv,
              unphasedPrioritiesTsv, exemptionsJson);

          // transform allele definitions
          definitionReader = manager.transformAlleleDefinitions(downloadDir, allelesDir, exemptionsMap);

          // update exemptions with AMP1 positions
          updateAmp1Positions(definitionReader, exemptionsMap, exemptionsJson);

        } else {
          // if we're skipping new gene data, then use the default data
          definitionReader = DefinitionReader.defaultReader();
        }

        List<String> genesUsedInDrugRecommendations = new ArrayList<>(pgkbGuidelineCollection.getGenesWithRecommendations());
        genesUsedInDrugRecommendations.removeAll(definitionReader.getGeneAlleleCount().keySet());
        genesUsedInDrugRecommendations.stream()
            // TODO: should add a way to catalog exceptions so we don't have to hard code this
            .filter(g -> !g.startsWith("HLA"))
            .filter(g -> !g.startsWith("MT-RNR1"))
            .filter(g -> !g.startsWith("rs12777823"))
            .map(g -> "Gene used in drug recommendation has no allele mapping: " + g)
            .forEach(DataManager::printWarning);


        if (cliHelper.hasOption("doc")) {
          Path docsDir = cliHelper.getValidDirectory("doc", true);
          new GeneDrugSummary(definitionReader, phenotypeMap, pgkbGuidelineCollection).write(docsDir);
        }

      } finally {
        if (downloadDir != null && !cliHelper.hasOption("dl")) {
          FileUtils.deleteQuietly(downloadDir.toFile());
        }
      }

    } catch (Exception ex) {
      //noinspection CallToPrintStackTrace
      ex.printStackTrace();
      System.exit(1);
    }
  }

  private static URL resolveSheetUrl(String docId, @Nullable String gid) throws MalformedURLException  {
    String url = String.format(sf_googleSheetUrlFmt, docId);
    if (gid != null) {
      url += "&gid=" + gid;
    }
    return new URL(url);
  }

  private Path transformGuidelines(Path downloadDir, Path guidelinesDir) throws IOException {
    if (!Files.exists(guidelinesDir)) {
      Files.createDirectories(guidelinesDir);
    }

    Path downloadedGuidanceFile = downloadDir.resolve(PgkbGuidelineCollection.PRESCRIBING_GUIDANCE_FILE_NAME);
    Path destinationGuidanceFile = guidelinesDir.resolve(PgkbGuidelineCollection.PRESCRIBING_GUIDANCE_FILE_NAME);
    System.out.println();
    System.out.println("Saving guidelines to " + destinationGuidanceFile);

    PgkbGuidelineCollection pgkbGuidelineCollection = new PgkbGuidelineCollection(downloadedGuidanceFile);
    validateGuidanceSources(pgkbGuidelineCollection);
    pgkbGuidelineCollection.serializeToJson(destinationGuidanceFile);
    return destinationGuidanceFile;
  }

  /**
   * Checks that every guideline matches a {@link PrescribingGuidanceSource}.  A guideline that matches none is never
   * used, so an unrecognized source or object type (e.g. a renamed {@code objCls}) would silently drop it.
   *
   * @throws IllegalStateException if any guideline does not match a {@link PrescribingGuidanceSource}
   */
  static void validateGuidanceSources(PgkbGuidelineCollection guidelineCollection) {
    SortedSet<String> unmatched = new TreeSet<>();
    for (GuidelinePackage guidelinePackage : guidelineCollection.getGuidelinePackages()) {
      DosingGuideline guideline = guidelinePackage.getGuideline();
      if (PrescribingGuidanceSource.typeFor(guideline) == null) {
        unmatched.add(guideline.getSource() + " " + guideline.getObjCls());
      }
    }
    if (!unmatched.isEmpty()) {
      throw new IllegalStateException("Guidelines with unrecognized source and object type: " +
          String.join(", ", unmatched));
    }
  }


  private DefinitionFile[] parseDefinitionFiles(Path downloadDir) throws IOException {
    Path definitionsFile = downloadDir.resolve(ALLELES_FILE_NAME);
    if (!Files.exists(definitionsFile)) {
      throw new IOException("Cannot find alleles definitions (" + definitionsFile + ")");
    }
    String json = FileUtils.readFileToString(definitionsFile.toFile(), StandardCharsets.UTF_8);
    return DataSerializer.GSON.fromJson(json, DefinitionFile[].class);
  }


  /**
   * Does the work for stepping through the files and applying the format.
   */
  private DefinitionReader transformAlleleDefinitions(Path downloadDir, Path definitionsDir,
      Map<String, DefinitionExemption> exemptionsMap) throws Exception {

    System.out.println();
    System.out.println("Generating allele definitions...");
    List<DefinitionFile> definitionFiles = new ArrayList<>();
    for (DefinitionFile df : parseDefinitionFiles(downloadDir)) {
      df.setSource(DataSource.CLINPGX);
      df.validateAlleleNames();
      validatePlusUsage(df.getGeneSymbol(), df.getNamedAlleles().stream().map(NamedAllele::getName).toList());
      // strip structural variants since they are unmatchable
      // do this immediately because everything else assumes no structural variants
      InternalWrapper.removeStructuralVariants(df);
      definitionFiles.add(df);
    }

    SortedMap<String, DefinitionFile> definitionFileMap = new TreeMap<>();
    try (VcfHelper vcfHelper = new VcfHelper()) {
      for (DefinitionFile df : definitionFiles) {
        String gene = df.getGeneSymbol();
        DefinitionExemption exemption = exemptionsMap.get(gene);
        if (exemption != null) {
          if (!exemption.getIgnoredAlleles().isEmpty()) {
            System.out.println("Removing ignored named alleles in " + gene + "...");
            InternalWrapper.removeIgnoredNamedAlleles(df, exemption);
          }
          if (!exemption.getIgnoredPositions().isEmpty()) {
            System.out.println("Removing ignored positions in " + gene + "...");
            InternalWrapper.removeIgnoredPositions(df, exemption);
          }
        }

        InternalWrapper.doVcfTranslation(df, vcfHelper);
        definitionFileMap.put(gene, df);
      }
    }

    fixCyp2c19(definitionFileMap.get("CYP2C19"));
    fixSlco1b1(definitionFileMap.get("SLCO1B1"));

    System.out.println();
    System.out.println("Saving allele definitions to " + definitionsDir);
    Set<String> currentFiles = getCurrentFiles(definitionsDir, "_translation.json");

    for (String gene : definitionFileMap.keySet()) {
      DefinitionFile definitionFile = definitionFileMap.get(gene);
      validateDefinition(definitionFile);
      // output file
      Path jsonFile = definitionsDir.resolve(gene + "_translation.json");
      DataSerializer.serializeToJson(definitionFile, jsonFile);
      if (m_verbose) {
        System.out.println("Wrote " + jsonFile);
      }
      if (!currentFiles.remove(gene + "_translation.json")) {
        System.out.println("New gene: " + gene);
      }
    }

    deleteObsoleteFiles(definitionsDir, currentFiles);
    exportVcfData(definitionsDir);

    return new DefinitionReader(definitionsDir);
  }


  private static void updateAmp1Positions(DefinitionReader definitionReader,
      Map<String, DefinitionExemption> exemptionMap, Path jsonFile) throws IOException {
    for (DefinitionExemption exemption : exemptionMap.values()) {
      if (exemption.getAmp1Alleles().isEmpty()) {
        continue;
      }
      DefinitionFile definitionFile = definitionReader.getDefinitionFile(exemption.getGene());
      for (String allele : exemption.getAmp1Alleles()) {
        NamedAllele namedAllele = definitionFile.getNamedAllele(allele);
        if (namedAllele == null) {
          if (allele.equals("*5") && exemption.getGene().equals("CYP2D6")) {
            continue;
          }
          throw new IllegalArgumentException("Unknown " + exemption.getGene() + " allele " + allele);
        }
        for (VariantLocus pos : definitionFile.getVariants()) {
          if (namedAllele.getAllele(pos) != null) {
            exemption.addAmp1Position(pos);
          }
        }
      }
    }
    DataSerializer.serializeToJson(exemptionMap, jsonFile);
  }


  private Set<String> getCurrentFiles(Path dir, String suffix) throws IOException {
    Set<String> currentFiles = new HashSet<>();
    try (Stream<Path> list = Files.list(dir)) {
      list.map(PathUtils::getFilename)
          .filter(f -> f.endsWith(suffix))
          .forEachOrdered(currentFiles::add);
    }
    return currentFiles;
  }


  /**
   * Copy any missing alleles from *1 from *38.
   */
  public static void fixCyp2c19(DefinitionFile definitionFile) {
    NamedAllele star1 = Objects.requireNonNull(definitionFile.getNamedAllele("*1"));
    NamedAllele star38 = Objects.requireNonNull(definitionFile.getNamedAllele("*38"));
    star1.initialize(definitionFile.getVariants());
    star38.initialize(definitionFile.getVariants());
    for (int x = 0; x < star38.getAlleles().length; x += 1) {
      if (star1.getAlleles()[x] == null) {
        star1.getAlleles()[x] = star38.getAlleles()[x];
      }
    }
  }


  /**
   * Use suballeles of *45.
   */
  public static void fixSlco1b1(DefinitionFile definitionFile) {
    // TODO(markwoon): check if PharmVar has updated any *45 definitions.

    NamedAllele star45 = Objects.requireNonNull(definitionFile.getNamedAllele("*45"));
    star45.initialize(definitionFile.getVariants());
    if (star45.getCorePositions().size() != 3) {
      throw new IllegalStateException("Expected 3 core positions for SLCO1B1*45 but found " +
          star45.getCorePositions().size());
    }
    Long[] positions = star45.getCorePositions().toArray(new Long[0]);
    if (!"rs2306283".equals(definitionFile.getVariantForPosition(positions[0]).getRsid())) {
      throw new IllegalStateException("Expecting first position to map to rs2306283 but got " +
          definitionFile.getVariantForPosition(positions[0]).getRsid() + " instead");
    }
    if (!"rs4149056".equals(definitionFile.getVariantForPosition(positions[1]).getRsid())) {
      throw new IllegalStateException("Expecting second position to map to rs4149056 but got " +
          definitionFile.getVariantForPosition(positions[1]).getRsid() + " instead");
    }
    if (!"rs71581941".equals(definitionFile.getVariantForPosition(positions[2]).getRsid())) {
      throw new IllegalStateException("Expecting second position to map to rs71581941 but got " +
          definitionFile.getVariantForPosition(positions[2]).getRsid() + " instead");
    }
    int n130d = definitionFile.getIndexForPosition(positions[0]);
    int v174a = definitionFile.getIndexForPosition(positions[1]);

    // ref
    NamedAllele star1 = Objects.requireNonNull(definitionFile.getNamedAllele("*1"));
    InternalWrapper.forceReinitialize(star1, definitionFile.getVariants());

    @Nullable String[] alleles = star45.getAlleles().clone();
    @Nullable String[] cpicAlleles = star45.getCpicAlleles().clone();
    alleles[n130d] = Objects.requireNonNull(star1.getAllele(positions[0]));
    alleles[v174a] = Objects.requireNonNull(star1.getAllele(positions[1]));
    cpicAlleles[n130d] = Objects.requireNonNull(star1.getCpicAllele(positions[0]));
    cpicAlleles[v174a] = Objects.requireNonNull(star1.getCpicAllele(positions[1]));
    NamedAllele star45_1 = new NamedAllele(star45.getId() + ".001", "*45.001", alleles, cpicAlleles, false);
    InternalWrapper.forceReinitialize(star45, definitionFile.getVariants());
    if (Objects.requireNonNull(star1.getAllele(positions[0])).equals(star45.getAllele(positions[0]))) {
      throw new IllegalStateException("Expected *45's N130D allele to be different from *1's allele");
    }
    if (Objects.requireNonNull(star1.getAllele(positions[1])).equals(star45.getAllele(positions[1]))) {
      throw new IllegalStateException("Expected *45's V174A allele to be different from *1's allele");
    }
    if (Objects.requireNonNull(star1.getAllele(positions[2])).equals(star45.getAllele(positions[1]))) {
      throw new IllegalStateException("Expected *45's R580X allele to be different from *1's allele");
    }

    // alt
    NamedAllele star15 = Objects.requireNonNull(definitionFile.getNamedAllele("*15"));
    InternalWrapper.forceReinitialize(star15, definitionFile.getVariants());
    if (Objects.requireNonNull(star1.getAllele(positions[0])).equals(star15.getAllele(positions[0]))) {
      throw new IllegalStateException("Expected *15's N130D allele to be different from *1's allele");
    }
    if (Objects.requireNonNull(star1.getAllele(positions[1])).equals(star15.getAllele(positions[1]))) {
      throw new IllegalStateException("Expected *15's V174A allele to be different from *1's allele");
    }

    alleles = star45.getAlleles().clone();
    cpicAlleles = star45.getCpicAlleles().clone();
    alleles[n130d] = Objects.requireNonNull(star15.getAllele(positions[0]));
    alleles[v174a] = Objects.requireNonNull(star15.getAllele(positions[1]));
    cpicAlleles[n130d] = Objects.requireNonNull(star15.getCpicAllele(positions[0]));
    cpicAlleles[v174a] = Objects.requireNonNull(star15.getCpicAllele(positions[1]));
    NamedAllele star45_2 = new NamedAllele(star45.getId() + ".002", "*45.002", alleles, cpicAlleles, false);

    InternalWrapper.addSubAllele(definitionFile, star45, star45_1, star45_2);
  }


  public static void exportVcfData(Path definitionsDir) throws IOException {
    DefinitionReader definitionReader = new DefinitionReader(definitionsDir);
    SortedSet<String> genes = new TreeSet<>(definitionReader.getGeneAlleleCount().keySet());
    Path positionsFile = definitionsDir.resolve(POSITIONS_VCF);
    System.out.println();
    System.out.println("Saving positions VCF to " + positionsFile);
    VcfHelper.extractPositions(genes, definitionReader, positionsFile);
    Path bgzFile = DockerRunner.bgzip(positionsFile);
    System.out.println("Saved bgzip'd positions VCF to " + bgzFile);
    DockerRunner.prepPharmcatPositions(bgzFile);
  }


  private SortedMap<String, DefinitionExemption> transformExemptions(Path exemptionsTsvFile,
      Path unphasedDiplotypePrioritiesTsvFile, Path jsonFile) throws IOException {
    System.out.println();
    System.out.println("Saving exemptions to " + jsonFile);
    SortedMap<String, DefinitionExemption> exemptions = m_dataSerializer.deserializeExemptionsFromTsv(exemptionsTsvFile,
        unphasedDiplotypePrioritiesTsvFile);
    DataSerializer.serializeToJson(exemptions, jsonFile);
    return exemptions;
  }

  private void transformMessages(Path tsvFile, Path jsonFile) throws IOException {
    System.out.println("Saving messages to " + jsonFile);
    List<MessageAnnotation> messages = m_dataSerializer.deserializeMessagesFromTsv(tsvFile);
    DataSerializer.serializeToJson(messages, jsonFile);

    List<String> hidden = listHiddenMessages(messages);
    if (!hidden.isEmpty()) {
      System.out.println();
      System.out.println("For curators to sign off: when both match, the first message hides the second:");
      hidden.forEach(h -> System.out.println("  " + h));
      System.out.println();
    }
  }

  /**
   * Lists each pair of messages where one hides the other when both match (see {@link MessageHelper#hides}).
   */
  static List<String> listHiddenMessages(List<MessageAnnotation> messages) {
    List<String> pairs = new ArrayList<>();
    for (MessageAnnotation longer : messages) {
      for (MessageAnnotation shorter : messages) {
        if (MessageHelper.hides(longer, shorter)) {
          pairs.add("\"" + longer.getName() + "\" hides \"" + shorter.getName() + "\"");
        }
      }
    }
    return pairs;
  }


  private void deleteObsoleteFiles(Path dir, Set<String> obsoleteFilenames) {

    if (!obsoleteFilenames.isEmpty()) {
      System.out.println();
      for (String filename : obsoleteFilenames) {
        Path file = dir.resolve(filename);
        System.out.println("*** Deleting obsolete file: " + file);
        FileUtils.deleteQuietly(file.toFile());
      }
      System.out.println();
    }
  }


  private void transformPhenotypes(Path downloadDir, Path phenoDir) throws IOException {
    System.out.println("Saving phenotypes to " + phenoDir);
    doTransformPhenotypes(downloadDir.resolve(PHENOYTPES_NAME), phenoDir);
  }

  private void doTransformPhenotypes(Path phenotypeFile, Path outputDir) throws IOException {
    if (!Files.exists(outputDir)) {
      Files.createDirectories(outputDir);
    }

    Set<String> currentFiles = getCurrentFiles(outputDir, ".json");
    try (BufferedReader reader = Files.newBufferedReader(phenotypeFile)) {
      GenePhenotype[] rez = DataSerializer.GSON.fromJson(reader, GenePhenotype[].class);
      Set<String> genes = new HashSet<>();
      for (GenePhenotype gp : rez) {
        if (!genes.add(gp.getGene())) {
          throw new IllegalStateException("Multiple GenePhenotypes for " + gp.getGene());
        }

        validatePlusUsage(gp.getGene(), gp.getHaplotypes().keySet());

        // generate diplotype data
        gp.generateDiplotypes();

        String filename = sanitizeFilename(gp.getGene()) + ".json";
        try (Writer writer = Files.newBufferedWriter(outputDir.resolve(filename))) {
          DataSerializer.GSON.toJson(gp, writer);
        }
        if (!currentFiles.remove(filename)) {
          System.out.println("New gene: " + gp.getGene());
        }
      }
      System.out.println("Found " + rez.length + " phenotypes");
      deleteObsoleteFiles(outputDir, currentFiles);
    }
  }


  private static String sanitizeFilename(String basename) {
    return basename.replaceAll("\\p{Punct}", " ")
        .replaceAll("\\s+", "_");
  }


  /**
   * Gets the path to the default definition file for the given gene.
   */
  public static Path getDefinitionFilePath(String gene) throws IOException {
    Path file = DEFAULT_DEFINITION_DIR.resolve(gene + "_translation.json");
    if (!Files.isRegularFile(file)) {
      throw new IOException("Not a file: " + file);
    }
    return file;
  }


  /**
   * Validates the final definition and makes sure all named alleles are initialized properly.
   * <p>
   * Validations:
   *   * check for multiple wobbles
   */
  /**
   * Checks how allele names use "+" to join star alleles (e.g. tandem arrangements).
   * CYP2D6 must use " + " (with a single space on either side) and UGT1A1 must use "+" (with no spaces).
   * No other gene is expected to join star alleles with a "+"; the documentation and outside call handling depend on
   * this.
   * <p>
   * A "+" that is not followed by a star allele (e.g. HGVS names like {@code c.1905+1G>A}) is ignored.
   *
   * @throws IllegalStateException if an allele name does not follow its gene's convention
   */
  public static void validatePlusUsage(String gene, Collection<String> alleleNames) {
    for (String name : alleleNames) {
      Matcher m = sf_plusJoinPattern.matcher(name);
      while (m.find()) {
        String plus = m.group(1);
        switch (gene) {
          case "CYP2D6" -> {
            if (!plus.equals(" + ")) {
              throw new IllegalStateException("Expected CYP2D6 allele to use ' + ' (with spaces) but got: " + name);
            }
          }
          case "UGT1A1" -> {
            if (!plus.equals("+")) {
              throw new IllegalStateException("Expected UGT1A1 allele to use '+' (without spaces) but got: " + name);
            }
          }
          default -> throw new IllegalStateException("Only expecting CYP2D6 and UGT1A1 to join star alleles with '+' " +
              "but found " + gene + " allele: " + name);
        }
      }
    }
  }


  private static void validateDefinition(DefinitionFile definitionFile) {
    if (definitionFile.getGeneSymbol().equals("CYP2D6")) {
      return;
    }
    for (NamedAllele namedAllele : definitionFile.getNamedAlleles()) {
      InternalWrapper.forceReinitialize(namedAllele, definitionFile.getVariants());
      if (namedAllele.getWobblePositions().size()  > 1) {
        printWarning("Multiple wobbles on " + definitionFile.getGeneSymbol() + " " +
            namedAllele.getName() + " (" + namedAllele.getWobblePositions().size() + " wobbles)");
      }
    }
  }

  private static void printWarning(String warning) {
    System.out.println(AnsiConsole.styleWarning("WARNING: " + warning));
  }
}
