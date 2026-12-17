package org.pharmgkb.pharmcat.reporter;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.Collection;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.Optional;
import java.util.Set;
import java.util.stream.Stream;
import com.google.common.collect.HashMultimap;
import com.google.common.collect.Multimap;
import org.apache.commons.lang3.StringUtils;
import org.jspecify.annotations.Nullable;
import org.pharmgkb.common.util.PathUtils;
import org.pharmgkb.pharmcat.reporter.model.MatchLogic;
import org.pharmgkb.pharmcat.reporter.model.MessageAnnotation;
import org.pharmgkb.pharmcat.reporter.model.PrescribingGuidanceSource;
import org.pharmgkb.pharmcat.reporter.model.VariantReport;
import org.pharmgkb.pharmcat.reporter.model.result.AnnotationReport;
import org.pharmgkb.pharmcat.reporter.model.result.CallSource;
import org.pharmgkb.pharmcat.reporter.model.result.DrugReport;
import org.pharmgkb.pharmcat.reporter.model.result.GeneReport;
import org.pharmgkb.pharmcat.reporter.model.result.GuidelineReport;
import org.pharmgkb.pharmcat.reporter.model.result.Haplotype;
import org.pharmgkb.pharmcat.util.DataSerializer;


/**
 * Helper class to help assign custom messages to {@link GeneReport} and {@link DrugReport}.
 */
public class MessageHelper {
  // REMINDER: add static keys to DataSerializer.deserializeMessagesFromTsv to make sure they exist
  public static final String MSG_COMBO_NAMING = "pcat-combo-naming";
  public static final String MSG_COMBO_UNPHASED = "pcat-combo-unphased";
  public static final String MSG_CYP2D6_MODE = "pcat-cyp2d6-research-mode";
  public static final String MSG_CYP2D6_NOTE = "pcat-cyp2d6-gene-note";
  public static final String MSG_DPYD_HAPB3_EXONIC_ONLY = "pcat-dpyd-hapB3-exonic-only";
  public static final String MSG_DPYD_HAPB3_INTRONIC_MISMATCH_EXONIC = "pcat-dpyd-hapB3-intronic-mismatch-exonic";
  public static final String MSG_MULTI_CALL = "pcat-call-multimatch";
  public static final String MSG_MULTI_SCORE = "pcat-score-multimatch";
  public static final String MSG_OUTSIDE_CALL = "pcat-outside-call";
  // -- end static keys
  public static final String MESSAGES_JSON_FILE_NAME = "messages.json";
  private static final String sf_messagesFile   = "org/pharmgkb/pharmcat/reporter/" + MESSAGES_JSON_FILE_NAME;
  private final Multimap<String, MessageAnnotation> m_geneMap = HashMultimap.create();
  private final Multimap<String, MessageAnnotation> m_drugMap = HashMultimap.create();
  private final Map<String, MessageAnnotation> m_staticMap = new HashMap<>();


  /**
   * Public constructor. Will load message data from the file system.
   *
   * @throws IOException can occur when reading messages.json
   */
  public MessageHelper() throws IOException {
    try (BufferedReader reader = Files.newBufferedReader(PathUtils.getPathToResource(sf_messagesFile))) {
      MessageAnnotation[] messages = DataSerializer.GSON.fromJson(reader, MessageAnnotation[].class);
      for (MessageAnnotation msg : messages) {
        if (msg.getMatches().getGene() != null) {
          m_geneMap.put(msg.getMatches().getGene(), msg);
        }
        msg.getMatches().getDrugs()
            .forEach((d) -> m_drugMap.put(d, msg));
        if (msg.getName().startsWith("pcat-")) {
          m_staticMap.put(msg.getName(), msg);
        }
      }
    }
  }

  public MessageAnnotation getMessage(String key) {
    MessageAnnotation msg = m_staticMap.get(key);
    if (msg == null) {
      throw new IllegalArgumentException("Message not found: " + key);
    }
    return msg;
  }


  /**
   * This method will go through all messages and add any matching {@link MessageAnnotation} objects to the
   * {@link GeneReport}.
   *
   * @param report the {@link GeneReport} to possibly add messages to
   */
  public void addMatchingMessagesTo(GeneReport report) {
    if (!report.isReportable()) {
      if (!report.isNoData()) {
        // if not reportable but has data, apply only "non-match" rules
        m_geneMap.get(report.getGene()).stream()
            .filter(m -> m.getExceptionType().equalsIgnoreCase(MessageAnnotation.TYPE_NONMATCH) && matchesGeneReport(m, report))
            .forEach(report::addMessage);
      }
      return;
    }
    if (report.getCallSource() != CallSource.MATCHER) {
      return;
    }
    List<MessageAnnotation> matched = m_geneMap.get(report.getGene()).stream()
        .filter(m -> !m.getExceptionType().equalsIgnoreCase(MessageAnnotation.TYPE_NONMATCH))
        .filter(m -> matchesGeneReport(m, report))
        .toList();
    matched.stream()
        .filter(m -> matched.stream().noneMatch(o -> hides(o, m)))
        .forEach(report::addMessage);
  }

  /**
   * Checks if {@code longer} hides {@code shorter} when both match: both are ambiguity messages for the same gene,
   * the same diplotypes and the same other conditions, and {@code longer} lists all of {@code shorter}'s variants plus
   * more.
   */
  public static boolean hides(MessageAnnotation longer, MessageAnnotation shorter) {
    if (!longer.getExceptionType().equals(MessageAnnotation.TYPE_AMBIGUITY) ||
        !shorter.getExceptionType().equals(MessageAnnotation.TYPE_AMBIGUITY)) {
      return false;
    }
    MatchLogic l = longer.getMatches();
    MatchLogic s = shorter.getMatches();
    if (!Objects.equals(l.getGene(), s.getGene()) ||
        l.getDips().isEmpty() ||
        !Set.copyOf(l.getDips()).equals(Set.copyOf(s.getDips())) ||
        !Set.copyOf(l.getHapsCalled()).equals(Set.copyOf(s.getHapsCalled())) ||
        !Set.copyOf(l.getHapsMissing()).equals(Set.copyOf(s.getHapsMissing())) ||
        !Set.copyOf(l.getVariantsMissing()).equals(Set.copyOf(s.getVariantsMissing())) ||
        s.getVariants().isEmpty()) {
      return false;
    }
    Set<String> longVariants = Set.copyOf(l.getVariants());
    Set<String> shortVariants = Set.copyOf(s.getVariants());
    return longVariants.size() > shortVariants.size() && longVariants.containsAll(shortVariants);
  }

  /**
   * Method that will determine if a message's {@link MatchLogic} applies to a {@link GeneReport}
   * @param message match logic from a {@link MessageAnnotation}
   * @param gene a {@link GeneReport} to try to match to
   * @return true if the given logic matches
   */
  private static boolean matchesGeneReport(MessageAnnotation message, GeneReport gene) {
    MatchLogic match = message.getMatches();

    if (!Objects.equals(match.getGene(), gene.getGene())) {
      return false;
    }

    boolean passHapMatchCriteria = match.getHapsCalled().isEmpty() ||
        match.getHapsCalled().stream().allMatch(gene::hasHaplotype);
    boolean passHapMissingCriteria = match.getHapsMissing().isEmpty() ||
        gene.getUncalledHaplotypes().containsAll(match.getHapsMissing());
    boolean passVariantMatchCriteria = match.getVariants().isEmpty() ||
        match.getVariants().stream()
            .allMatch((r) -> gene.findVariantReport(r).map(v -> !v.isMissing()).orElse(false));
    boolean passVariantMissingCriteria = match.getVariantsMissing().isEmpty() ||
        match.getVariantsMissing().stream()
            .allMatch((r) -> gene.findVariantReport(r).map(VariantReport::isMissing).orElse(false));
    boolean passDipMatchCriteria = match.getDips().isEmpty() ||
        match.getDips().stream()
            .allMatch(d -> gene.getSourceDiplotypes().stream()
                .anyMatch(e -> e.getLabel().equals(d)));

    boolean passAmbiguityCriteria = true;
    if (message.getExceptionType().equals(MessageAnnotation.TYPE_AMBIGUITY)) {
      // ambiguity messages with diplotypes only apply if the gene is unphased
      if (!match.getDips().isEmpty() && gene.isEffectivelyPhased()) {
        passAmbiguityCriteria = false;
      }
      // ambiguity messages with a variant only apply when that variant is het
      else if (!match.getVariants().isEmpty() &&
          !match.getVariants().stream()
              .allMatch((r) -> gene.findVariantReport(r).map(VariantReport::isHetCall).orElse(false))) {
        passAmbiguityCriteria = false;
      }
    }

    return passHapMatchCriteria && passHapMissingCriteria && passVariantMatchCriteria && passVariantMissingCriteria
        && passDipMatchCriteria && passAmbiguityCriteria;
  }

  /**
   * Add all matching messages to the given {@link DrugReport}. Pass in the {@link ReportContext} so we can look up
   * information about related genes.
   *
   * @param drugReport a {@link DrugReport} to add message annotations to
   * @param reportContext the report context to pull related information from
   */
  public void addMatchingMessagesTo(DrugReport drugReport, ReportContext reportContext, PrescribingGuidanceSource source) {
    Collection<MessageAnnotation> allMessages = m_drugMap.get(drugReport.getName()).stream()
        .filter((ma) -> allowedForSource(ma, source))
        .toList();
    if (allMessages.isEmpty()) {
      return;
    }
    List<MessageAnnotation> reportAsGenotype = new ArrayList<>();
    for (MessageAnnotation messageAnnotation : allMessages) {
      if (messageAnnotation.getExceptionType().equals(MessageAnnotation.TYPE_REPORT_AS_GENOTYPE)) {
        reportAsGenotype.add(messageAnnotation);
      } else {
        if (matchDrugReport(messageAnnotation, reportContext)) {
          drugReport.addMessage(messageAnnotation);
        }
      }
    }

    if (!reportAsGenotype.isEmpty()) {
      for (MessageAnnotation msgAnn : reportAsGenotype) {
        String geneSymbol = msgAnn.getMatches().getGene();
        String genotype = null;
        for (GuidelineReport guidelineReport : drugReport.getGuidelines()) {
          if (geneSymbol == null || guidelineReport.getGenes().contains(geneSymbol)) {
            for (AnnotationReport annotationReport : guidelineReport.getAnnotations()) {
              if (genotype == null) {
                genotype = computeGenotype(msgAnn, reportContext);
              }
              annotationReport.addHighlightedVariant(genotype);
            }
          }
        }
      }
    }
  }

  private boolean allowedForSource(MessageAnnotation messageAnnotation, PrescribingGuidanceSource source) {
    String key = messageAnnotation.getName();
    if (key.contains("cpic-") && source != PrescribingGuidanceSource.CPIC_GUIDELINE) {
      return false;
    }
    if (key.contains("dpwg-") && source != PrescribingGuidanceSource.DPWG_GUIDELINE) {
      return false;
    }
    return !key.contains("fda-") || source == PrescribingGuidanceSource.FDA_LABEL;
  }


  private String computeGenotype(MessageAnnotation msgAnn, ReportContext reportContext) {
    String geneSymbol = Objects.requireNonNull(msgAnn.getMatches().getGene());
    GeneReport gr = reportContext.getGeneReport(geneSymbol);

    StringBuilder builder = new StringBuilder();
    for (String rsid : msgAnn.getMatches().getVariants()) {
      if (!builder.isEmpty()) {
        builder.append(", ");
      }
      builder.append(computeSingleGenotype(gr, rsid));
    }
    return builder.toString();
  }

  private String computeSingleGenotype(@Nullable GeneReport gr, String rsid) {
    if (gr == null) {
      return rsid + ":" + Haplotype.UNKNOWN;
    }
    Optional<String> call = Stream.concat(gr.getVariantReports().stream(), gr.getVariantOfInterestReports().stream())
        .filter(v -> v.getDbSnpId() != null && v.getDbSnpId().matches(rsid) && !v.isMissing())
        .map(vr -> StringUtils.stripToEmpty(vr.getCall()))
        .findFirst();
    if (call.isEmpty() || StringUtils.isBlank(call.get())) {
      return rsid + ":" + Haplotype.UNKNOWN;
    }
    else {
      return rsid + ":" + call.get().replaceAll("\\|", "/");
    }
  }


  /**
   * See if the supplied {@link MessageAnnotation} applies to the given {@link DrugReport} based on gene-related
   * matches.
   * <p>
   * <strong>NOTE:</strong> This method assumes that {@link MessageAnnotation} objects have already been assigned to
   * {@link GeneReport} objects.
   *
   * @param message a message annotation to test for a match
   * @param reportContext the report context to look up related gene information
   * @return true if the message is a match, false otherwise
   */
  private boolean matchDrugReport(MessageAnnotation message, ReportContext reportContext) {
    String gene = message.getMatches().getGene();
    if (StringUtils.isBlank(gene)) {
      return true;
    }
    GeneReport geneReport = reportContext.getGeneReport(gene);
    // don't apply the message if the gene has no data
    return geneReport != null && !geneReport.isNoData() && geneReport.hasMessage(message.getName());
  }
}
