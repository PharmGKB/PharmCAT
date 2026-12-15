package org.pharmgkb.pharmcat.reporter.format.html;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collection;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.Set;
import java.util.SortedMap;
import java.util.SortedSet;
import java.util.TreeSet;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import java.util.stream.Collectors;
import java.util.stream.Stream;
import com.google.common.html.HtmlEscapers;
import org.apache.commons.lang3.StringUtils;
import org.apache.http.util.TextUtils;
import org.jspecify.annotations.Nullable;
import org.pharmgkb.pharmcat.haplotype.CombinationMatcher;
import org.pharmgkb.pharmcat.reporter.TextConstants;
import org.pharmgkb.pharmcat.reporter.model.MessageAnnotation;
import org.pharmgkb.pharmcat.reporter.model.PrescribingGuidanceSource;
import org.pharmgkb.pharmcat.reporter.model.VariantReport;
import org.pharmgkb.pharmcat.reporter.model.pgkb.Publication;
import org.pharmgkb.pharmcat.reporter.model.result.AnnotationReport;
import org.pharmgkb.pharmcat.reporter.model.result.CallSource;
import org.pharmgkb.pharmcat.reporter.model.result.Diplotype;
import org.pharmgkb.pharmcat.reporter.model.result.GeneReport;
import org.pharmgkb.pharmcat.reporter.model.result.Genotype;
import org.pharmgkb.pharmcat.reporter.model.result.GuidelineReport;

import static org.pharmgkb.pharmcat.Constants.isLowestFunctionGene;
import static org.pharmgkb.pharmcat.Constants.isVariantGene;
import static org.pharmgkb.pharmcat.reporter.TextConstants.*;


/**
 * Class to hold methods that can be used as helper methods in the Handlebars templating system.
 *
 * @author Ryan Whaley
 */
@SuppressWarnings("unused")
public class ReportHelpers {
  private static final String sf_variantAlleleTemplate = "<td class=\"%s\">%s%s</td>";
  private static boolean s_debugMode;

  /**
   * Private constructor for utility class.
   */
  private ReportHelpers() {
  }


  public static void setDebugMode(boolean debugMode) {
    s_debugMode = debugMode;
  }



  public static String listGenes(Collection<String> genes) {
    StringBuilder builder = new StringBuilder();
    for (String gene : genes) {
      if (!builder.isEmpty()) {
        builder.append(", ");
      }
      builder.append("<a href=\"#")
          .append(gene)
          .append("\">")
          .append(gene)
          .append("</a>");
    }
    return builder.toString();
  }

  public static String listSources(Collection<String> urls) {
    StringBuilder builder = new StringBuilder();
    int x = 0;
    for (String url : urls) {
      x += 1;
      if (x > 1) {
        builder.append(", ");
      }
      builder.append(externalHref(url, Integer.toString(x)));
    }
    return builder.toString();
  }


  public static String printRecMap(Map<String, String> data, @Nullable String cssClass) {
    if (data.size() == 1) {
      String tag = "";
      if (cssClass != null) {
        tag = " class=\"" + cssClass + "\"";
      }
      return "<p" + tag + ">" + capitalizeNA(data.values().iterator().next()) + "</p>";
    }

    StringBuilder builder = new StringBuilder()
        .append("<dl class=\"compact mt-0\">");
    for (String key : data.keySet()) {
      if (cssClass != null) {
        builder.append("<div class=\"")
            .append(cssClass)
            .append(" ")
            .append(cssClass)
            .append("--")
            .append(key)
            .append("\">");
      }
      builder.append("<dt>")
          .append(key)
          .append(":</dt><dd>")
          .append(capitalizeNA(data.get(key)))
          .append("</dd>");
      if (cssClass != null) {
        builder.append("</div>");
      }
    }
    builder.append("</dl>");
    return builder.toString();
  }


  public static String pluralize(String word, Object col) {
    if (moreThanOne(col)) {
      return word + "s";
    }
    return word;
  }


  private static final Pattern sf_4chPattern = Pattern.compile(".{9}|.+$");

  public static String variantAlleles(VariantReport variantReport) {
    String cellStyle = variantReport.isNonReference() ? "nonwild" : "";
    String mismatch = variantReport.isHasUndocumentedVariations() ? "<div class=\"callMessage\">Undocumented variation</div>" : "";
    if (variantReport.isHasUndocumentedVariations()) {
      cellStyle = StringUtils.strip(cellStyle + " mismatch");
    }
    if (variantReport.isPartial()) {
      cellStyle = StringUtils.strip(cellStyle + " missingVariant");
      mismatch += "<div class=\"callMessage\">Partially missing</div>";
    }
    String call = formatCall(variantReport.getCall());
    if (variantReport.getPhaseSet() != null) {
      call += " (PS:" + variantReport.getPhaseSet() + ")";
    }
    return String.format(sf_variantAlleleTemplate, cellStyle, call, mismatch);
  }

  public static String referenceAllele(VariantReport variantReport) {
    return formatCall(variantReport.getReferenceAllele());
  }

  private static String formatCall(String call) {
    if (call.length() <= 9) {
      return call;
    }
    String[] alleles = call.split("/");
    StringBuilder builder = new StringBuilder();
    for (String allele : alleles) {
      if (!builder.isEmpty()) {
        builder.append("/<br />");
      }
      if (allele.length() > 8) {
        Matcher m = sf_4chPattern.matcher(allele);
        List<String> parts = new ArrayList<>();
        while (m.find()) {
          parts.add(m.group());
        }
        builder.append(String.join("<br />", parts));
      } else {
        builder.append(allele);
      }
    }
    return builder.toString();
  }


  public static boolean gsShowDrug(String drug, Collection<String> drugs) {
    return drugs.contains(drug);
  }


  public static String gsCall(Diplotype diplotype, Collection<String> homozygousComponentHaplotypes) {
    if (diplotype.isUnknownAlleles()) {
      StringBuilder builder = new StringBuilder()
          .append("<span class=\"gs-uncalled-")
          .append(HtmlEscapers.htmlEscaper().escape(diplotype.getGene()))
          .append("\">");
      if (diplotype.isOutsidePhenotype() || diplotype.isOutsideActivityScore()) {
        builder.append(OUTSIDE_DATA_NO_GENOTYPE);
      } else {
        builder.append(UNCALLED);
      }
      builder.append("</span>");
      return builder.toString();
    }
    if (diplotype.getInferredSourceDiplotypes() != null) {
      if (diplotype.getInferredSourceDiplotypes().size() > 1) {
        throw new IllegalStateException("Cannot determine genotype call (inferred from " +
            diplotype.getInferredSourceDiplotypes().size() + " diplotypes!)");
      }
      diplotype = diplotype.getInferredSourceDiplotypes().first();
    }
    if (homozygousComponentHaplotypes.contains(diplotype.getLabel())) {
      return HtmlEscapers.htmlEscaper().escape(diplotype.getLabel() + " (homozygous)");
    }
    return HtmlEscapers.htmlEscaper().escape(diplotype.getLabel());
  }

  public static String gsFunction(Diplotype diplotype) {
    if (diplotype.isCombination() && isLowestFunctionGene(diplotype.getGene())) {
      return TextConstants.SEE_DRUG;
    }

    String f1 = diplotype.getAllele1() != null && diplotype.getAllele1().toFormattedFunction() != null ?
        diplotype.getAllele1().toFormattedFunction() : null;
    String f2 = diplotype.getAllele2() != null && diplotype.getAllele2().toFormattedFunction() != null ?
        diplotype.getAllele2().toFormattedFunction() : null;

    if (f1 == null && f2 == null) {
      return TextConstants.NA.toUpperCase();
    } else if (f2 == null) {
      return f1;
    } else {
      if (f2.equals(f1)) {
        return String.format("Two %s alleles", f1);
      } else {
        String[] functions = new String[]{f1, f2};
        Arrays.sort(functions);
        return String.format("One %s allele and one %s allele", functions[0], functions[1]);
      }
    }
  }

  public static String gsPhenotype(Diplotype diplotype) {
    if (isLowestFunctionGene(diplotype.getGene())) {
      return TextConstants.SEE_DRUG;
    }
    if (diplotype.getPhenotypes().isEmpty()) {
      return TextConstants.NA.toUpperCase();
    }
    return String.join("; ", diplotype.printPhenotype());
  }


  private static List<String> parseHaplotypeName(String name) {
    if (CombinationMatcher.isCombinationName(name)) {
      List<String> names = new ArrayList<>();
      return CombinationMatcher.splitCombinationName(name);
    } else {
      return List.of(name);
    }
  }

  public static String gsLowestFunctionComponents(Diplotype diplotype, Collection<Diplotype> components,
      Collection<String> homozygousComponentHaplotypes) {

    Set<String> haps = new HashSet<>(parseHaplotypeName(Objects.requireNonNull(diplotype.getAllele1()).getName()));
    if (diplotype.getAllele2() != null) {
      haps.addAll(parseHaplotypeName(diplotype.getAllele2().getName()));
    }
    StringBuilder builder = new StringBuilder();
    int x = 0;
    for (Diplotype comp : components) {
      if (haps.contains(Objects.requireNonNull(comp.getAllele1()).getName())) {
        builder.append("<tr class=\"top-aligned gs-dip_component\">\n" +
                "<td>")
            .append(gsCall(comp, homozygousComponentHaplotypes))
            .append("</td>\n" +
                "<td>")
            .append(gsFunction(comp))
            .append("</td>\n");
        if (x == 0) {
          builder.append("<td rowspan=\"")
              .append(components.size())
              .append("\" class=\"center gs-phenotype\">")
              .append(TextConstants.SEE_DRUG)
              .append("</td>");
        }
        builder.append("</tr>\n");
        x += 1;
      }
    }
    return builder.toString();
  }


  public static String drugTags(String drug, SortedMap<String, SortedSet<String>> drugTags) {
    SortedSet<String> tags = drugTags.get(drug);
    if (tags == null || tags.isEmpty()) {
      return "";
    }
    return tags.stream()
        .map(t -> "<div class=\"tag\">" + t + "</div>")
        .collect(Collectors.joining("\n"));
  }

  public static String rxAnnotationClass(PrescribingGuidanceSource source, String drug) {
    return source.getCodeName() +
        "-" +
        sanitizeCssSelector(drug);
  }

  public static boolean rxIsCpicWarfarin(String drug, PrescribingGuidanceSource source) {
    return drug.equals("warfarin") && source == PrescribingGuidanceSource.CPIC_GUIDELINE;
  }

  public static boolean rxDpydInferred(Genotype genotype) {
    return genotype.isInferred() && genotype.getDiplotypes().stream()
        .map(Diplotype::getGene)
        .anyMatch(g -> g.equals("DPYD"));
  }

  public static boolean rxInferred(Genotype genotype) {
    return genotype.isInferred() && genotype.getDiplotypes().stream()
        .map(Diplotype::getGene)
        .noneMatch(g -> g.equals("DPYD"));
  }

  public static String rxGenotype(Genotype genotype, AnnotationReport annotationReport, GuidelineReport guidelineReport,
      SortedSet<String> noDataGenes) {
    if (genotype.getDiplotypes().isEmpty()) {
      return TextConstants.UNKNOWN_GENOTYPE;
    }
    StringBuilder builder = new StringBuilder()
      .append(renderRxDiplotypes(genotype.getDiplotypes(), false, noDataGenes, guidelineReport));
    if (!annotationReport.getHighlightedVariants().isEmpty()) {
      for (String var : annotationReport.getHighlightedVariants()) {
        if (!builder.isEmpty()) {
          builder.append(";<br />");
        }
        builder.append("<span class=\"rx-hl-var\">")
            .append(var)
            .append("</span>");
      }
    }
    return builder.toString();
  }

  public static String rxGenotypeDebug(Genotype genotype, GuidelineReport guidelineReport,
      SortedSet<String> noDataGenes) {
    if (!s_debugMode) {
      return "";
    }

    boolean hasInferred = genotype.getDiplotypes().stream()
        .anyMatch(d -> d.getInferredSourceDiplotypes() != null && !d.getInferredSourceDiplotypes().isEmpty());
    if (hasInferred) {
      return "<div class=\"alert alert-debug\">" +
          "<div class=\"hint\">Inferred:</div>" +
          "<span class=\"nowrap\">" +
          renderRxDiplotypes(genotype.getDiplotypes(), true, noDataGenes, guidelineReport) +
          "</span></div>";
    }
    return "";
  }

  public static String rxUnmatchedDiplotypes(SortedSet<Diplotype> diplotypes, SortedSet<GuidelineReport> guidelines,
      SortedSet<String> noDataGenes) {
    return renderRxDiplotypes(diplotypes, 30, false, "rx-unmatched-dip", noDataGenes,
        guidelines.first());
  }

  public static boolean rxUnmatchedDiplotypesInferred(Report report) {
    // checking this to add top padding to account for superscript dagger
    return report.isUnmatchedInferred() || report.isUnmatchedDpydInferred();
  }


  private static String renderRxDiplotypes(Collection<Diplotype> diplotypes, boolean forDebug,
      SortedSet<String> noDataGenes, GuidelineReport guidelineReport) {
    return renderRxDiplotypes(diplotypes, 30, forDebug, "rx-dip", noDataGenes, guidelineReport);
  }

  private static String renderRxDiplotypes(Collection<Diplotype> diplotypes, int lengthLimit, boolean forDebug,
      String dipClass, @Nullable SortedSet<String> noDataGenes, @Nullable GuidelineReport guidelineReport) {
    SortedSet<Diplotype> displayDiplotypes = new TreeSet<>();
    for (Diplotype diplotype : diplotypes) {
      if (!forDebug && diplotype.getInferredSourceDiplotypes() != null) {
        displayDiplotypes.addAll(diplotype.getInferredSourceDiplotypes());
      } else {
        displayDiplotypes.add(diplotype);
      }
    }

    StringBuilder builder = new StringBuilder();
    for (Diplotype diplotype : displayDiplotypes) {
      if (!builder.isEmpty()) {
        builder.append(";<br />");
      }
      builder.append("<span");
      if (!forDebug) {
        builder.append(" class=\"")
            .append(dipClass)
            .append("\"");
      }
      builder.append(">");
      if (noDataGenes != null && noDataGenes.contains(diplotype.getGene())) {
        builder.append(diplotype.getGene())
            .append(":")
            .append(TextConstants.NO_DATA);
      } else {
        builder.append("<a href=\"#")
            .append(diplotype.getGene())
            .append("\">")
            .append(diplotype.getGene())
            .append("</a>");
        builder.append(":");
        String call = diplotype.getLabel();
        if (diplotype.getAllele1() == null && (diplotype.isOutsidePhenotype() || diplotype.isOutsideActivityScore())) {
          call = OUTSIDE_DATA_NO_GENOTYPE;
        } else if (forDebug) {
          call = diplotype.buildLabel(true);
        }
        if (lengthLimit > 0 && call.length() <= lengthLimit) {
          builder.append(call);
        } else {
          // try to break at genotype delimiter
          int idx = call.indexOf(TextConstants.GENOTYPE_DELIMITER);
          if (idx != -1) {
            String a = call.substring(0, idx + 1);
            String b = call.substring(idx + 1);
            if (a.length() > lengthLimit) {
              builder.append("<br />&nbsp;");
            }
            builder.append(a)
                .append("<br />&nbsp;")
                .append(b);
          } else {
            // need to break somewhere else
            idx = call.lastIndexOf(CombinationMatcher.COMBINATION_JOINER);
            while (idx != -1 && idx > lengthLimit * 2) {
              int next = call.substring(0, idx).lastIndexOf(CombinationMatcher.COMBINATION_JOINER);
              if (next == -1) {
                break;
              }
              idx = next;
            }
            if (idx == -1) {
              idx = call.lastIndexOf(" (");
            }
            if (idx == -1) {
              builder.append("<br />&nbsp;")
                  .append(call);
            } else {
              builder.append("<br />&nbsp;")
                  .append(call, 0, idx)
                  .append("<br />&nbsp;")
                  .append(call.substring(idx));
            }
          }
        }
        if (guidelineReport != null && guidelineReport.getHomozygousComponentHaplotypes().contains(call)) {
          builder.append(" (homozygous)");
        }
      }
      builder.append("</span>");

      if (!diplotype.getPhenotypes().isEmpty()) {
        builder.append("<br /><span class=\"noWrap\">");
        builder.append(String.join("; ", diplotype.getPhenotypes()));
        if (diplotype.hasActivityScore()) {
          builder.append(String.format(" (AS:%s)", diplotype.getActivityScore()));
        }
        builder.append("</span>");
      }
    }
    return builder.toString();
  }



  public static String rxImplications(List<String> implications) {
    if (implications.isEmpty()) {
      return "";
    }
    if (implications.size() == 1) {
      return implications.get(0);
    }
    StringBuilder builder = new StringBuilder()
        .append("<ul class=\"noPadding mt-0\">");
    for (String entry : implications) {
      builder.append("<li>").append(capitalizeNA(entry)).append("</li>");
    }
    builder.append("</ul>");
    return builder.toString();
  }

  public static List<MessageAnnotation> rxAnnotationMessages(AnnotationReport annotationReport) {
    return annotationReport.getMessages().stream()
        .filter(MessageAnnotation.isMessage)
        .toList();
  }

  public static String annotationTags(AnnotationReport annotationReport) {
    List<String> tags = new ArrayList<>();
    if (annotationReport.isAlternateDrugAvailable()) {
      tags.add("<div class=\"tag\">Alternate Drug</div>");
    }
    if (annotationReport.isDosingInformation()) {
      tags.add("<div class=\"tag\">Dosing Info</div>");
    }
    if (annotationReport.isOtherPrescribingGuidance()) {
      tags.add("<div class=\"tag\">Other Guidance</div>");
    }
    if (!tags.isEmpty()) {
      return String.join("\n", tags);
    } else {
      return "<div class=\"tag noAction\">No Action</div>";
    }
  }


  public static String amdSubtitle(GeneReport geneReport) {
    StringBuilder builder = new StringBuilder();

    if (isVariantGene(geneReport.getGene()) && geneReport.getMatcherComponentHaplotypes().isEmpty()) {
      builder.append("Variant");
    } else {
      builder.append("Allele");
    }
    if (geneReport.getSourceDiplotypes().size() > 1) {
      builder.append("s");
    }
    builder.append(" ");
    if (geneReport.isOutsideCall()) {
      builder.append("Reported");
    } else {
      builder.append("Matched");
    }
    return builder.toString();
  }

  public static boolean amdNoCall(GeneReport report) {
    if (report.getCallSource() == CallSource.NONE) {
      return true;
    } else if (report.getCallSource() == CallSource.MATCHER) {
      return report.isNoData();
    }
    return false;
  }

  public static String amdAlleleFunction(Map<String, Map<String, String>> functionMap, String gene, String dbSnpId,
      String allele) {
    if (gene.equals("CYP2C19")) {
      // special case to deal with CYP2C19 *1/*38
      if (allele.equalsIgnoreCase("*1")) {
        if (!"rs3758581".equalsIgnoreCase(dbSnpId)) {
          return "";
        }
      }
    }
    Map<String, String> functions = functionMap.get(gene);
    if (functions != null) {
      String function = functions.get(allele);
      if (!TextConstants.isUnspecified(function)) {
        return "<li>" + allele + " - " + function + "</li>";
      }
    }
    return "<li>" + allele + " - " + UNASSIGNED + "</li>";
  }

  public static String amdNoDataMessage(Collection<String> compactNoDataGenes) {
    return "<p class=\"noGeneData\">No data provided for " +
        compactNoDataGenes.stream()
            .map((g) -> "<span class=\"gene " + g.toLowerCase() + "\"><span class=\"no-data\">" + g + "</span></span>")
            .collect(Collectors.joining(", ")) +
        ".</p>";
  }

  public static boolean amdIsSingleCall(GeneReport report) {
    return amdGeneCalls(report).size() == 1;
  }

  public static List<String> amdGeneCalls(GeneReport geneReport) {
    if (geneReport.getCallSource() == CallSource.NONE) {
      return LIST_UNCALLED_NO_DATA;
    }
    if (geneReport.getCallSource() == CallSource.MATCHER) {
      if (geneReport.isNoData()) {
        return LIST_UNCALLED_NO_DATA;
      } else if (!geneReport.isReportable()) {
        return LIST_UNCALLED;
      }
    }
    return geneReport.getRecommendationDiplotypes().stream()
        .flatMap(d -> d.getInferredSourceDiplotypes() == null ? Stream.of(d)
            : d.getInferredSourceDiplotypes().stream())
        .map(Diplotype::getLabel)
        .toList();
  }

  public static String amdGeneCall(GeneReport report) {
    return amdGeneCalls(report).get(0);
  }


  public static String amdPhaseStatus(GeneReport geneReport) {
    if (geneReport.isOutsideCall()) {
      return "Unavailable for calls made outside PharmCAT";
    }
    if (geneReport.isPhased()) {
      if (geneReport.getVariantReports().stream()
          .anyMatch(vr -> vr.getPhaseSet() != null)) {
        return "Phased, with phase sets (PS)";
      }
      return "Phased";
    }
    return "Unphased";
  }

  public static boolean amdShowUnphasedNote(GeneReport geneReport) {
    return !geneReport.isPhased() && !isLowestFunctionGene(geneReport.getGeneDisplay());
  }

  public static boolean amdHasUncalledHaps(GeneReport geneReport) {
    return geneReport.getUncalledHaplotypes() != null &&
        !geneReport.getUncalledHaplotypes().isEmpty();
  }

  public static String amdUncalledHaps(GeneReport geneReport) {
    return String.join(", ", geneReport.getUncalledHaplotypes());
  }


  public static long amdTotalMissingVariants(GeneReport geneReport) {
    return geneReport.getVariantReports().stream()
        .filter(VariantReport::isMissing)
        .count();
  }

  public static boolean amdHasPartialVariants(GeneReport geneReport) {
    return geneReport.getVariantReports().stream()
        .anyMatch(VariantReport::isPartial);
  }

  public static int amdTotalVariants(GeneReport geneReport) {
    return geneReport.getVariantReports().size();
  }

  public static List<MessageAnnotation> amdMessages(GeneReport geneReport) {
    return geneReport.getMessages().stream()
        .filter(MessageAnnotation.isMessage)
        .toList();
  }

  public static List<String> amdExtraPositionNotes(GeneReport geneReport) {
    return geneReport.getMessages().stream()
        .filter(MessageAnnotation.isExtraPositionNote)
        .map(MessageAnnotation::getMessage)
        .toList();
  }


  public static boolean moreThanOne(Object obj) {
    if (obj == null) {
      return false;
    }
    //noinspection rawtypes
    if (obj instanceof Collection col) {
      return col.size() > 1;
    }
    //noinspection rawtypes
    if (obj instanceof Map map) {
      return map.size() > 1;
    }
    return false;
  }

  public static boolean thereAre(Object obj) {
    if (obj == null) {
      return false;
    }
    //noinspection rawtypes
    if (obj instanceof Collection col) {
      return !col.isEmpty();
    }
    //noinspection rawtypes
    if (obj instanceof Map map) {
      return !map.isEmpty();
    }
    if (obj instanceof String str) {
      return !str.isEmpty();
    }
    return true;
  }


  public static boolean contains(Collection col, Object item) {
    return col.contains(item);
  }

  public static int add(int x, int y) {
    return x + y;
  }

  public static String externalHref(String href, String text) {
    return "<a href=\"" + href + "\" target=\"_blank\" rel=\"noopener noreferrer\">" + text + "</a>";
  }

  public static String sanitizeCssSelector(String value) {
    return value.replaceAll("[^\\w-]+", "_")
        .replaceAll("_-_", "-")
        .replaceAll("_+", "_")
        .replaceAll("^_+", "")
        .replaceAll("_+$", "");
  }

  private static final Pattern sf_endsWithPuncuationPattern = Pattern.compile(".*?\\p{Punct}$");

  public static String printCitation(Publication pub) {
    String period = "";
    if (!sf_endsWithPuncuationPattern.matcher(pub.getTitle()).matches()) {
      period = ".";
    }
    if (pub.getPmid() != null) {
      return externalHref(pub.getUrl(), pub.getTitle()) + period + " <i>" + pub.getJournal() + "</i>. " + pub.getYear() +
          ". PMID:" + pub.getPmid();
    } else {
      return externalHref(pub.getUrl(), pub.getTitle()) + period;
    }
  }

  public static String capitalizeNA(String text) {
    if (TextUtils.isBlank(text)) {
      return UNSPECIFIED;
    }
    else if (TextConstants.NA.equalsIgnoreCase(text)) {
      return TextConstants.NA.toUpperCase();
    }
    return text;
  }

  public static String messageClass(MessageAnnotation msg) {
    return msg.getName()
        .replaceAll("\\p{Punct}", "-")
        .replaceAll("\\s+", "-")
        .replaceAll("-+", "-");
  }

  private static final Set<String> sf_dangerMessages = Set.of("single-chromosome", "mixed-ploidy",
      "unsupported-genotype", "partial-genotype", "conflicting-records");

  /**
   * Gets the alert class for a gene message: messages about a genotype that cannot be taken at face value stand out.
   */
  public static String amdMessageAlertClass(MessageAnnotation msg) {
    return sf_dangerMessages.contains(msg.getName()) ? "alert-danger" : "alert-warning";
  }

  private static final Pattern sf_pmidPattern = Pattern.compile("(.*)PMID:(\\d+)(.*)");

  public static String messageMessage(MessageAnnotation msg) {
    String text = msg.getMessage();
    Matcher m = sf_pmidPattern.matcher(text);
    if (m.matches()) {
      StringBuilder builder = new StringBuilder();
      while (m.matches()) {
        builder.append(m.group(1))
            .append(externalHref("https://pubmed.ncbi.nlm.nih.gov/" + m.group(2), "PMID:" + m.group(2)));
        text = m.group(3);
        m = sf_pmidPattern.matcher(text);
      }
      builder.append(text);
      return builder.toString();
    }
    return text;
  }

  public static String populationValue(PrescribingGuidanceSource source, String population) {
    if (source == PrescribingGuidanceSource.FDA_ASSOC) {
      return population;
    } else {
      return "Population:<br/>" + capitalizeNA(population);
    }
  }

  public static String sourceValue(PrescribingGuidanceSource source, String name) {
    if (source == PrescribingGuidanceSource.FDA_ASSOC) {
      return name.substring(0, name.indexOf(':'));
    } else {
      return source.getDisplayName();
    }
  }
}
