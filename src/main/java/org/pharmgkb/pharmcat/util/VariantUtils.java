package org.pharmgkb.pharmcat.util;

import java.util.Objects;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import org.apache.commons.lang3.StringUtils;
import org.jspecify.annotations.Nullable;


/**
 * Code for dealing with variant specific stuff.
 *
 * @author Ryan Whaley
 */
public class VariantUtils {

  private static final Pattern sf_validCallPattern = Pattern.compile("^([A-Za-z]+|\\.)(?:[|/]([A-Za-z]+|\\.))?$");
  private static final String sf_missingAllele = ".";

  /**
   * Check whether a call string is in the expected format.
   * @param call a String representation of a call (can be null)
   * @return true if the call is like "X/X" or "X|X"; one of the two alleles can be missing (e.g. "X/.")
   */
  public static boolean isValidCall(@Nullable String call) {
    if (StringUtils.isBlank(call)) {
      return false;
    }
    Matcher m = sf_validCallPattern.matcher(call);
    if (!m.matches()) {
      return false;
    }
    if (sf_missingAllele.equals(m.group(1))) {
      return m.group(2) != null && !sf_missingAllele.equals(m.group(2));
    }
    return true;
  }

  /**
   * Checks whether the call is heterozygous, e.g. two different alleles.
   * @param call a SNP call
   * @return true if there are two different alleles in the call (a missing allele is not an allele)
   */
  public static boolean isHetCall(@Nullable String call) {
    if (StringUtils.isBlank(call)) {
      return false;
    }
    Matcher m = sf_validCallPattern.matcher(call);
    if (m.find()) {
      if (m.group(2) == null || sf_missingAllele.equals(m.group(1)) || sf_missingAllele.equals(m.group(2))) {
        return false;
      }
      return !Objects.equals(m.group(1), m.group(2));
    }
    return false;
  }
}
