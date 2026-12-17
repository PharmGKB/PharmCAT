package org.pharmgkb.pharmcat.util;

import java.io.BufferedReader;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Set;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.pharmgkb.common.util.PathUtils;
import org.pharmgkb.pharmcat.definition.DefinitionReader;
import org.pharmgkb.pharmcat.definition.model.NamedAllele;
import org.pharmgkb.pharmcat.phenotype.PhenotypeMap;
import org.pharmgkb.pharmcat.phenotype.model.GenePhenotype;
import org.pharmgkb.pharmcat.reporter.MessageHelper;
import org.pharmgkb.pharmcat.reporter.PgkbGuidelineCollection;
import org.pharmgkb.pharmcat.reporter.model.MessageAnnotation;

import static org.junit.jupiter.api.Assertions.assertDoesNotThrow;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;


/**
 * This is a JUnit test for {@link DataManager}.
 */
class DataManagerTest {

  @Test
  void validatePlusUsage_cyp2d6() {
    assertDoesNotThrow(() -> DataManager.validatePlusUsage("CYP2D6",
        List.of("*1", "*2x2", "*36 + *10", "*13 + *68x2 + *4")));
    assertThrows(IllegalStateException.class, () -> DataManager.validatePlusUsage("CYP2D6", List.of("*36+*10")));
    assertThrows(IllegalStateException.class, () -> DataManager.validatePlusUsage("CYP2D6", List.of("*36 +*10")));
    assertThrows(IllegalStateException.class, () -> DataManager.validatePlusUsage("CYP2D6", List.of("*36  + *10")));
    // 2nd "+" is wrong
    assertThrows(IllegalStateException.class,
        () -> DataManager.validatePlusUsage("CYP2D6", List.of("*13 + *68x2+*4")));
  }

  @Test
  void validatePlusUsage_ugt1a1() {
    assertDoesNotThrow(() -> DataManager.validatePlusUsage("UGT1A1", List.of("*1", "*80", "*80+*28", "*80+*37")));
    assertThrows(IllegalStateException.class, () -> DataManager.validatePlusUsage("UGT1A1", List.of("*80 + *28")));
    assertThrows(IllegalStateException.class, () -> DataManager.validatePlusUsage("UGT1A1", List.of("*80+ *28")));
  }

  @Test
  void validatePlusUsage_otherGenes() {
    // "+" that is part of a variant name is fine
    assertDoesNotThrow(() -> DataManager.validatePlusUsage("DPYD", List.of("c.1905+1G>A (*2A)")));
    assertDoesNotThrow(() -> DataManager.validatePlusUsage("CFTR", List.of("711+3A->G", "3849+10kbC->T")));
    assertDoesNotThrow(() -> DataManager.validatePlusUsage("MT-RNR1", List.of("m.961T>del+Cn")));
    // but joining star alleles is not
    assertThrows(IllegalStateException.class, () -> DataManager.validatePlusUsage("CYP2C19", List.of("*2+*17")));
    assertThrows(IllegalStateException.class, () -> DataManager.validatePlusUsage("CYP2C19", List.of("*2 + *17")));
  }

  @Test
  void validatePlusUsage_bundledData() throws Exception {
    for (GenePhenotype gp : new PhenotypeMap().getGenePhenotypes()) {
      DataManager.validatePlusUsage(gp.getGene(), gp.getHaplotypes().keySet());
    }
    DefinitionReader definitionReader = new DefinitionReader();
    for (String gene : definitionReader.getGenes()) {
      DataManager.validatePlusUsage(gene, definitionReader.getDefinitionFile(gene).getNamedAlleles().stream()
          .map(NamedAllele::getName)
          .toList());
    }
  }


  @Test
  void validateGuidanceSources_bundledData() throws Exception {
    assertDoesNotThrow(() -> DataManager.validateGuidanceSources(new PgkbGuidelineCollection()));
  }

  @Test
  void validateGuidanceSources_unknownObjCls(@TempDir Path tempDir) throws Exception {
    // the bundled data, with one guideline using the object type's old display name
    String json = Files.readString(PgkbGuidelineCollection.GUIDANCE_DATA_PATH)
        .replaceFirst("\"objCls\": \"GuidelineAnnotation\"", "\"objCls\": \"Guideline Annotation\"");
    Path file = tempDir.resolve(PgkbGuidelineCollection.PRESCRIBING_GUIDANCE_FILE_NAME);
    Files.writeString(file, json);

    IllegalStateException ex = assertThrows(IllegalStateException.class,
        () -> DataManager.validateGuidanceSources(new PgkbGuidelineCollection(file)));
    assertTrue(ex.getMessage().endsWith(" Guideline Annotation"), ex.getMessage());
  }

  @Test
  void listHiddenMessages_bundledData() throws Exception {
    MessageAnnotation[] messages;
    try (BufferedReader reader = Files.newBufferedReader(
        PathUtils.getPathToResource("org/pharmgkb/pharmcat/reporter/" + MessageHelper.MESSAGES_JSON_FILE_NAME))) {
      messages = DataSerializer.GSON.fromJson(reader, MessageAnnotation[].class);
    }
    assertEquals(Set.of(
            "\"CYP2C19 *1/*2 rs58973490, rs12769205 warning\" hides \"CYP2C19 *1/*2 rs58973490 warning \"",
            "\"CYP2C19 *1/*2 rs58973490, rs12769205 warning\" hides \"CYP2C19 *1/*2 rs12769205 warning\"",
            "\"CYP2C19 *2/*38 rs58973490, rs12769205 warning\" hides \"CYP2C19 *2/*38 rs58973490 warning\"",
            "\"CYP2C19 *2/*38 rs58973490, rs12769205 warning\" hides \"CYP2C19 *2/*38 rs12769205 warning\""),
        Set.copyOf(DataManager.listHiddenMessages(List.of(messages))));
  }
}
