package org.pharmgkb.pharmcat.util;

import java.util.List;
import org.junit.jupiter.api.Test;
import org.pharmgkb.pharmcat.definition.DefinitionReader;
import org.pharmgkb.pharmcat.definition.model.NamedAllele;
import org.pharmgkb.pharmcat.phenotype.PhenotypeMap;
import org.pharmgkb.pharmcat.phenotype.model.GenePhenotype;

import static org.junit.jupiter.api.Assertions.assertDoesNotThrow;
import static org.junit.jupiter.api.Assertions.assertThrows;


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
}
