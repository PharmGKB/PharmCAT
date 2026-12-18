## [3.5.1](https://github.com/PharmGKB/PharmCAT/compare/v3.5.0...v3.5.1) (2026-12-18)

### Bug Fixes

* **phenotyper:** correct the activity score warning for outside calls ([1fe1a51](https://github.com/PharmGKB/PharmCAT/commit/1fe1a513da1e0ca6a4d1c38b6db020d5983f195f))
* **preprocessor:** fix indentation for input basename parsing ([d1b467b](https://github.com/PharmGKB/PharmCAT/commit/d1b467be0e0dfa96318fbfefa3468a59c3973755))
* **reporter:** populate diplotypeKey for outside calls with diplotypes ([dd2d8d4](https://github.com/PharmGKB/PharmCAT/commit/dd2d8d4a5052d5f31e1878ae8f9e40ddf412df42))

## [3.5.0](https://github.com/PharmGKB/PharmCAT/compare/v3.4.0...v3.5.0) (2026-12-18)

### Features

* **data:** update data, with APOE and new CYP2C19 alleles and warnings ([d6c5289](https://github.com/PharmGKB/PharmCAT/commit/d6c5289c29efc69c2a8acffbec4f334f93262439)), closes [#243](https://github.com/PharmGKB/PharmCAT/issues/243)
* **pharmcat:** handle a single allele or partial genotype on a chromosome that always has two copies ([75f2c28](https://github.com/PharmGKB/PharmCAT/commit/75f2c28f004279ed9928ca7ad49c83d6f7904011))
* **preprocessor:** keep every ALT allele and set the PCATxCONFLICT filter when the records for a position cannot be combined ([5b2b908](https://github.com/PharmGKB/PharmCAT/commit/5b2b9084b4882586692d0eb28c8091eb7e709a26))

### Bug Fixes

* add a way to determine how the distribution is packaged ([045120a](https://github.com/PharmGKB/PharmCAT/commit/045120a8cfc465baa4457b24fe86e887bb2aafb3))
* fix allele names in Outside-Call-Format docs ([27ea1bc](https://github.com/PharmGKB/PharmCAT/commit/27ea1bcd6d872ba664301651584030375a7031f7)), closes [#242](https://github.com/PharmGKB/PharmCAT/issues/242)
* recommend bcftools 1.25 ([135d0eb](https://github.com/PharmGKB/PharmCAT/commit/135d0eb84cd995657545f4705990baa4c5cb383d))
* **data:** fail data update if "+" usage in allele names changes ([f2596d3](https://github.com/PharmGKB/PharmCAT/commit/f2596d30d485c149661699d7c7ea388fe3dd9f6c)), closes [#242](https://github.com/PharmGKB/PharmCAT/issues/242)
* **data:** warn instead of failing on a named allele with more than one wobble ([e9fa863](https://github.com/PharmGKB/PharmCAT/commit/e9fa86388fb7a3ebc7869d10d41d8ff341b82b52))
* **namedAlleleMatcher:** decide chrX ploidy per gene from how its genotypes are written ([ed5be0b](https://github.com/PharmGKB/PharmCAT/commit/ed5be0b6157f5dee6c81c6d4c9ed66e5a159550e))
* **namedAlleleMatcher:** decide ploidy from the chromosome and treat a haploid GT as partial ([4f76037](https://github.com/PharmGKB/PharmCAT/commit/4f76037362888a9d3590e5858925d4f6c48714dd))
* **namedAlleleMatcher:** do not call a gene that has a variant in a genotype with more than two alleles ([1bf350e](https://github.com/PharmGKB/PharmCAT/commit/1bf350ef535a7ad58e6c790d10828037c19fde43))
* **namedAlleleMatcher:** fail fast if message is not found ([feaf498](https://github.com/PharmGKB/PharmCAT/commit/feaf498c707a7c151be73011392d3d27eb0c8c1a))
* **namedAlleleMatcher:** fix the missing AMP Tier 1 position warning ([bce11a4](https://github.com/PharmGKB/PharmCAT/commit/bce11a4e20cc8f1b7d57274ee88d46ec305bd52e))
* **namedAlleleMatcher:** handle more than one record for a position the way the preprocessor does ([903e366](https://github.com/PharmGKB/PharmCAT/commit/903e366a9ca2bfd3ea31771197b82f6b33064d16))
* **namedAlleleMatcher:** read a later copy of a repeated record when the first was discarded ([db67b69](https://github.com/PharmGKB/PharmCAT/commit/db67b6962d6eee01ca607c663a81d7c487199766))
* **namedAlleleMatcher:** score wobbles the same way when finding combinations ([4a0d4f2](https://github.com/PharmGKB/PharmCAT/commit/4a0d4f25a3aed2555f1785dbf1c320303ef667b5))
* **phenotyper:** normalize "+" in CYP2D6 and UGT1A1 outside calls ([2dc2fd8](https://github.com/PharmGKB/PharmCAT/commit/2dc2fd8fa1fe7f0b7171c096ce8a20e665d3e9e7)), closes [#242](https://github.com/PharmGKB/PharmCAT/issues/242)
* **phenotyper:** strip CYP2D6 sub-alleles in tandem arrangements and combinations ([92abad6](https://github.com/PharmGKB/PharmCAT/commit/92abad6dc9966cf71f217c2b2f0b48253f3e13b3)), closes [#242](https://github.com/PharmGKB/PharmCAT/issues/242)
* **preprocessor:** check each file's own samples in preprocess_multiple_files ([a42ace4](https://github.com/PharmGKB/PharmCAT/commit/a42ace47819ba76ccbfa615fc08da40a6811f079))
* **preprocessor:** don't silently swallow PharmCAT failures with no stderr ([c409289](https://github.com/PharmGKB/PharmCAT/commit/c40928971bc048fce830e918251017255bce1211))
* **preprocessor:** fill in missing ALT alleles with missing genotypes ([9447d0f](https://github.com/PharmGKB/PharmCAT/commit/9447d0f2485d85fd3b14fb34143096311b574595)), closes [#240](https://github.com/PharmGKB/PharmCAT/issues/240)
* **preprocessor:** fix check_max_processes on Windows and its verbose notice ([dbebfac](https://github.com/PharmGKB/PharmCAT/commit/dbebfac2e6c8c18eb523d1973ca0116333e4361e))
* **preprocessor:** keep a haploid chrX sample haploid when filling in reference ([a82d7e9](https://github.com/PharmGKB/PharmCAT/commit/a82d7e9f6ca1c9a1cf554d15575b0bfdd9f572d8))
* **preprocessor:** keep each sample's number of alleles when the records for a position are joined ([e9e41ed](https://github.com/PharmGKB/PharmCAT/commit/e9e41edaf0cf2326050eeaf7873b123c8c8fc9d9))
* **preprocessor:** keep each sample's phasing when the records for a position are joined ([eef768a](https://github.com/PharmGKB/PharmCAT/commit/eef768a2f3664ddffa80b124f13202770c7377db)), closes [#221](https://github.com/PharmGKB/PharmCAT/issues/221)
* **preprocessor:** keep missing alleles missing when completing multi-allelic positions ([4c01562](https://github.com/PharmGKB/PharmCAT/commit/4c01562322b5f2186e7707dddb8fdaae43d95b34)), closes [#240](https://github.com/PharmGKB/PharmCAT/issues/240)
* **preprocessor:** rewrite a genotype that cannot be combined at an INDEL position ([64b9aba](https://github.com/PharmGKB/PharmCAT/commit/64b9abae768d40840532be546d5f5c20e7c676fb))
* **preprocessor:** use a record that is given more than once only once ([1ea918b](https://github.com/PharmGKB/PharmCAT/commit/1ea918b5ff7df4e49ea8a779ee6d6336c6540d92))
* **reporter:** do not mention a matched genotype in the missing positions note of a gene that is not called ([c2a8569](https://github.com/PharmGKB/PharmCAT/commit/c2a856949a7a6bec1e451b5e2843e849587be4a0))
* **reporter:** label IFNL3 alleles as variants ([5c4a20f](https://github.com/PharmGKB/PharmCAT/commit/5c4a20fc4e642745f9adaa65bed05c2729244b68))

### Performance Improvements

* **preprocessor:** compress the joined records once when their genotypes are fixed ([6271e10](https://github.com/PharmGKB/PharmCAT/commit/6271e10d9a7add3e2b881f4074ba7ebdadb569e9))

## [3.4.0](https://github.com/PharmGKB/PharmCAT/compare/v3.3.0...v3.4.0) (2026-07-14)

### Features

* **data:** update from PharmVar ([8ff5870](https://github.com/PharmGKB/PharmCAT/commit/8ff5870fa5ad6e80d5cc84b3622bcd51c096e1ca))

### Bug Fixes

* recommend bcftools 1.24 ([adfef81](https://github.com/PharmGKB/PharmCAT/commit/adfef81d5b8d69d72c287ca31cae0daf0ada955c))
* **reporter:** fix bug when >1 phenotype applies to a single gene ([c0e5a1f](https://github.com/PharmGKB/PharmCAT/commit/c0e5a1fc5fabdc6dcdede9c3c929eb96061a951a))

## [3.3.0](https://github.com/PharmGKB/PharmCAT/compare/v3.2.0...v3.3.0) (2026-07-10)

### Features:

* **data:** update data from ClinPGx ([af8b4577](https://github.com/PharmGKB/PharmCAT/commit/af8b4577))

### Bug Fixes

* **preprocessor:** handle unquoted Java version string from Bioconda (#230) ([0b1d0fe2](https://github.com/PharmGKB/PharmCAT/commit/0b1d0fe2)).  Thanks, @rkmishra3893!
* **preprocessor:** correct _is_phased() early return and prevent KeyError on duplicate variants (#222) ([67e36690](https://github.com/PharmGKB/PharmCAT/commit/67e36690)). Thanks, @haoyu-haoyu!
* **preprocessor:** quick fix to not crash due to unordered symbolic structural variants (#225) ([76360022](https://github.com/PharmGKB/PharmCAT/commit/76360022))
* **preprocessor:** fix bug when running pipeline on a directory (#229) ([b67ebb0a](https://github.com/PharmGKB/PharmCAT/commit/b67ebb0a))
* **preprocessor:** don't display ambiguity warning if gene is effectively phased (#219) ([1767da4e](https://github.com/PharmGKB/PharmCAT/commit/1767da4e))
* **preprocessor:** use long form for bcftools -W to support v1.18 ([7b075811](https://github.com/PharmGKB/PharmCAT/commit/7b075811))
* **preprocessor:** update versions of htslib/bcftools dependencies ([bf2ab5b4](https://github.com/PharmGKB/PharmCAT/commit/bf2ab5b4))


## [3.2.0](https://github.com/PharmGKB/PharmCAT/compare/v3.1.1...v3.2.0) (2026-02-25)

### Features

* **data:** update data from PharmVar and ClinPGx ([1b37164](https://github.com/PharmGKB/PharmCAT/commit/1b3716464dbcc09e96efa1392b1ed065b947374f))
* **namedAlleleMatcher:** support handling repeat wobbles (NUDT15) ([4964ee7](https://github.com/PharmGKB/PharmCAT/commit/4964ee71b113345524caa5fe217a864fc6f7ac4e))

### Bug Fixes

* **data:** update data from ClinPGx ([b7a487a](https://github.com/PharmGKB/PharmCAT/commit/b7a487ac8c01dc71e62a0f4c597468c79800e08b))

## [3.1.1](https://github.com/PharmGKB/PharmCAT/compare/v3.1.0...v3.1.1) (2025-11-19)

### Bug Fixes

* **data:** update data for DPWG recommendations ([ced94ca](https://github.com/PharmGKB/PharmCAT/commit/ced94ca04ee1a67000b1dec312c7d73fb57c510c))
* **namedAlleleMatcher:** support no call from outside calls ([eef9fe4](https://github.com/PharmGKB/PharmCAT/commit/eef9fe4f8ca8f5d91e3cba4b36becfab0fd83978)), closes [#204](https://github.com/PharmGKB/PharmCAT/issues/204)

## [3.1.0](https://github.com/PharmGKB/PharmCAT/compare/v3.0.1...v3.1.0) (2025-11-11)

### Features

* add square icon to fetch file ([a8c9fef](https://github.com/PharmGKB/PharmCAT/commit/a8c9feffee570c60c94786fa2c962e963410fa86))
* adjust DPYD recommendations for DPWG guidelines ([3d7c4a8](https://github.com/PharmGKB/PharmCAT/commit/3d7c4a80f3c5632d52004ed17378618931b2fece))
* removal of DPWG-specific phenotypes and functions ([bd22137](https://github.com/PharmGKB/PharmCAT/commit/bd22137184d7b902f0ad144ed692704bff29c347))
* **namedAlleleMatcher:** support suballeles to work around ambiguous core alleles ([6d6f272](https://github.com/PharmGKB/PharmCAT/commit/6d6f272e3ea465f5a539e22e506fe9cf33682214))

### Bug Fixes

* fix class import ([e3b0f04](https://github.com/PharmGKB/PharmCAT/commit/e3b0f04033c58f4da2bb65d526efe7b20f94727e))
* fix failing tests ([3843d8d](https://github.com/PharmGKB/PharmCAT/commit/3843d8d7c3815f2a6890a474a54315a3dde655e6))
* fix unit test for checking DPWG phenotype assignment ([dfdfc3e](https://github.com/PharmGKB/PharmCAT/commit/dfdfc3ec047e97216280fe1ca1896893f4177eda))
* update DPYD unit tests for new DPWG function assignment ([3a99eb5](https://github.com/PharmGKB/PharmCAT/commit/3a99eb5d8699dc1c386431449a808ff08106c8df))
* update for ClinPGx ([652a5b8](https://github.com/PharmGKB/PharmCAT/commit/652a5b84de1cd0a858701605b106c640555c53a1))
* update for ClinPGx ([5c9e65a](https://github.com/PharmGKB/PharmCAT/commit/5c9e65ac2cc62c045d0f4bc9e6584e838e8b7338))
* **data:** update data ([8c85b47](https://github.com/PharmGKB/PharmCAT/commit/8c85b474cf0f1a6ae94e6eab09f2dc83716e4f08))
* **data:** update data from PharmVar and ClinPGx ([27bceed](https://github.com/PharmGKB/PharmCAT/commit/27bceed5482eb5c5e13ea024a8baa59b30ac41bc))
* **data:** update to latest CPIC data ([7767b0a](https://github.com/PharmGKB/PharmCAT/commit/7767b0af2238d025bf9f6715a50ab4578fe3f97f))
* **namedAlleleMatcher:** add flag (-g) to only call specified genes ([3e8f042](https://github.com/PharmGKB/PharmCAT/commit/3e8f042e176a67fc6ab2b18599d622c5cd76fb47))
* **namedAlleleMatcher:** fix bug with calling combinations related to removing subsets ([bf70e9f](https://github.com/PharmGKB/PharmCAT/commit/bf70e9f1e696330d842967065bb44892e9d50675))
* **namedAlleleMatcher:** fix DPYD calling when data is effectively phased or has phase sets ([cf75f24](https://github.com/PharmGKB/PharmCAT/commit/cf75f2429ffa3aa327e63bade57a9a5690e81898)), closes [#209](https://github.com/PharmGKB/PharmCAT/issues/209)
* **namedAlleleMatcher:** fix handling of -bf in BatchPharmCAT ([f082289](https://github.com/PharmGKB/PharmCAT/commit/f0822897eb6127048c0fad19a859167c874476e9))
* **namedAlleleMatcher:** fix how partials are added to combinations ([fe927f2](https://github.com/PharmGKB/PharmCAT/commit/fe927f23ece4df6cd6ef43f27569b31306038e57))
* **namedAlleleMatcher:** fix partials handling in DPYD ([15dd9f1](https://github.com/PharmGKB/PharmCAT/commit/15dd9f1859b12b92964f0be6641c2be61a13f17d))
* **namedAlleleMatcher:** fixed regression in scoring ([0c6d59e](https://github.com/PharmGKB/PharmCAT/commit/0c6d59e092a8d90d5dde142a892f02e0c2468846))
* **preprocessor:** add back accidentally deleted function ([74c4098](https://github.com/PharmGKB/PharmCAT/commit/74c40982e7b500a2deb86c76692ea3ae5878466e))
* **preprocessor:** add support for BCF ([abebc39](https://github.com/PharmGKB/PharmCAT/commit/abebc3921950811a0f5297848162bdb4c1269060)), closes [#212](https://github.com/PharmGKB/PharmCAT/issues/212)
* **preprocessor:** BCF files cannot be gVCF ([628a964](https://github.com/PharmGKB/PharmCAT/commit/628a964462f2ad2cedc0edfa9a8dc42b520bb8e6))
* **preprocessor:** improve error message ([cc117c6](https://github.com/PharmGKB/PharmCAT/commit/cc117c6a9fd543cef4053a548cff8755a46c18d7))
* **reporter:** add "Section IV" label to disclaimer section ([d6b3e5b](https://github.com/PharmGKB/PharmCAT/commit/d6b3e5b93bd6c11b38add672c9ef693ff95c6457))
* **reporter:** add drug tags to Section I ([881b416](https://github.com/PharmGKB/PharmCAT/commit/881b416b2f6779d67f76cb6ca936d288466ed669)), closes [#213](https://github.com/PharmGKB/PharmCAT/issues/213)
* **reporter:** correctly print allele ([d3c48b9](https://github.com/PharmGKB/PharmCAT/commit/d3c48b9c2b685be13d4a34b1e10858490d9f65e1))
* **reporter:** expose inferredSourceDiplotypes ([aea6cd9](https://github.com/PharmGKB/PharmCAT/commit/aea6cd99bb79bbc11ee093721b84e3cb97b37169))
* **reporter:** fix wrapping in section 2 to keep table within bounds ([f21fc78](https://github.com/PharmGKB/PharmCAT/commit/f21fc7877a06945b59477148245a290dcb1eeb91))
* **reporter:** more fine grained controls for what metadata to export ([a97375a](https://github.com/PharmGKB/PharmCAT/commit/a97375ac231360d83455a19835d60437f4464b14))
* **reporter:** tweak report title to include sample id ([39db498](https://github.com/PharmGKB/PharmCAT/commit/39db49875331b2e036db08d247406b709d6d9ed1))
* **tools:** add pivot column hint ([2d563a1](https://github.com/PharmGKB/PharmCAT/commit/2d563a187305fa4f25664a91b332c1f79d9d6a3b))
* **tools:** add support for calculating phenotype stats ([989f420](https://github.com/PharmGKB/PharmCAT/commit/989f4200f375b7b74b8087341b4d79ad1e5fb6db))
* **tools:** add tool to merge reports ([8c3e25a](https://github.com/PharmGKB/PharmCAT/commit/8c3e25a6dd352a0419cf31cb22211dcc0a653b0d))
* **tools:** handle blank lines gracefully ([c09c811](https://github.com/PharmGKB/PharmCAT/commit/c09c81166e9d9b4b90ee989a7d3a63fbdd29fa3b))
* **tools:** improve support for compressed files ([1f0c693](https://github.com/PharmGKB/PharmCAT/commit/1f0c693de23e5b4aec9e64fe5a12f2b36afd6cc0))
* **tools:** support mixing results with and without sample id ([7b36957](https://github.com/PharmGKB/PharmCAT/commit/7b36957d9769df587a5feda8e7ed0021f28f8c11))

## [3.0.1](https://github.com/PharmGKB/PharmCAT/compare/v3.0.0...v3.0.1) (2025-05-16)

### Bug Fixes

* **data:** update to PharmVar 6.2.5 ([745cd9f](https://github.com/PharmGKB/PharmCAT/commit/745cd9f8a8868c07f809bcf26f93580809c9a848))
* **dockstore:** add absent_to_ref and unspecified_to_ref flags ([0cb8e32](https://github.com/PharmGKB/PharmCAT/commit/0cb8e32a72abd8e0124888ab665865cf1052587e))
* **namedAlleleMatcher:** fix reading AD data in multisample files ([a765e3c](https://github.com/PharmGKB/PharmCAT/commit/a765e3ce30fdf726c10ddbe16197f099e454a89e))

## [3.0.0](https://github.com/PharmGKB/PharmCAT/compare/v2.15.5...v3.0.0) (2025-04-17)

### ⚠ BREAKING CHANGES

* **preprocessor:** reorganize preprocessor, rename package
* **namedAlleleMatcher:** combination calls will now always return all possible diplotypes,
not just the highest scoring diplotypes.
* **reporter:** the "wildtypeAllele" property is renamed to "referenceAllele" to better match existing terminology.
This can be found in both *.phenotype.json and *.report.json files.
* **reporter:** if any reporter output format is requested, all desired formats must be specified.
The old behavior always produced HTML format, and requested formats were additional.
The new behavior only applies if any format is requested.  If nothing is requested, it still defaults to producing HTML.

For example, if `-reporterJson` is specifed, the new behavior only produces JSON format.
The old behavior would have produced HTML and JSON.

To get the same output as before, use `-reporterJson -reporterHtml`.

### Features

* **namedAlleleMatcher:** add support for Phased Sets ([e731aaf](https://github.com/PharmGKB/PharmCAT/commit/e731aafa8b4018c764a2039d3671e2c31fec0073)), closes [#175](https://github.com/PharmGKB/PharmCAT/issues/175)
* **namedAlleleMatcher:** add support for specifying diplotype priority for unphased data and required positions ([c29b2ad](https://github.com/PharmGKB/PharmCAT/commit/c29b2ada0e6a6e6f495c2f8db99d215e62b92d7b))
* **reporter:** add support for passing sample metadata to reporter ([1e000ed](https://github.com/PharmGKB/PharmCAT/commit/1e000ed588d5511df8740e052920a669edc601a1))
* **reporter:** finalize call-only tsv reporter ([a2d20f9](https://github.com/PharmGKB/PharmCAT/commit/a2d20f9064c8feed216a08ffc264a02b2f803bae))

### Bug Fixes

* default to one CPU core if -cp is not specified ([23fc729](https://github.com/PharmGKB/PharmCAT/commit/23fc729cde1da181c71d9dbb46b51230a82f633f))
* **data:** update data ([453a009](https://github.com/PharmGKB/PharmCAT/commit/453a009004c82c55d6957c59c89ac0c7a482f758))
* **namedAlleleMatcher:** add GSON tags to SampleAllele ([e6797b6](https://github.com/PharmGKB/PharmCAT/commit/e6797b67876e3b41d100ddd8d5ebcae252f1ffc3))
* **namedAlleleMatcher:** add more metadata to definition files ([36d60a3](https://github.com/PharmGKB/PharmCAT/commit/36d60a33069a4e728f5307a4c8eb5611bcba81cb))
* **namedAlleleMatcher:** add warning if AMP Tier 1 requirements are not met ([6d187fa](https://github.com/PharmGKB/PharmCAT/commit/6d187fa55069d5e8148c91696f4f57ae7c147d85))
* **namedAlleleMatcher:** don't print duplication warnings for cases dealt by preprocessor ([5ff5649](https://github.com/PharmGKB/PharmCAT/commit/5ff5649f2c40983973a3960de264b1ef2891e080))
* **namedAlleleMatcher:** don't transform combination calls from outside calls ([8a6263f](https://github.com/PharmGKB/PharmCAT/commit/8a6263f3baf5559952d9fb7194d28f52946a070b))
* **namedAlleleMatcher:** fix how effectively phased is calculated for PS alleles ([db2e10a](https://github.com/PharmGKB/PharmCAT/commit/db2e10a12cdb26602c1aa35dbcb272cf16d45d8a))
* **namedAlleleMatcher:** improve combination calling ([c16fd5c](https://github.com/PharmGKB/PharmCAT/commit/c16fd5ccb0d12d4d3ab0eafb6ddd2c97a6debac9))
* **namedAlleleMatcher:** improve handling of partial missing allele in VCF ([fe67d80](https://github.com/PharmGKB/PharmCAT/commit/fe67d803d22e4ccbe479553278551f1fbe7441ec))
* **namedAlleleMatcher:** improve support for finding partials in unphased data ([402a670](https://github.com/PharmGKB/PharmCAT/commit/402a670d107da432ed505e87d4975ca4ef6c0858))
* **namedAlleleMatcher:** update unphased diplotype priority behavior to handle missing positions ([32e474e](https://github.com/PharmGKB/PharmCAT/commit/32e474eb58f1c4e68614e722f1aaf7d4d384a629))
* **pharmcat:** add -sm parameter to pipeline ([851cfd6](https://github.com/PharmGKB/PharmCAT/commit/851cfd66894b5c4f83d839da9b66e2b55df7c920))
* **pharmcat:** convert relative paths to absolute paths to make sure we can get parent directory ([cf3bf7e](https://github.com/PharmGKB/PharmCAT/commit/cf3bf7ebdcc8d96f3c51f2d450707f38c87ee0a8)), closes [#202](https://github.com/PharmGKB/PharmCAT/issues/202)
* **pharmcat:** support phase sets in lowest function genes ([7e9cf0c](https://github.com/PharmGKB/PharmCAT/commit/7e9cf0ca3ed8c817a9625b5f10b6c8c05f068da1))
* **preprocessor:** fix region handling for multisample vcf ([4510b7c](https://github.com/PharmGKB/PharmCAT/commit/4510b7cf14804d11b27e441b7cbd0b55bc113550))
* **preprocessor:** reorganize preprocessor, rename package ([eb6ffca](https://github.com/PharmGKB/PharmCAT/commit/eb6ffcae4a9c3de37f46bfd22f906888cb324648))
* **reporter:** add call-only tsv reporter ([420b48a](https://github.com/PharmGKB/PharmCAT/commit/420b48a1d74e7e19ed4ce60a2bc291257be5793c))
* **reporter:** add debug support to tsv report ([1436926](https://github.com/PharmGKB/PharmCAT/commit/1436926af67c9088d688b4241c5713ad8ceaa88a))
* **reporter:** add phase set info to output ([ee4613b](https://github.com/PharmGKB/PharmCAT/commit/ee4613bea4019122b75a9fe7a9a583911ed2616d))
* **reporter:** change "n/a" phenotype for unknown activity score diplotypes to "Indeterminate" ([65d9661](https://github.com/PharmGKB/PharmCAT/commit/65d96614e40c21d2a554cbafe55c38d29ed26c88))
* **reporter:** don't display phenotype for collapsed lowest function genes ([4c5a693](https://github.com/PharmGKB/PharmCAT/commit/4c5a69307a798612925caacec8756daa512d6be6))
* **reporter:** fix test case that splits strings with trailing whitespace ([4763c94](https://github.com/PharmGKB/PharmCAT/commit/4763c94d438b9d9d8d0394aafe5626a0e54d0008))
* **reporter:** rename wild-type allele to reference allele ([a77fb38](https://github.com/PharmGKB/PharmCAT/commit/a77fb38a42b0e8ad6b53bc829fe3675ff0d5632a))
* **reporter:** update wording in report for genotypes that have no recommendation ([ec43af7](https://github.com/PharmGKB/PharmCAT/commit/ec43af7041029243f219c83546cef6601d0bb07d))
* **utils:** add utils for generating frequency stats ([2b8815b](https://github.com/PharmGKB/PharmCAT/commit/2b8815b0484c23ca23f74389d760b28a7e6128a1))
* **utils:** add wrapper for, and rename allele frequency tool ([d19608d](https://github.com/PharmGKB/PharmCAT/commit/d19608dcfe08e238f3c40d423932a66da9997713))
* **utils:** improve json2tsv_pharmcat.py ([37accc8](https://github.com/PharmGKB/PharmCAT/commit/37accc82a802a4d2560ef295b4f99dd07df2e24c))

### Performance Improvements

* **utils:** cache version lookup ([7966dea](https://github.com/PharmGKB/PharmCAT/commit/7966dea9b740b7e1d3cd70de3030e49a615051a4))

## [2.15.5](https://github.com/PharmGKB/PharmCAT/compare/v2.15.4...v2.15.5) (2024-11-13)

### Bug Fixes

* update pharmcat_regions.bed on data update ([8911fa1](https://github.com/PharmGKB/PharmCAT/commit/8911fa1c4eb5dc1a295464483b492b28f12ed076))
* **data:** update data ([f429762](https://github.com/PharmGKB/PharmCAT/commit/f429762f69641546dcc5842bacd972e7e30d64c8))
* **preprocessor:** add a check and test on the GVCFBlock comment in the gVCF header lines ([76b31dd](https://github.com/PharmGKB/PharmCAT/commit/76b31dd4e075f5abdc82dc5883d45fc4bc08a684))
* **preprocessor:** add a function to fill up homozygous reference genotypes ([f302af6](https://github.com/PharmGKB/PharmCAT/commit/f302af65bc956922b310dca344df0fa9e2cf7738))
* **preprocessor:** add back --missing-to-ref ([fad76c9](https://github.com/PharmGKB/PharmCAT/commit/fad76c9776411a6bb735c910f8d5ab8d94a4ebd0))
* **preprocessor:** check whether the index file exists before indexing the uniallelic position VCF ([d2078f0](https://github.com/PharmGKB/PharmCAT/commit/d2078f0062bc6f18d81a362f72ac17a5e19fbc00))
* **preprocessor:** improve the check on the gVCF END block ([6854ec3](https://github.com/PharmGKB/PharmCAT/commit/6854ec3d7cd51982cfa8b712ed1286f3381d4472)), closes [#199](https://github.com/PharmGKB/PharmCAT/issues/199)
* **preprocessor:** make search path precedence count ([1b5754d](https://github.com/PharmGKB/PharmCAT/commit/1b5754d02095e80558b672fc3cacc4854c84f8f2))
* **preprocessor:** matching pattern for GVCFBlock in the header ([6509882](https://github.com/PharmGKB/PharmCAT/commit/6509882af82ff2225445ea54a216aeedb1b455fb))
* **preprocessor:** only retrieve regions to extract once ([3964b13](https://github.com/PharmGKB/PharmCAT/commit/3964b1384e5439827afdb920e4b4a82556c36a0c))
* **preprocessor:** remove -refRegion argument from preprocessor ([5331c2b](https://github.com/PharmGKB/PharmCAT/commit/5331c2b0dd1f2538763dc7fb5fd598698b58fe89))
* **preprocessor:** replace the "--missing-to-ref" functionality with two separate functions, --absent-to-ref and --unspecified-to-ref. ([98f7559](https://github.com/PharmGKB/PharmCAT/commit/98f7559fac37d0260b6309701544c2c70366fdd5))
* **preprocessor:** simplifies the check on sex chromosome haploidy ([90a0306](https://github.com/PharmGKB/PharmCAT/commit/90a030656b8c110beb399786af90b8987b8f17b0))

## [2.15.4](https://github.com/PharmGKB/PharmCAT/compare/v2.15.3...v2.15.4) (2024-10-15)

### Bug Fixes

* bump version for Dockerhub fix ([3ab49f3](https://github.com/PharmGKB/PharmCAT/commit/3ab49f386b4d0fbd8f616dbb9b8ff73b3d7cb562))

## [2.15.3](https://github.com/PharmGKB/PharmCAT/compare/v2.15.2...v2.15.3) (2024-08-28)

### Bug Fixes

* **data:** track singular variants ([fb1ebbd](https://github.com/PharmGKB/PharmCAT/commit/fb1ebbd13cc0376fbd62876d4a2eca07bd6373fc))
* **data:** update data ([c8100ec](https://github.com/PharmGKB/PharmCAT/commit/c8100ec878f6d0731ba9f1403f1a5ecb91061abb))
* **namedallelematcher:** fix permutation generation with mix of phased/unphased data ([2146db0](https://github.com/PharmGKB/PharmCAT/commit/2146db07f78724c92c375378cc98e8fbbe351e31))
* **phenotyper:** improve support for combinations in outside calls ([b1a6deb](https://github.com/PharmGKB/PharmCAT/commit/b1a6debd266e5ba65ea1dd05b6e5dd19a0c3beb8))
* **reporter:** fix limiting reports by source ([ac0c52e](https://github.com/PharmGKB/PharmCAT/commit/ac0c52e31c5026895200ee9d1914fb6076fb42bb))
* **reporter:** fix matching diplotype-specific recommendations ([11fc7b4](https://github.com/PharmGKB/PharmCAT/commit/11fc7b4a1d40f8ef015111c35887ca19f2c43103))
* **reporter:** take subsetting into account when calculating total genes ([6ef47cc](https://github.com/PharmGKB/PharmCAT/commit/6ef47ccb722897fc94b531229809074e57bda6ee))

## [2.15.2](https://github.com/PharmGKB/PharmCAT/compare/v2.15.1...v2.15.2) (2024-08-20)

### Bug Fixes

* **data:** fill in DPYD lookupkeys for DPWG ([90d587b](https://github.com/PharmGKB/PharmCAT/commit/90d587bc44215fce302dd64ef7b5a1d7f1ebd8f6))
* **tools:** gene regions for F5, CYP2D6, VKORC1, IFNL4 for research purposes ([5f0e6dd](https://github.com/PharmGKB/PharmCAT/commit/5f0e6dd26c0a9c2868ff43e28f7174e12a9ee5d9))
* **tools:** show the name of the sample whose result files are being processed ([8d6d1c8](https://github.com/PharmGKB/PharmCAT/commit/8d6d1c8f8201477fdf848f6db04bdae591832b0b))

## [2.15.1](https://github.com/PharmGKB/PharmCAT/compare/v2.15.0...v2.15.1) (2024-08-17)


### Bug Fixes

* do not require any base filename before the sample IDs ([7250db4](https://github.com/PharmGKB/PharmCAT/commit/7250db4e5a7812c5c9f99c4f3a542c37aeea711e))
* validate outside call diplotypes ([9c49fbc](https://github.com/PharmGKB/PharmCAT/commit/9c49fbc9ec7a81b8b314956574e59c1fea5ccd40))
* **data:** include missing CPIC metoprolol guidance ([b117835](https://github.com/PharmGKB/PharmCAT/commit/b1178357c05f2b2e9859280a8a801bd3b9630add))
* **subsetter:** fix bugs in subsetter ([683a361](https://github.com/PharmGKB/PharmCAT/commit/683a36100626f8bedbe9aa360adc0d16486e3955))

## [2.15.0](https://github.com/PharmGKB/PharmCAT/compare/v2.14.0...v2.15.0) (2024-08-06)


### Features

* **json2tsv:** report error when no allele definition json can be found ([03a8b1f](https://github.com/PharmGKB/PharmCAT/commit/03a8b1f63b2e42595b8cdefd7704848bb332c4f9))
* **phenotyper:** generate diplotype data ([ed4d03f](https://github.com/PharmGKB/PharmCAT/commit/ed4d03f57455e41023c23fc7ef9032fcdd2d381e))


### Bug Fixes

* fix haplotype name sorting ([f9888b0](https://github.com/PharmGKB/PharmCAT/commit/f9888b0efeb15b74956f3cc7656a8bdf7e2343a5))
* improve Subsetter ([971ba16](https://github.com/PharmGKB/PharmCAT/commit/971ba16b084b6e868c37df4e73412214e5492150))
* reduce data size ([5bdcc49](https://github.com/PharmGKB/PharmCAT/commit/5bdcc4907614f740c538185dea78f95407d19a21))
* **data:** update data ([a57b955](https://github.com/PharmGKB/PharmCAT/commit/a57b955b3f42e0786154093a437e74393f89b4c0))
* **json2tsv:** allow the script to find the allele definition jsons from wherever it is run ([03151ba](https://github.com/PharmGKB/PharmCAT/commit/03151ba667e4c8f3ef2e979466d0f2722a840972))
* **namedallelematcher:** avoid exceptions ([f4fe35a](https://github.com/PharmGKB/PharmCAT/commit/f4fe35ae5647af6b52c87aa4028e1d3c42f40cd6))
* **namedallelematcher:** fix handling of phased DPYD HapB3 alleles ([286b76d](https://github.com/PharmGKB/PharmCAT/commit/286b76d5c45b417d595593c317c1817b231742ee))
* **namedallelematcher:** make NamedAllele.structuralVariant a private property ([df68105](https://github.com/PharmGKB/PharmCAT/commit/df681056863284552f4408d678d0afc286de38f1))
* **namedallelematcher:** make sure cached properties are updated correctly ([ab1e194](https://github.com/PharmGKB/PharmCAT/commit/ab1e194bece9dedfde3c12e8abb15a292d7a83d5))
* **phenotyper:** fix typo in CYP2D6 activity value assignment and drug count ([36cc688](https://github.com/PharmGKB/PharmCAT/commit/36cc6882d00f1d0054c91815ab1f23f12bb30285))
* **phenotyper:** fix typo in two specific CYP2D6 diplotype activity score assignment ([cae0f8c](https://github.com/PharmGKB/PharmCAT/commit/cae0f8c6da998b0abc5ca2fc78aa7fa69767d600))
* **phenotyper:** use correct comparator ([4cf8cb2](https://github.com/PharmGKB/PharmCAT/commit/4cf8cb2540e1be2059f58646304f2b101e6ff8e3))
* **preprocessor:** resolve errors caused by similar sample names ([905b2c3](https://github.com/PharmGKB/PharmCAT/commit/905b2c38fca45643cc8bbf24adbf6b489de5cefe))
* **subsetter:** fix how numeric cells are handled in Excel ([bbaa135](https://github.com/PharmGKB/PharmCAT/commit/bbaa1356497c3bcb56ad874251b720a841f234ab))

## [2.14.0](https://github.com/PharmGKB/PharmCAT/compare/v2.13.0...v2.14.0) (2024-07-19)


### Features

* **data:** make all allele definitions import from PharmGKB ([47da939](https://github.com/PharmGKB/PharmCAT/commit/47da939f014e16fef32038c49e57ba0550cc42cb))
* **data:** update to PharmVar v6.1.3 ([e4b8fc2](https://github.com/PharmGKB/PharmCAT/commit/e4b8fc22b06e9d838453a43143b2a9f4dd48ddd7))


### Bug Fixes

* **data:** fix downloading new guidance data ([a1007c0](https://github.com/PharmGKB/PharmCAT/commit/a1007c09a40db247032e2cbb9d58e7e98d68994a))
* **diplotype-comparator:** update string delimiter ([e10a2ea](https://github.com/PharmGKB/PharmCAT/commit/e10a2ea83dbbce2511a91c6806959e9343c4ec88))
* **namedallelematcher:** fix exception thrown while sorting diplotype matches ([093f5b2](https://github.com/PharmGKB/PharmCAT/commit/093f5b29d3f24799fd247a69807f454a173e8f88))
* **namedallelematcher:** handle CYP2D6 and HLA outside calls with sub-alleles gracefully ([dcaa055](https://github.com/PharmGKB/PharmCAT/commit/dcaa05573400926573d5b02d84e30b043146a8e7))
* **reporter:** fix how allele presence phenotypes are shown in final report ([2f00c6c](https://github.com/PharmGKB/PharmCAT/commit/2f00c6c53118c757010e54c0a0b074bf066cb358))
* **reporter:** fix missing PMID in report citation data ([81a0df2](https://github.com/PharmGKB/PharmCAT/commit/81a0df250b59b12609075612d0bbe7af02dfe2c4)), closes [#187](https://github.com/PharmGKB/PharmCAT/issues/187)
* **reporter:** fix multiple version check logic ([3af2726](https://github.com/PharmGKB/PharmCAT/commit/3af272650642a2dc15da080b1f92263d33b9fc46))
* **reporter:** fix phenotype check by querying only phenotype-related genes in an annotation ([b666953](https://github.com/PharmGKB/PharmCAT/commit/b666953b5e2b52ee71cebb33ff045f3173db7b9c)), closes [#180](https://github.com/PharmGKB/PharmCAT/issues/180)
* **reporter:** warn if multiple versions found ([9bb2a55](https://github.com/PharmGKB/PharmCAT/commit/9bb2a5558a32dd6c8119444f19799409c2593a3e))

## [2.13.0](https://github.com/PharmGKB/PharmCAT/compare/v2.12.0...v2.13.0) (2024-06-11)


### Features

* **diplotype-comparator:** find equivalent phased alleles ([a8a786c](https://github.com/PharmGKB/PharmCAT/commit/a8a786c84af36591ef884de1037eed3e57fd2c5d))
* **pharmcat:** add FDA drug guidance ([ae6ea63](https://github.com/PharmGKB/PharmCAT/commit/ae6ea63ad23f4e5e590938e6f3d0f5a28a866b96))
* **preprocessor:** retain genomic regions specified in a bed file ([d017be5](https://github.com/PharmGKB/PharmCAT/commit/d017be550ba315547aec89445568ee4199359b2c))


### Bug Fixes

* remove non-existent test class ([1a91885](https://github.com/PharmGKB/PharmCAT/commit/1a9188540e885fb4efe064c3826a89e0824c83a3))
* **data:** delete obsolete files before exporting positions ([8acb549](https://github.com/PharmGKB/PharmCAT/commit/8acb5490ae4b76bfdd92c25cac6dace693f18ed2))
* **datamanager:** add support for subsetting allele definitions ([79fb6ea](https://github.com/PharmGKB/PharmCAT/commit/79fb6eaced6f783194945be4dc9e99fc7fb8b4bf))
* **datamanager:** handle all allele/position removal during data ingestion phase ([85a770f](https://github.com/PharmGKB/PharmCAT/commit/85a770f89cf1985a28a11667cf88264932b26fa8))
* **datamanager:** remove populationFrequency from named allele (never used) ([5ecaa74](https://github.com/PharmGKB/PharmCAT/commit/5ecaa74afff8e25fa451bea72799bb1b2f656d9d))
* **preprocessor:** ploidy at multiallelic positions ([8805275](https://github.com/PharmGKB/PharmCAT/commit/880527525a726d293cdbd89ee83db14f7a8bf181))
* **preprocessor:** ploidy in X chromosomes for -0/--missing-to-ref ([9f83767](https://github.com/PharmGKB/PharmCAT/commit/9f837674e277d5a59cbc72b8e891cc3d4c7789c7))

## [2.12.0](https://github.com/PharmGKB/PharmCAT/compare/v2.11.0...v2.12.0) (2024-4-23)


### Features

* **pharmcat:** support more than one outside call file ([154ac49](https://github.com/PharmGKB/PharmCAT/commit/154ac494c49ff178b77c6e27ac1dd4042fb878d2))
* **pipeline:** add the feature of bypassing the gVCF check to the pipeline ([d38005e](https://github.com/PharmGKB/PharmCAT/commit/d38005e7cfe42a8e403af701ae078fb255779ce0))


### Bug Fixes

* add json2tsv script ([dfabdc1](https://github.com/PharmGKB/PharmCAT/commit/dfabdc1988a852f6e38cdbd91e83df35c653e864))
* **namedallelematcher:** improve VCF warnings ([1659e21](https://github.com/PharmGKB/PharmCAT/commit/1659e21baa578af0dcd56989f40021d4df19af21))
* **pharmcat:** add to path in docker container to fix running scripts ([57a956b](https://github.com/PharmGKB/PharmCAT/commit/57a956b79432c7a7a1ffa3d21177009e607ec24a))
* **phenotyper:** strip gene symbol prefix from outside call diplotype alleles ([940f6cf](https://github.com/PharmGKB/PharmCAT/commit/940f6cf8f5c96731d9a51c66393e40ce0ac96936))
* **reporter:** add "Activity Value" prefix to formatted function ([8735554](https://github.com/PharmGKB/PharmCAT/commit/8735554840622bb560cf4edc7c3461cc2ddbe6ff))
* **reporter:** avoid exception for multiple phenotypes or activity scores for warfarin ([da65834](https://github.com/PharmGKB/PharmCAT/commit/da65834cdddba220739269de6a930c7ad2f9ba15)), closes [#180](https://github.com/PharmGKB/PharmCAT/issues/180)
* **reporter:** fix display of function/activity in variant position section ([2181f31](https://github.com/PharmGKB/PharmCAT/commit/2181f31cb8dd4252302962fd02520c91f5305b43))
* **reporter:** no tags for CPIC warfarin report ([3842c1f](https://github.com/PharmGKB/PharmCAT/commit/3842c1fcf2dcad71ea5d6252e12601f15510b1bb))

## [2.11.0](https://github.com/PharmGKB/PharmCAT/compare/v2.10.0...v2.11.0) (2024-3-26)


### Features

* **data:** remove F5 ([0c6123b](https://github.com/PharmGKB/PharmCAT/commit/0c6123b692d07a362d34c7b61d6a9bab779f7ad6))


### Bug Fixes

* **datamanager:** make sure we remove obsolete data files ([da21f6e](https://github.com/PharmGKB/PharmCAT/commit/da21f6ee1c254ab05411b980ac46c7faf4555fe9))

## [2.10.0](https://github.com/PharmGKB/PharmCAT/compare/v2.9.0...v2.10.0) (2024-3-25)


### Features

* **data:** update to CPIC v1.38 and latest PharmVar ([560bdb8](https://github.com/PharmGKB/PharmCAT/commit/560bdb870ae50b842fdd58dcdd7f4d7ada636b86))
* **pharmcat:** report RYR1 using lowest-function gene algorithm ([596058a](https://github.com/PharmGKB/PharmCAT/commit/596058a70a013b5da2b80c689c15e6cc7f3b8a6e))
* **preprocessor:** an option to not perform a gVCF check ([209f68f](https://github.com/PharmGKB/PharmCAT/commit/209f68f0ddf35a57733c73023d560d2ffa61a9ca)), closes [#174](https://github.com/PharmGKB/PharmCAT/issues/174)


### Bug Fixes

* **data:** update data ([984c73a](https://github.com/PharmGKB/PharmCAT/commit/984c73ab32583af2464c9927e434860034d175d5))
* **namedallelematcher:** update DPYD HapB3 support for HapB3 intronic allele ([b32b4ae](https://github.com/PharmGKB/PharmCAT/commit/b32b4ae63f47cf33b728fb99bf3c4db92b749010))
* **preprocessor:** improve message for gVCF ([2d4da7d](https://github.com/PharmGKB/PharmCAT/commit/2d4da7d9ff0e2113e28d79178748815abef715f5)), closes [#174](https://github.com/PharmGKB/PharmCAT/issues/174)
* **reporter:** add check for multiple conflicting phenotype/activity values ([b9b1cd1](https://github.com/PharmGKB/PharmCAT/commit/b9b1cd13de5bd79f9dd04fe16371e0631fadeb98))
* **reporter:** fix edge-case for outside calls of AS genes that only specify phenotype and not score ([1321518](https://github.com/PharmGKB/PharmCAT/commit/1321518db04175974cd813d719cb16979e7135b2))
* **reporter:** fix genotype display when no genotype is provided in outside call ([1be5c6d](https://github.com/PharmGKB/PharmCAT/commit/1be5c6d903599267092dd76e05c8901fc44eee08))
* **reporter:** fix missing phenotype and activity score in drug section of HTML report ([e3f1029](https://github.com/PharmGKB/PharmCAT/commit/e3f1029e194344c26d6e0871cb25be27ce9bb607))
* **reporter:** standardize naming ([29e3900](https://github.com/PharmGKB/PharmCAT/commit/29e3900c00fe4af07e9beb175b55bfe245e5252e))


### Performance Improvements

* **diplotype-comparator:** reduce runtime ([d17ca4a](https://github.com/PharmGKB/PharmCAT/commit/d17ca4a829a639271015fa13136f5be9ede624b8))


### Reverts

* revert message annotation update ([6cf0e3b](https://github.com/PharmGKB/PharmCAT/commit/6cf0e3baadcad8df4b26483a0b27458b4394dea6))

## [2.9.0](https://github.com/PharmGKB/PharmCAT/compare/v2.8.3...v2.9.0) (2024-1-17)


### Features

* **data:** update to CPIC version v1.35 ([5cb6717](https://github.com/PharmGKB/PharmCAT/commit/5cb671756393b82732c2ffeb5e06201d453cade3))
* **data:** update to PharmGKB version 2023-12-19 ([66c49f9](https://github.com/PharmGKB/PharmCAT/commit/66c49f9d584b9c3e72cb6488fc17ffc79e9442cd))
* **reporter:** add new "non-match" type of message ([f5df05a](https://github.com/PharmGKB/PharmCAT/commit/f5df05a0cf0c7edd8e91fc59644cb81ea0535504))


### Bug Fixes

* **namedallelematcher:** DPYD matching should ignore find-combinations mode ([153853a](https://github.com/PharmGKB/PharmCAT/commit/153853a36a79694002de3d92c5fd56ad17a113d2))
* **namedallelematcher:** improve AD number warning ([9d9a0b9](https://github.com/PharmGKB/PharmCAT/commit/9d9a0b98dbd5ea75ea5ab7476986f715125eb0a3)), closes [#168](https://github.com/PharmGKB/PharmCAT/issues/168)
* **phenotyper:** fix bug with stripping gene symbol from outside call diplotypes ([cb97898](https://github.com/PharmGKB/PharmCAT/commit/cb978987fc7e54386c1bd09e6caeba817e485de2)), closes [#161](https://github.com/PharmGKB/PharmCAT/issues/161)


### Performance Improvements

* improve runtime of diplotype comparison ([406930c](https://github.com/PharmGKB/PharmCAT/commit/406930cedffa551ed3e21331766c8f630a9b7881))

## [2.8.3](https://github.com/PharmGKB/PharmCAT/compare/v2.8.2...v2.8.3) (2023-10-24)


### Bug Fixes

* improve labeling of reference calls ([4713b9b](https://github.com/PharmGKB/PharmCAT/commit/4713b9bae11e2de782e682bc2a8c935a12b679a2)), closes [#158](https://github.com/PharmGKB/PharmCAT/issues/158)
* **data:** fix date parsing for Java 21 ([aba3dcd](https://github.com/PharmGKB/PharmCAT/commit/aba3dcd8cdd0377175038a51c1435ac523141fe3)), closes [#159](https://github.com/PharmGKB/PharmCAT/issues/159)
* **reporter:** fix version check for CPIC content ([cb4b762](https://github.com/PharmGKB/PharmCAT/commit/cb4b7627e8010ba463255321915868033d41e007)), closes [#157](https://github.com/PharmGKB/PharmCAT/issues/157)

## [2.8.2](https://github.com/PharmGKB/PharmCAT/compare/v2.8.1...v2.8.2) (2023-10-02)


### Bug Fixes

* **data:** update to PharmVar 6.0.7 ([34e253b](https://github.com/PharmGKB/PharmCAT/commit/34e253b92ee0922162bc2026adee47522a91dac7))
* **namedallelematcher:** fix ArrayIndexOutOfBoundsException bug ([a29420a](https://github.com/PharmGKB/PharmCAT/commit/a29420a43b5ffba505c60fbc42e14fe9de05636e)), closes [#156](https://github.com/PharmGKB/PharmCAT/issues/156)
* **phenotyper:** consistently sort GenePhenotype.diplotypes ([36f1aa5](https://github.com/PharmGKB/PharmCAT/commit/36f1aa509540c9133bef66779c40d23b72e9e659))

## [2.8.1](https://github.com/PharmGKB/PharmCAT/compare/v2.8.0...v2.8.1) (2023-09-29)


### Bug Fixes

* improve error handling in batch mode ([b7c9e66](https://github.com/PharmGKB/PharmCAT/commit/b7c9e660464313b0e42c59e014c357aa25a7455b))
* **data:** add more data validation ([0388049](https://github.com/PharmGKB/PharmCAT/commit/0388049ba06b345f54a4bf2682f872379156d4ce))
* **namedallelematcher:** fix DPYD HapB3 phasing issue ([256ac64](https://github.com/PharmGKB/PharmCAT/commit/256ac64335d47b53c6c7b566b75bc9b0f52a6646)), closes [#155](https://github.com/PharmGKB/PharmCAT/issues/155)

## [2.8.0](https://github.com/PharmGKB/PharmCAT/compare/v2.7.1...v2.8.0) (2023-09-22)


### Features

* **pharmcat:** update DPYD matcher algorithm ([763b950](https://github.com/PharmGKB/PharmCAT/commit/763b950a34f6227eaf759135cbfeec4cd8ea36f5)), closes [#150](https://github.com/PharmGKB/PharmCAT/issues/150)


### Bug Fixes

* **pharmcat:** allow reporter JSON in research mode ([a3b0496](https://github.com/PharmGKB/PharmCAT/commit/a3b04963017e0e99ac3851bd666bdf70513d1262))
* **pharmcat:** avoid NPE ([a86daa6](https://github.com/PharmGKB/PharmCAT/commit/a86daa61e765bb158e7996c0d250bcb1ac7d7304))
* **pharmcat:** avoid NPE ([da11bd6](https://github.com/PharmGKB/PharmCAT/commit/da11bd6556298b109e17543faf00f378cc0b6444))
* **pharmcat:** fix console message ([f2b4086](https://github.com/PharmGKB/PharmCAT/commit/f2b4086b6bfcee20f88874b7c8fea59fc782b8d9))
* **pharmcat:** fix how warnings are handled with outside calls ([634f3b4](https://github.com/PharmGKB/PharmCAT/commit/634f3b4231dd05e1b6cf43eda035ebe7a74afb24)), closes [#154](https://github.com/PharmGKB/PharmCAT/issues/154)
* **phenotyper:** pass through outside calls even if no recommendations are available ([03f7f7c](https://github.com/PharmGKB/PharmCAT/commit/03f7f7cb6f97dab9726f7dc4b180ceb45844fa75)), closes [#154](https://github.com/PharmGKB/PharmCAT/issues/154)
* **reporter:** add DPYD warnings ([2427813](https://github.com/PharmGKB/PharmCAT/commit/24278138e706faa7e749d87debf80b016a4a7683))

## [2.7.1](https://github.com/PharmGKB/PharmCAT/compare/v2.7.0...v2.7.1) (2023-09-09)


### Bug Fixes

* **data:** revert removal of DPYD wobble handling ([9a78c86](https://github.com/PharmGKB/PharmCAT/commit/9a78c86e26bb1dc743a108d14146e7a579e02941))
* **data:** update to PharmVar 6.0.5 ([63c717b](https://github.com/PharmGKB/PharmCAT/commit/63c717bad5c5539b3c9045f047675756e7fd07d6))

## [2.7.0](https://github.com/PharmGKB/PharmCAT/compare/v2.6.0...v2.7.0) (2023-09-02)


### Features

* **pharmcat:** Use PharmGKB for all drug and phenotype annotations ([7390fa1](https://github.com/PharmGKB/PharmCAT/commit/7390fa18fb6f1942266f2278b0852efa1882a46d))
* **reporter:** add new footnote about CPIC/DPWG function ([b986a13](https://github.com/PharmGKB/PharmCAT/commit/b986a138f5ad9266ca3024ee10c9e55a19441b81))


### Bug Fixes

* **data:** fix guideline citation data and update RYR1 phenotypes ([93de1ff](https://github.com/PharmGKB/PharmCAT/commit/93de1ffa7d7f72613dd9de6a48f091744e81dc77))
* **pharmcat:** disable reporter module when using research mode ([d1b1822](https://github.com/PharmGKB/PharmCAT/commit/d1b182225fa4dc033ca2766bf5f7f8513fa1ab00))
* **preprocessor:** capture both error and log from subprocess ([c115ed2](https://github.com/PharmGKB/PharmCAT/commit/c115ed253a489969330afbf56a66b4c2afe5ca39))
* **preprocessor:** install the scikit-allel that has a working toml file ([77e2c43](https://github.com/PharmGKB/PharmCAT/commit/77e2c431f68f2bca3d035b77bff43d012516d15e))

## [2.6.0](https://github.com/PharmGKB/PharmCAT/compare/v2.5.0...v2.6.0) (2023-08-08)


### Features

* **data:** update data to sync with CPIC 1.28 and latest PharmGKB ([4cdfc34](https://github.com/PharmGKB/PharmCAT/commit/4cdfc34d990ebb320a9824831a90d136acfabd7b))


### Bug Fixes

* **data:** update data ([76bfe08](https://github.com/PharmGKB/PharmCAT/commit/76bfe08c85fc1b63d014445e3d7dd883cf7088cf))
* **data:** update F5 version ([43b6637](https://github.com/PharmGKB/PharmCAT/commit/43b6637904c11d2f396c48494ae5089a3ffb36ec))
* **namedallelematcher:** fix DPYD call with ref and partial ([fa09226](https://github.com/PharmGKB/PharmCAT/commit/fa09226f9494d8af680b5cad442d174dfbef9b5e))
* **namedallelematcher:** improve DPYD calling ([57b2bd8](https://github.com/PharmGKB/PharmCAT/commit/57b2bd81d38f6ac871ad9a4e410df700c4b11def))
* **namedallelematcher:** improve DPYD calling with HapB3 wobble ([3528815](https://github.com/PharmGKB/PharmCAT/commit/3528815318faf9d49370cae97c96c50db62e90d6))
* **namedallelematcher:** support wobble in DPYD HapB3 ([65a1309](https://github.com/PharmGKB/PharmCAT/commit/65a13098f46a43d422058a34d48a2667bed184c3))
* **namedallelematcher:** update HTML output to use Bootstrap 5 ([3774cca](https://github.com/PharmGKB/PharmCAT/commit/3774cca4108268e71d4c811546db3b46fedabd82))
* **pharmcat:** fix NPE when called without -o flag ([a8d5f51](https://github.com/PharmGKB/PharmCAT/commit/a8d5f5100faa5560a8ffefbf56c67e9a27f1029f))
* **preprocessor:** pipe stdout to a user's running interface to show warning messages from a subprocess ([36c151b](https://github.com/PharmGKB/PharmCAT/commit/36c151b568392942065d8b41d3be966df399c503))
* **reporter:** display allele function in section 3 ([5f48358](https://github.com/PharmGKB/PharmCAT/commit/5f48358447780ae24cb920fd2698655aff6a2b0f))
* **reporter:** don't emit empty ids ([c7f3d48](https://github.com/PharmGKB/PharmCAT/commit/c7f3d480c3125fb344569ec151b3888f49166aa0))
* **reporter:** fix browser upgrade CSS ([6ba5bf1](https://github.com/PharmGKB/PharmCAT/commit/6ba5bf1d5341d64250fe6d1212e39f5fec1f6dca))
* **reporter:** fix links to uncallable genes in section 3 ([f1d4da2](https://github.com/PharmGKB/PharmCAT/commit/f1d4da2c46fcb0aa6a87643e3a0d976f215992e3))
* **reporter:** identify homozygous DPYD haplotypes ([0f10fe3](https://github.com/PharmGKB/PharmCAT/commit/0f10fe386ae2cccc6bd64b770dcb896a9c3f9c24))
* **reporter:** improve allele match data for CYP2C19 *1 ([2bc80cd](https://github.com/PharmGKB/PharmCAT/commit/2bc80cdd31d0bd8818c542037a578769a71e2583))
* **reporter:** improve message for uncalled because of no data ([8211015](https://github.com/PharmGKB/PharmCAT/commit/82110153b980b2eb25b6b3bdc9131fdc99f19a35))
* **reporter:** improve text for uncallable genes ([7e794b3](https://github.com/PharmGKB/PharmCAT/commit/7e794b380bfb9c77b67d289abeb204526cd31698))
* **reporter:** list function in section 3 ([e51483c](https://github.com/PharmGKB/PharmCAT/commit/e51483ca14dfabdfa7257faa0292c199699f00c3))
* **reporter:** show function in section 3 even when there is a no call ([4e2ea20](https://github.com/PharmGKB/PharmCAT/commit/4e2ea20fd4165918a538707407a2f0f7a44abaf8))
* **reporter:** show genes in section III if uncallable ([7da2075](https://github.com/PharmGKB/PharmCAT/commit/7da2075732beecb856430dc06ac45356cbc47e1b))

## [2.5.0](https://github.com/PharmGKB/PharmCAT/compare/v2.4.0...v2.5.0) (2023-06-12)


### Features

* **namedallelematcher:** support treating undocumented variation as reference ([f5a5baa](https://github.com/PharmGKB/PharmCAT/commit/f5a5baa5b984f580e1763c2028649148bd268e00))


### Bug Fixes

* fix loading of path for test file writing ([beb03c3](https://github.com/PharmGKB/PharmCAT/commit/beb03c337944458fe86dee7e3d11d68a39a48943))
* **data:** update CPIC data ([ab0fb0f](https://github.com/PharmGKB/PharmCAT/commit/ab0fb0f2e56c2d4133058ea9360bea5366e91890))
* **namedallelematcher:** adhere to AD format rules ([561012a](https://github.com/PharmGKB/PharmCAT/commit/561012acec6722c47414e04e6f93f5d87adf8726)), closes [#139](https://github.com/PharmGKB/PharmCAT/issues/139)
* **reporter:** display consistent genotype in report, fix SLCO1B1 bug ([08f65ea](https://github.com/PharmGKB/PharmCAT/commit/08f65ea2c345331c1167cf9625227be2850b449d))
* **reporter:** fix DPWG version check ([6c2d828](https://github.com/PharmGKB/PharmCAT/commit/6c2d8288bdad8eeab6842e204c060589bbcd362d))
* **reporter:** fix JSON property name ([e7036c8](https://github.com/PharmGKB/PharmCAT/commit/e7036c848eaab8035b39a9681b3c3932ca9803aa))
* **reporter:** improve styling when there are multiple drug recommendations ([20b20f4](https://github.com/PharmGKB/PharmCAT/commit/20b20f435528e012c97c7ff0dd98210a85f7b05e))

## [2.4.0](https://github.com/PharmGKB/PharmCAT/compare/v2.3.0...v2.4.0) (2023-05-01)


### ⚠ BREAKING CHANGES

* update to yarn 3.5

### Features

* update data for CPIC and PharmVar content ([8fe4173](https://github.com/PharmGKB/PharmCAT/commit/8fe41737457e8f755f844b4adff31baceb1b2b14))
* update to latest CPIC/PharmVar data for CYP2D6 and SSRI/SNRIs ([ebaea81](https://github.com/PharmGKB/PharmCAT/commit/ebaea81c5d807866219e349f7a005130fdbe1ce5))


### Bug Fixes

* improve how DefinitionReader is instantiated ([8596063](https://github.com/PharmGKB/PharmCAT/commit/85960633a6887bb74d3a6d460a57b45f9fb3aee0))
* standardize output order ([df675c2](https://github.com/PharmGKB/PharmCAT/commit/df675c21b7520ae9d5967010269f41f243129e29))
* **data:** update messages ([2a371dc](https://github.com/PharmGKB/PharmCAT/commit/2a371dc41322b03fe6886b795caf53e1218e10bd))
* **data:** update messages ([1b4dd8b](https://github.com/PharmGKB/PharmCAT/commit/1b4dd8bae56c3a977effbc2c1aabdfb0e980e442))
* **namedallelematcher:** do not expose novelAllele ([cc93ed0](https://github.com/PharmGKB/PharmCAT/commit/cc93ed0b21ef81dafc58310b755d8818676db8cb))
* **namedallelematcher:** fix null in toString ([cbf827a](https://github.com/PharmGKB/PharmCAT/commit/cbf827a4a4e115bccaf4dc5eb21842fd607a9d99))
* **namedallelematcher:** track novel alleles for sample and fix erroneous novel allele error when novel allele occurs in different sample ([b079c54](https://github.com/PharmGKB/PharmCAT/commit/b079c542f0a0a394f7293725ec2a8d98cbbf48b8))
* **report:** remove max-width from print style ([d5909e0](https://github.com/PharmGKB/PharmCAT/commit/d5909e0d5df7b03749d79c481eda816dbe8e9919)), closes [#129](https://github.com/PharmGKB/PharmCAT/issues/129)
* **reporter:** handle missing gene report ([f9d7dba](https://github.com/PharmGKB/PharmCAT/commit/f9d7dba7892b0c44a8d521fa14b5d732ca6d8a7e))
* **reporter:** show gene in section 3 if uncallable but has data ([264cb0e](https://github.com/PharmGKB/PharmCAT/commit/264cb0eae53b175a62c7b5207648af27d595c7f8))


### Build System

* update to yarn 3.5 ([7d0eeb1](https://github.com/PharmGKB/PharmCAT/commit/7d0eeb1f1400da38fab8b7b0b1560adbf45b4658))

## [2.3.0](https://github.com/PharmGKB/PharmCAT/compare/v2.2.3...v2.3.0) (2023-03-14)


### Features

* add link to license on the homepage ([e71e7c1](https://github.com/PharmGKB/PharmCAT/commit/e71e7c1c379e7f618882a4843b7f88f07f3b0115))
* improve styling for print media ([c94ca95](https://github.com/PharmGKB/PharmCAT/commit/c94ca95e881a8fa936694d30f02bb1ad9e8e3180))


### Bug Fixes

* bad link on homepage ([03c788d](https://github.com/PharmGKB/PharmCAT/commit/03c788d9ae9a909fad9e167c956db3bc828f7f0c)), closes [#127](https://github.com/PharmGKB/PharmCAT/issues/127)
* update data ([c526cfc](https://github.com/PharmGKB/PharmCAT/commit/c526cfcd781c439efc54ef4d61006c551d651b9f))
* update data ([209032d](https://github.com/PharmGKB/PharmCAT/commit/209032d03b03d57e4cdabc531bd33debb0c26b6d))
* **namedallelematcher:** improve error message when invalid GT allele value is provided in VCF ([4af5de0](https://github.com/PharmGKB/PharmCAT/commit/4af5de00f926b980999e2ea6181294d122be9f81))
* **pipeline:** support specifying max java heap size for pipeline ([bdea14f](https://github.com/PharmGKB/PharmCAT/commit/bdea14f5c3d9f1c86fa655e9fd095f0f25ebe30b))
* **reporter:** wrap long calls nicely ([9bc9cfb](https://github.com/PharmGKB/PharmCAT/commit/9bc9cfbcbadbfc64b1a01e246f485774c96646b9)), closes [#130](https://github.com/PharmGKB/PharmCAT/issues/130)

## [2.2.3](https://github.com/PharmGKB/PharmCAT/compare/v2.2.2...v2.2.3) (2023-02-06)


### Bug Fixes

* fix permissions on executables ([3385186](https://github.com/PharmGKB/PharmCAT/commit/3385186c3d8e70cf7cd0c34511878e3650b96da0))
* update to latest CPIC/PharmVar data ([905306f](https://github.com/PharmGKB/PharmCAT/commit/905306ffa2b5c932f8ddedc238dd1593ed65c51f))
* **reporter:** fix case for allele function names ([90922b5](https://github.com/PharmGKB/PharmCAT/commit/90922b59d444da7257eb3f97f6c0a8ecd1d8bcf8))

## [2.2.2](https://github.com/PharmGKB/PharmCAT/compare/v2.2.1...v2.2.2) (2023-02-01)


### Bug Fixes

* update to latest data from PharmVar and CPIC ([6ac3aeb](https://github.com/PharmGKB/PharmCAT/commit/6ac3aebb4719379f77f10137d0933e3127959814)), closes [#126](https://github.com/PharmGKB/PharmCAT/issues/126)
* **docker:** sanitize ownership of reference FASTA files ([2599f4e](https://github.com/PharmGKB/PharmCAT/commit/2599f4e3e000474c96108d151a825f7360ed310c))
* **pharmcat:** add pharmcat_pipeline script ([5c2fd85](https://github.com/PharmGKB/PharmCAT/commit/5c2fd851bde215c6e527491ce0331a61e03371e7))
* **pharmcat:** fix max -cp recommendation ([76295d0](https://github.com/PharmGKB/PharmCAT/commit/76295d08dc8e5fbc95f4cbe5e25b1595e0418f43))

## [2.2.1](https://github.com/PharmGKB/PharmCAT/compare/v2.2.0...v2.2.1) (2023-01-21)


### Bug Fixes

* **preprocessor:** strip AN/AC info out of single sample output ([8554572](https://github.com/PharmGKB/PharmCAT/commit/8554572e67ae7402cbb833a3e05242fc3bbc954d))

## [2.2.0](https://github.com/PharmGKB/PharmCAT/compare/v2.1.2...v2.2.0) (2023-01-20)


### Features

* **namedallelematcher:** support multisample VCF ([4790ac0](https://github.com/PharmGKB/PharmCAT/commit/4790ac02fb4b3319171f51cb569d71982d394d60))
* **pharmcat:** add concurrency support to pharmcat ([eba4c4c](https://github.com/PharmGKB/PharmCAT/commit/eba4c4cae7c0e99762fe52724aeffacd90864682))


### Bug Fixes

* **data:** update data ([77e5430](https://github.com/PharmGKB/PharmCAT/commit/77e54303bc6571070e44354e8374a1ece9802466))
* **namedAlleleMatcher:** fix handling of homozygous combinations ([e13b587](https://github.com/PharmGKB/PharmCAT/commit/e13b58704cd436b2f3dad6681b7af7ea1d5967c7))
* **namedallelematcher:** fix handling of homozygous result for DPYD ([ea127ea](https://github.com/PharmGKB/PharmCAT/commit/ea127eaedb2ad59fbdd12939a61547929ea3fd9b))
* **namedallelematcher:** fix parsing of AD field ([b6b0d73](https://github.com/PharmGKB/PharmCAT/commit/b6b0d7346870ed26cfa0a8e65e82d0ae8dc7e36e))
* **namedallelematcher:** fix parsing of AD field ([04326ef](https://github.com/PharmGKB/PharmCAT/commit/04326ef994d0064e91e3a880f9284eaa97ac17b9)), closes [#118](https://github.com/PharmGKB/PharmCAT/issues/118)
* **namedallelematcher:** fix preprocessed spelling ([e7c4a65](https://github.com/PharmGKB/PharmCAT/commit/e7c4a65e05b82552b5047a29c42f554824390249))
* **namedallelematcher:** haplotype name comparison ([8e1f547](https://github.com/PharmGKB/PharmCAT/commit/8e1f5479301486e5212766f53347b45e844e7150)), closes [#119](https://github.com/PharmGKB/PharmCAT/issues/119)
* **namedallelematcher:** read VCF into memory if possible ([e1bc46d](https://github.com/PharmGKB/PharmCAT/commit/e1bc46d256c2a4baabd7e56cfcce8b98b8305b66))
* **namedallelematcher:** support vcf.gz and vcf.bgz ([1710217](https://github.com/PharmGKB/PharmCAT/commit/1710217a1c2551f71de4254d76444c7aa6489ce5))
* **pharmcat:** fix -def flag parsing ([3407310](https://github.com/PharmGKB/PharmCAT/commit/34073104610671ad10875292a27237b4cdffef71))
* **pharmcat:** fix BatchPharmCAT problems ([7c045ff](https://github.com/PharmGKB/PharmCAT/commit/7c045ff0607b2f96e4f371b7693166f633b701d1))
* **pharmcat:** improve pipeline, carry sample id throughout ([1a3b954](https://github.com/PharmGKB/PharmCAT/commit/1a3b9548bb0eb4bd19859e966d473006446cd342))
* **pharmcat:** support specifying sample; sort data model to keep tests stable ([05007e3](https://github.com/PharmGKB/PharmCAT/commit/05007e3ac76e7533c7ca8cf33bf077ff992e2c26))
* **preprocessor:** add java check, support tool paths via environment variables ([a762127](https://github.com/PharmGKB/PharmCAT/commit/a76212754de711550a523ea703663dd3d06ace0c))
* **preprocessor:** change the way to determine positions without any called genotype ([ea43698](https://github.com/PharmGKB/PharmCAT/commit/ea43698aa89090d82d104f80a7e8dccd28e44a51))
* **preprocessor:** fix bugs introduced by DPYD change ([c748725](https://github.com/PharmGKB/PharmCAT/commit/c7487259f75e229798ba82b47d737d77b4a9c283))
* **preprocessor:** fix output filename handling ([ec26f66](https://github.com/PharmGKB/PharmCAT/commit/ec26f66501312969faaed6bbf0babd2d908c4029))
* **preprocessor:** move gvcf check to beginning ([c9d3837](https://github.com/PharmGKB/PharmCAT/commit/c9d38374f34429d977f9421153c37b2935e5dfe8))
* **preprocessor:** output single VCF by default ([2bf0c74](https://github.com/PharmGKB/PharmCAT/commit/2bf0c7415ec5629cd14e1c8940f2c4c5ddbc20ed))
* **preprocessor:** print out the tool version ([9edc5ef](https://github.com/PharmGKB/PharmCAT/commit/9edc5ef26578f1a8f0672f1a2d62a6fce5186bda))
* **reporter:** rename "generatedOn" property to "timestamp" ([c241d01](https://github.com/PharmGKB/PharmCAT/commit/c241d0125354b224cdb807a3744bc5189ae031f3))

## [2.1.2](https://github.com/PharmGKB/PharmCAT/compare/v2.1.1...v2.1.2) (2022-11-11)


### Bug Fixes

* **namedAlleleMatcher:** add support for PCATxINDEL from preprocessor ([bc04d5d](https://github.com/PharmGKB/PharmCAT/commit/bc04d5d41c8a5a12bffd9152b7943ee43a2a769a))
* **preprocessor:** bug in determining indel ([35e25cc](https://github.com/PharmGKB/PharmCAT/commit/35e25cc98efd182ae62d525fd0da7bd39860d477))
* **preprocessor:** fix a bug related to missing genotypes ([ff676c3](https://github.com/PharmGKB/PharmCAT/commit/ff676c30b73ae21e5969599fdd8907a6b80e910f))
* **preprocessor:** fix a bug with the unspecified ALT ([88b94d2](https://github.com/PharmGKB/PharmCAT/commit/88b94d289d403a6ff14091d9cf88bb4f9e2f6257))
* **preprocessor:** fix error for indels ([0bc0b74](https://github.com/PharmGKB/PharmCAT/commit/0bc0b7432f83c1db529e15908cb262ba509e3e4c))
* **preprocessor:** fix pharmcat positions file lookup logic ([9f2a77a](https://github.com/PharmGKB/PharmCAT/commit/9f2a77a7b2de79bf7ef03d1517cd0a42d69e116e))

## [2.1.1](https://github.com/PharmGKB/PharmCAT/compare/v2.1.0...v2.1.1) (2022-11-09)


### Bug Fixes

* **preprocessor:** add version info and improve docs ([8d1d785](https://github.com/PharmGKB/PharmCAT/commit/8d1d785351b4d7e9865eeec6e812a210ff9f62d8))
* **preprocessor:** fix automatic version update ([c3d5940](https://github.com/PharmGKB/PharmCAT/commit/c3d5940c2b778849c3859a26006022f5d28b4fff))

## [2.1.0](https://github.com/PharmGKB/PharmCAT/compare/v2.0.3...v2.1.0) (2022-11-09)


### Features

* **preprocessor:** major refactoring and support for concurrent mode ([ce5c3e5](https://github.com/PharmGKB/PharmCAT/commit/ce5c3e5b9a5d58d8a3a677f0464246cd014c9201))


### Bug Fixes

* bug in reference genome sequence ([6fc5550](https://github.com/PharmGKB/PharmCAT/commit/6fc555015cc997af018656266787133d5db9724e))
* **data:** update to CPIC 1.21.3 ([61143e6](https://github.com/PharmGKB/PharmCAT/commit/61143e68200da9a904791cff96f6a6f67b0026b6))
* **preprocessor:** fix a bug for alt=<*> ([c3b96c3](https://github.com/PharmGKB/PharmCAT/commit/c3b96c3969fd208f0a26eca32dc4fe9ad39558c6))
* **preprocessor:** process regions concurrently ([7c4f581](https://github.com/PharmGKB/PharmCAT/commit/7c4f581c1381962477c9753ee08a82d30bb1b47a))


### Performance Improvements

* **preprocessor:** add support for concurrent mode ([71855f2](https://github.com/PharmGKB/PharmCAT/commit/71855f2117599673a4678cfd91a5a93fc873e7d1))

## [2.0.3](https://github.com/PharmGKB/PharmCAT/compare/v2.0.2...v2.0.3) (2022-10-27)


### Bug Fixes

* **pharmcat:** fix handling of relative files ([fa8e76f](https://github.com/PharmGKB/PharmCAT/commit/fa8e76fc51f83e201e7565042081a140e7c199fe))
* **preprocessor:** fix preprocessor bug ([d542e52](https://github.com/PharmGKB/PharmCAT/commit/d542e520b283a19e3eac5ae74b4665dd8fd6ad12))

## [2.0.2](https://github.com/PharmGKB/PharmCAT/compare/v2.0.1...v2.0.2) (2022-10-26)


### Bug Fixes

* errors in the names of sex and mitochondria chromosomes in the reference genome sequence ([b5e1412](https://github.com/PharmGKB/PharmCAT/commit/b5e1412c5cab74eb5b046b195302c914d7259293)), closes [#116](https://github.com/PharmGKB/PharmCAT/issues/116)
* fix support for haploid genes (chrX, chrY, chrM) ([dc8a43d](https://github.com/PharmGKB/PharmCAT/commit/dc8a43df69cda82957badbf88cd62297c4c1fab7))
* **data:** fix problem with chrX data preprocessor relies on ([2d71671](https://github.com/PharmGKB/PharmCAT/commit/2d716716dd7b8e6636fe43d619b13cb78f3a646e))
* **data:** update to latest CPIC data ([4393cb3](https://github.com/PharmGKB/PharmCAT/commit/4393cb33dc58b8361b24274c2dbc32146dd084f5))

## [2.0.1](https://github.com/PharmGKB/PharmCAT/compare/v2.0.0...v2.0.1) (2022-10-25)


### Bug Fixes

* **preprocessor:** declare and concat list variables ([d0899f0](https://github.com/PharmGKB/PharmCAT/commit/d0899f01e2139b91b6deb081adeaceee235ca5a6)), closes [#115](https://github.com/PharmGKB/PharmCAT/issues/115)
* **preprocessor:** fix a bug in bcftools and bgzip version checks that interrupts the VCF preprocessor ([34f3f54](https://github.com/PharmGKB/PharmCAT/commit/34f3f54d645081042e32cd86b20d4abe127f7dc8)), closes [#116](https://github.com/PharmGKB/PharmCAT/issues/116)
* **preprocessor:** fix a bug that interrupts the VCF preprocessor ([0ed6e22](https://github.com/PharmGKB/PharmCAT/commit/0ed6e2233859a1f33950bbe1694c4ca4be6c4c46)), closes [#115](https://github.com/PharmGKB/PharmCAT/issues/115)

## [2.0.0](https://github.com/PharmGKB/PharmCAT/compare/v1.8.0...v2.0.0) (2022-10-20)


### ⚠ BREAKING CHANGES

* **reporter:** this introduces changes to the phenotyper and reporter JSON
files that are not backwards-compatible.
* org.pharmgkb.pharmcat.PharmCAT is now the only command line tool.
All arguments have been changed except for -vcf.

This change will only impact you if you specify anything other than -vcf or use
anything other than the main PharmCAT program.
* The command line arguments to modules have been standardized to match the main PharmCAT program.
  * NamedAlleleMatcher: -d renamed -na, -a renamed -ar
  * Phenotyper: -o renamed -a
  * Reporter: -o renamed -f
* **namedallelematcher:** The NamedAlleleMatcher will always assume reference.  This is no longer a runtime option.
* PharmCAT now requires Java 17

### Features

* gate CYP2D6 calling behind research flag ([12e4fdf](https://github.com/PharmGKB/PharmCAT/commit/12e4fdfba822d5953b0c4ea33daa1a364f760522))
* require Java 17 ([5ca456e](https://github.com/PharmGKB/PharmCAT/commit/5ca456e8ea92eded6b45c01570e017cd70a5f566))
* update PharmCAT pipeline tool arguments ([08e6e22](https://github.com/PharmGKB/PharmCAT/commit/08e6e22eb4278d0b8bcd65da238bda3596538ea0))
* **data:** add definition for CYP2D6 ([f0ab563](https://github.com/PharmGKB/PharmCAT/commit/f0ab56321a32afa4b745d051d52d6a4adcccafdd))
* **datamanager:** add DPWG allele defintions including CYP3A4 ([1842f32](https://github.com/PharmGKB/PharmCAT/commit/1842f3207de8ce92dc30e9fe85ea8fc1e08b82d7))
* **datamanager:** add DPWG file processing to the DataManager ([58f7691](https://github.com/PharmGKB/PharmCAT/commit/58f769146f882d60bd5476e29076b47f45bb8204))
* **namedallelematcher:** add support for combinations and partials, update version to 2.0 ([d3a6065](https://github.com/PharmGKB/PharmCAT/commit/d3a6065bf29c09ad6894c635d1080b64f518fd31))
* **namedallelematcher:** removing assumeReference ([864fea0](https://github.com/PharmGKB/PharmCAT/commit/864fea097de83e684357f2abb15ae98b7300bda8))
* **phenotyper:** add activity data to diplotypes and haplotypes ([ec12285](https://github.com/PharmGKB/PharmCAT/commit/ec122850120b4a2bd783aa17088cec253b1ced90))
* **phenotyper:** make sample VCF data take precedence over outside calls ([dc8f585](https://github.com/PharmGKB/PharmCAT/commit/dc8f585cd2d444f1725d931352e30d2f32eabee4))
* **phenotyper:** support outside activity score ([52cfe3c](https://github.com/PharmGKB/PharmCAT/commit/52cfe3ca42260e43b1b504e13cdba1e4db9fdfa4))
* **phenotyper:** switch to preferring outside call data over VCF data and update wording accordingly ([a3451aa](https://github.com/PharmGKB/PharmCAT/commit/a3451aae557efab2f0cf5582436c21854036299b))
* **reporter:** add back comments and activity score to report ([1f55f7c](https://github.com/PharmGKB/PharmCAT/commit/1f55f7cd4c8948fb3c560902e11acba987032505))
* **reporter:** add DPWG drug data ([7a32257](https://github.com/PharmGKB/PharmCAT/commit/7a32257241e16aedba9548346702cf586acfb425))
* **reporter:** add DPYD-specific allele matcher for use in unphased data ([2678251](https://github.com/PharmGKB/PharmCAT/commit/2678251cacb2071cda3eb747026233853ebafbe8))
* **reporter:** add messages for combo and cyp2d6 modes ([9604086](https://github.com/PharmGKB/PharmCAT/commit/960408645e541d53abc93ad82191cee821d208e7))
* **reporter:** Add new Genotype, GuidelineReport, and AnnotationGroup models for organizing multiple results ([c468223](https://github.com/PharmGKB/PharmCAT/commit/c468223b73e3b8dc48025301791118f423475439))
* **reporter:** add source labels to gene and drug summary ([c6bda14](https://github.com/PharmGKB/PharmCAT/commit/c6bda14836282bc1fa82ea92ee3ec9b79838d639))
* **reporter:** enable DrugCollection and GeneDrugSummary to run independently ([17c773d](https://github.com/PharmGKB/PharmCAT/commit/17c773dddd6e62c5558bedd60374886eedb4942b))
* **reporter:** fix genotype matching for DPWG guidelines ([e66d8c0](https://github.com/PharmGKB/PharmCAT/commit/e66d8c0b8559a9be03ba9c50719ba63c21affca0))
* **reporter:** group genotype, function, and phenotype in gene summary of HTML report ([d885cf0](https://github.com/PharmGKB/PharmCAT/commit/d885cf0445d16634913cc083cb9a607437f5d93f))
* **reporter:** label inferred diplotype calls in the final report data ([32c48dc](https://github.com/PharmGKB/PharmCAT/commit/32c48dc7490a66882d0ef7a3ab8ba298850bed5d))
* **reporter:** make least-function allele calling work for DPYD in the reporter ([5820d80](https://github.com/PharmGKB/PharmCAT/commit/5820d808bbfc014862f903dab0606e1d887fd50a))
* **reporter:** more work to change to GuidelineReport for data tracking ([bf2fc7e](https://github.com/PharmGKB/PharmCAT/commit/bf2fc7ed96410100da3d1ddc87003017e8b48a0e))
* **reporter:** move population into drug table row header and fix row styling ([2f610d2](https://github.com/PharmGKB/PharmCAT/commit/2f610d23a4702d16ad637261b7b2215f9f73d881))
* **reporter:** rename "CPIC" recommendations to "Prescribing" recommendations ([9d10303](https://github.com/PharmGKB/PharmCAT/commit/9d10303ea9e60afbf49f0648a548c0117a85e061))
* **reporter:** reorder implications and recommendations columns in final report ([e7542a1](https://github.com/PharmGKB/PharmCAT/commit/e7542a1cf41878863df2efa19fa2202dc56cd627))
* **reporter:** separate CPIC/DPWG reports ([87e4bd2](https://github.com/PharmGKB/PharmCAT/commit/87e4bd21009e4894520e322ab85a4ebad5f53c54))
* **reporter:** split Reporter class into separate AbstractFormat classes and retain ReportContext ([d2ebd53](https://github.com/PharmGKB/PharmCAT/commit/d2ebd53264f3e99cb4fbfb68173d007659fe9eb2))
* **reporter:** switch DPWG guideline data source to individual files ([bd0e180](https://github.com/PharmGKB/PharmCAT/commit/bd0e1800947f28e7b15d6dbbe8e1be6c9243e578))
* **reporter:** update formatting of the HTML report ([a65913c](https://github.com/PharmGKB/PharmCAT/commit/a65913c7fa67a1116f8afce0891e937b70f2b56c))
* **website:** add a make task to publish a prototype of the PharmCAT website ([5b8383b](https://github.com/PharmGKB/PharmCAT/commit/5b8383b685f484a7c031a0303661cbbaee3e2d78))
* **reporter:** improve function display for DPYD combo genotypes ([b8a29ef](https://github.com/PharmGKB/PharmCAT/commit/b8a29ef0145b4c861701bfd589d6592224a4a32b))


### Bug Fixes

* normalize cli args ([f754e50](https://github.com/PharmGKB/PharmCAT/commit/f754e50c6ca1242371f1172f66879ea77a6464a8))
* revert to GRCh38.p13 ([0b0eeda](https://github.com/PharmGKB/PharmCAT/commit/0b0eeda45074abd522849907244070239de3128c))
* standardize source/version info throughout pipeline ([679842c](https://github.com/PharmGKB/PharmCAT/commit/679842cc3021f0132674d2e504554201b5e776cc))
* update DataManager ([61fb5d1](https://github.com/PharmGKB/PharmCAT/commit/61fb5d1dfa3d0733634766b710659bab5c7e6304))
* update to GRCh38.p14 ([8fe2728](https://github.com/PharmGKB/PharmCAT/commit/8fe27287af5ad4ca7be3e5f4664d418118de78fa))
* update to most recent PharmVar/CPIC/DPWG ([c689178](https://github.com/PharmGKB/PharmCAT/commit/c68917815b4a5e06ca0adf1b74b874207a84cc0a))
* make command line flags more consistent ([28b31fb](https://github.com/PharmGKB/PharmCAT/commit/28b31fbe78deb07b00f6d952f179578f6ddc8d9a))
* **data:** add support for G6PD ([5790da6](https://github.com/PharmGKB/PharmCAT/commit/5790da62b729c2d0f478a969a02ea07d1cccaf0b))
* **data:** remove "total activity score" in DPWG data ([db3273e](https://github.com/PharmGKB/PharmCAT/commit/db3273ec04f5b0751cd4ad67bae3418941fda5ab))
* **data:** update data ([3898afe](https://github.com/PharmGKB/PharmCAT/commit/3898afe0d13dd1d12bb0be69f0280ad79c216ca6))
* **data:** update data ([721f77a](https://github.com/PharmGKB/PharmCAT/commit/721f77a07bf00f07ee30b021a453148360d8bef4))
* **data:** update data ([fe8c19a](https://github.com/PharmGKB/PharmCAT/commit/fe8c19a2fa82a7fdaed6cfea2142bfcdeedbeb70))
* **data:** update data ([d378fc8](https://github.com/PharmGKB/PharmCAT/commit/d378fc85bd78fc30e0e11c81084951a61e02c011))
* **data:** update data to latest CPIC/DPWG ([5f2cedb](https://github.com/PharmGKB/PharmCAT/commit/5f2cedbf08b0bb0e379bcbf410cdc136628fe7fd))
* **data:** update messages ([3780c7d](https://github.com/PharmGKB/PharmCAT/commit/3780c7d1d1cdbb3f1508d456b35e1875790c93a2))
* **datamanager:** fix exemptions for ignored positions/alleles ([ee9a41e](https://github.com/PharmGKB/PharmCAT/commit/ee9a41ecca99b08660fc83a18cc4e5f994e88a19))
* **datamanager:** fix logic and use proper exit code on error ([1ca34a0](https://github.com/PharmGKB/PharmCAT/commit/1ca34a0bbaff7fdaf686f20d9f3ead33a10e2a56))
* **datamanager:** handle 429 error codes ([28b4422](https://github.com/PharmGKB/PharmCAT/commit/28b4422ebca1baff6caa9fde5007c1722f7290b6))
* **datamanager:** improve -sdl handling ([c72a2e8](https://github.com/PharmGKB/PharmCAT/commit/c72a2e82efffe88b1100d56c2d205f25a2689734))
* **datamanager:** support HGVS-based positions in exemptions ([584d552](https://github.com/PharmGKB/PharmCAT/commit/584d552118ade52e84e270e70dfaa0ce12d2b2fa))
* **docker:** update samtools versions ([2486315](https://github.com/PharmGKB/PharmCAT/commit/24863159bb85e12579f80046ab8dee12a816fbf6))
* **namedallelematcher:** add effectively phased property ([397ad5c](https://github.com/PharmGKB/PharmCAT/commit/397ad5cf82f1882d7a45dc3ab5fd0bb5db2b6c66))
* **namedallelematcher:** add runtime metadata ([d988a77](https://github.com/PharmGKB/PharmCAT/commit/d988a77914be00a9434fec9b0d7f55938f06b53f))
* **namedallelematcher:** add wobble support ([1200b1f](https://github.com/PharmGKB/PharmCAT/commit/1200b1fb5bcd569b321b4e36a514e627ffdf38c0))
* **namedallelematcher:** call haplotypes for DPYD if no exact (effectively phased) diplotype match ([492be33](https://github.com/PharmGKB/PharmCAT/commit/492be3367247c99b4d3dd002a6459d8a6eda21cb))
* **namedallelematcher:** fix handling of DPYD Reference ([aa4d095](https://github.com/PharmGKB/PharmCAT/commit/aa4d095af289da4a5f1e0cb88e57bd77669eeaae))
* **namedallelematcher:** fix hetero pair matching in combinations ([9d45ee3](https://github.com/PharmGKB/PharmCAT/commit/9d45ee38363eacf1278acab8b44a3a503fe311e5))
* **namedallelematcher:** improve combination scoring and support off-reference partials ([439b6ba](https://github.com/PharmGKB/PharmCAT/commit/439b6bab1fbd286f2609683d4f115a63ba62ea58))
* **namedallelematcher:** improve DPYD support ([1adbec1](https://github.com/PharmGKB/PharmCAT/commit/1adbec127e7c488d5854065ced2b5abee20ad361))
* **namedallelematcher:** improve matcher html output ([93e75df](https://github.com/PharmGKB/PharmCAT/commit/93e75df9e16ed82bc6c44f2b36caf837d6006f82))
* **namedallelematcher:** properly report phased status ([b774b59](https://github.com/PharmGKB/PharmCAT/commit/b774b59cce1d026b0627f50f88b76cc3ed37e3dc))
* **namedallelematcher:** sort variants by VCF position ([7a2980a](https://github.com/PharmGKB/PharmCAT/commit/7a2980a6a3c42e2f211b70be20a8b2c3731e5f3f))
* **namedallelematcher:** update combination name style ([730af57](https://github.com/PharmGKB/PharmCAT/commit/730af5725c7004ee75c3fd4f72d2137d602ed71a))
* **namedallelematcher:** when assuming reference, use reference for position if reference named allele has wobble ([aca267e](https://github.com/PharmGKB/PharmCAT/commit/aca267efd961876cc5b3bc02debccdc18fc08a2a))
* **pharmcat:** add batch cli ([f25fe58](https://github.com/PharmGKB/PharmCAT/commit/f25fe587b9c7539400d12dfd0996d5d5ccfacfcf))
* **pharmcat:** cannot call System.exit or tests will fail ([789da71](https://github.com/PharmGKB/PharmCAT/commit/789da71a5f5a1a3538cf0524a039fd6edcfdc2d5))
* **pharmcat:** default to compact mode ([6989be0](https://github.com/PharmGKB/PharmCAT/commit/6989be02de6867637dc2acbc85ab2e1bee79f3c0))
* **pharmcat:** exit with proper exit codes ([6b306b6](https://github.com/PharmGKB/PharmCAT/commit/6b306b61401ec4b804346ea672bf1b6522006f72))
* **pharmcat:** fix missing variant warnings when using serialized matcher data ([ed34e28](https://github.com/PharmGKB/PharmCAT/commit/ed34e28b6dfbfd41ae28573c61e4b3f857b6d763))
* **pharmcat:** maintain consistent base output file name ([8ba7b6e](https://github.com/PharmGKB/PharmCAT/commit/8ba7b6e82466b2ab35288ab0bcbc022d6fb98787)), closes [#113](https://github.com/PharmGKB/PharmCAT/issues/113)
* **phenotyper:** add support for calling CYP2D6 ([aaa598a](https://github.com/PharmGKB/PharmCAT/commit/aaa598a4bc4d3f949b459c37754e8cd36814984d))
* **phenotyper:** allow diplotype and phenotype data in the outside calls ([03dd114](https://github.com/PharmGKB/PharmCAT/commit/03dd1146f6daea9e0f5436bf761769c537e81a65))
* **phenotyper:** avoid NPE when applying messages ([fd07844](https://github.com/PharmGKB/PharmCAT/commit/fd07844f25dc26c727c2265883be9d1c547b723d))
* **phenotyper:** fix handling replacement of outside call for GeneReports in Phenotyper ([c62d888](https://github.com/PharmGKB/PharmCAT/commit/c62d888cee391b5ea0693ab3c7afb31d7377e5cb))
* **phenotyper:** fix how DPYD phased alleles are reduced for lookup in Reporter ([25493be](https://github.com/PharmGKB/PharmCAT/commit/25493be0c6a0a2b090959d669105821c88f2edd5))
* **phenotyper:** reorganize OutsideCall into phenotype package ([5cbeb14](https://github.com/PharmGKB/PharmCAT/commit/5cbeb14ca2589064533c73f5e7f1587c1eebf9bb))
* **phenotyper:** standardize GSON usage ([79407e1](https://github.com/PharmGKB/PharmCAT/commit/79407e10edd098d14c2bc46fb592ba0d215fa7d6))
* **preprocessor:** correct phasing status for multiallelic positions ([59fb6b8](https://github.com/PharmGKB/PharmCAT/commit/59fb6b8f9cedf7bd86d0febb86baa8afc8551141)), closes [#102](https://github.com/PharmGKB/PharmCAT/issues/102)
* **preprocessor:** correct phasing status for multiallelic positions ([52cc411](https://github.com/PharmGKB/PharmCAT/commit/52cc41157953110a4aa22349ee696bf31fc31de2)), closes [#102](https://github.com/PharmGKB/PharmCAT/issues/102)
* **preprocessor:** correct phasing status for multiallelic positions with mismatching alt ([8bbb9a6](https://github.com/PharmGKB/PharmCAT/commit/8bbb9a6f85bd1a446408e809c6f9dfaa54a79253)), closes [#102](https://github.com/PharmGKB/PharmCAT/issues/102)
* **preprocessor:** fix bug where VCF fields are not updated ([af604db](https://github.com/PharmGKB/PharmCAT/commit/af604db918a218c61a857f061d147eb206cd1a5e))
* **preprocessor:** harmonize arguments with PharmCAT ([b98c8ef](https://github.com/PharmGKB/PharmCAT/commit/b98c8ef05603526441cdb0ef65ad2371ab5b9464))
* **preprocessor:** keep the INFO/PX from refVcf in the output ([7bb3d00](https://github.com/PharmGKB/PharmCAT/commit/7bb3d0006e9aebd59ab61df48f4889500fd854f4))
* **preprocessor:** move bcftools and bgzip versions to global variables ([3b4ffda](https://github.com/PharmGKB/PharmCAT/commit/3b4ffda8de20e2b124fafd8a6556da22d71401f5))
* **preprocessor:** remove a line of test codes ([24a5881](https://github.com/PharmGKB/PharmCAT/commit/24a58810d9cb7db4c1780524621fd8fd5ddd6bbc))
* **preprocessor:** remove pre-existing .tbi index file ([7dd8c45](https://github.com/PharmGKB/PharmCAT/commit/7dd8c45ccf8f4893331592abce835870fbe470e1))
* **preprocessor:** revert the changes on .bgz which is not the default file extension of bgzip ([5b8e39c](https://github.com/PharmGKB/PharmCAT/commit/5b8e39c20c06b9cf70bccfcd46bbb388301abd06))
* **preprocessor:** sort non-PGx variants by genomic positions to prevent sorting error ([0b52234](https://github.com/PharmGKB/PharmCAT/commit/0b52234c4c4d4eee543a0ad92e93d7b2591589b7))
* **preprocessor:** update the default output suffix ([dc80699](https://github.com/PharmGKB/PharmCAT/commit/dc80699af3b37f1f8eeda4bb27283630d3b1ec94))
* **preprocessor:** use .bgz as a bgzipped file extension for clarify ([6b0e96f](https://github.com/PharmGKB/PharmCAT/commit/6b0e96f6ec6e4f4772b6a731416c5174c6231233))
* **preprocessor:** use sample IDs as the default output prefix ([b25b478](https://github.com/PharmGKB/PharmCAT/commit/b25b478e8f2ae5e3449e25b7a124b9eb255bc542))
* **preprocessor:** use the .bgz for bgzipped files ([9df0fa5](https://github.com/PharmGKB/PharmCAT/commit/9df0fa52681605da28898180469f79fff3672d6c))
* **preprocessor:** warn and quit if a lower version of bcftools is used ([49b3d29](https://github.com/PharmGKB/PharmCAT/commit/49b3d295f16d5e8e1e775056e64a23895e3202b5))
* **reporter:** add support for CPIC version ([b6b4714](https://github.com/PharmGKB/PharmCAT/commit/b6b4714f37615c389a545fde614851d02d732789))
* **reporter:** add validation for messages ([530c88b](https://github.com/PharmGKB/PharmCAT/commit/530c88b95b347101845f6daba343089f6fb3edfa))
* **reporter:** cleanup and use correct section name ([cea8f15](https://github.com/PharmGKB/PharmCAT/commit/cea8f15d5f9de66e5de532114c736a1fd35a444b))
* **reporter:** cleanup api ([87bf8c8](https://github.com/PharmGKB/PharmCAT/commit/87bf8c8a7b24c5bf3cbb7bf19743eaa59c03029e))
* **reporter:** correctly fill CYP2D6 copy number diplotype ([8d68b1e](https://github.com/PharmGKB/PharmCAT/commit/8d68b1ec49a3dfb089c77452118f8d6079f3fa91))
* **reporter:** don't store sample-specific info in DPWG data model ([06c3ed9](https://github.com/PharmGKB/PharmCAT/commit/06c3ed9f676e77194a5dbda1d6f4a2b9fae9dedf))
* **reporter:** extract TextConstants ([fdf51bb](https://github.com/PharmGKB/PharmCAT/commit/fdf51bb726a0659cd8a47a1d9303992742697c3c))
* **reporter:** fix allele presence matching for DPWG guidelines ([bdca135](https://github.com/PharmGKB/PharmCAT/commit/bdca135d95035dd9f840a1b82b34a38a0ce03a5e))
* **reporter:** fix bad references to ReportContext and DrugLink comparison ([c89ca70](https://github.com/PharmGKB/PharmCAT/commit/c89ca70d168bd48851bb0c993566a7afcaa2f4d9))
* **reporter:** fix bug with calculating possible genotypes for DPWG guidelines ([f0cc372](https://github.com/PharmGKB/PharmCAT/commit/f0cc372b7655236c1635e7cc906464b16f29477d))
* **reporter:** fix comparison of drug objects ([7289b0c](https://github.com/PharmGKB/PharmCAT/commit/7289b0c89fc5d2acdd9bbec7fc835c64c0337d79))
* **reporter:** fix duplication of drugs in gene summary ([d53fe0b](https://github.com/PharmGKB/PharmCAT/commit/d53fe0bb7a21337548c42aed3f465fdeea4e2450))
* **reporter:** fix function lookup when second allele is not present ([872f690](https://github.com/PharmGKB/PharmCAT/commit/872f690699167a4ac8685e09fca396e29a4ebb89))
* **reporter:** fix HLA group names to work with phenotype comparison ([3ab2356](https://github.com/PharmGKB/PharmCAT/commit/3ab23561ca44b9a2fdc2105d817de973bacd83b5))
* **reporter:** fix unclosed HTML element in template ([8b248ea](https://github.com/PharmGKB/PharmCAT/commit/8b248ea7b6cddce135983c936e29a79cff7eafb0))
* **reporter:** fix warfarin flowchart ([204bef9](https://github.com/PharmGKB/PharmCAT/commit/204bef92ceee40f88a1f65a9afd35d4e54433f35))
* **reporter:** force background colors in print media ([9d714bf](https://github.com/PharmGKB/PharmCAT/commit/9d714bf97c2eea217efec73992c67d5320af07c8))
* **reporter:** improve message handling to support source-specific messages and warfarin craziness ([9744883](https://github.com/PharmGKB/PharmCAT/commit/9744883f8c3c4eb6880d38b1d7b96165cf41cff8))
* **reporter:** improve outside call handling ([a580e32](https://github.com/PharmGKB/PharmCAT/commit/a580e322c6216de530a5ac07fe77523b3dadee47))
* **reporter:** make OutsideCallParser tolerate empty lines ([78c1b36](https://github.com/PharmGKB/PharmCAT/commit/78c1b36a4f246dd54407511e95dec650e04c1999))
* **reporter:** more fixes for problems introduced with Diplotype refactor ([300a775](https://github.com/PharmGKB/PharmCAT/commit/300a775fc10b919f33ca3316eaa572206def708b))
* **reporter:** more improvements and messaging tweaks ([07781a3](https://github.com/PharmGKB/PharmCAT/commit/07781a3a1763d7ff5d9d84e449e61b27a644696f))
* **reporter:** move DpydCaller into reporter.caller package ([8f7220e](https://github.com/PharmGKB/PharmCAT/commit/8f7220eb6ab7556bac2b32077e97f8d90ea88c78))
* **reporter:** move title, date, and version back into ReportContext ([ebb4aa3](https://github.com/PharmGKB/PharmCAT/commit/ebb4aa37d76fd176799a67f825cfd8efc72c7518))
* **reporter:** outside call now sets source diplotypes ([e2bc62e](https://github.com/PharmGKB/PharmCAT/commit/e2bc62e082a3518fac520e7aed6701dee1a1f46e))
* **reporter:** rename LeastFunctionUtils to DpydCaller ([1dabc8e](https://github.com/PharmGKB/PharmCAT/commit/1dabc8e0bfaae0c6863f51603372ff64c2db908d))
* **reporter:** render recommendation HTML properly ([1145479](https://github.com/PharmGKB/PharmCAT/commit/11454793f1f42fe6ce428eaa4b57d4c213e5494b))
* **reporter:** reorganize message handling ([06c4056](https://github.com/PharmGKB/PharmCAT/commit/06c4056582214029272d2db8c470e8ad42f27f82))
* **reporter:** reporter improvements ([f418167](https://github.com/PharmGKB/PharmCAT/commit/f418167028e79cd9c0697d20baa3427e20c8e5aa))
* **reporter:** show drug annotations in the report again ([e2daaf2](https://github.com/PharmGKB/PharmCAT/commit/e2daaf291841ed79664a3d581c450c11aeabfc60))
* **reporter:** standardize GSON usage and use Env instead of using new DefinitionReader ([31cf889](https://github.com/PharmGKB/PharmCAT/commit/31cf889eefc49f07e835a8de62b5406dde6d6c01))
* **reporter:** support inferring CYP2D6 copy number ([1448764](https://github.com/PharmGKB/PharmCAT/commit/1448764d62cc030d09206f88470d16bd02d778fd))
* **reporter:** update missing variant input display ([9e0fe5a](https://github.com/PharmGKB/PharmCAT/commit/9e0fe5a1700188b3e924bd65ceb105d78c4a3f22))
* **reporter:** use unicode GTE ([84843e3](https://github.com/PharmGKB/PharmCAT/commit/84843e32e0fe45230984e26d0009235b78ec057b))
* **reporter:** validate that PharmGKB annotations contain groups ([43340f8](https://github.com/PharmGKB/PharmCAT/commit/43340f8b27532c43401b5ae034f220b701a77684))
* **website:** fix typos and broken links ([5cdfc87](https://github.com/PharmGKB/PharmCAT/commit/5cdfc878157e574645bd41a4e9bac9f3709b691f))


### Performance Improvements

* **namedallelematcher:** cache allele lookups ([13731b2](https://github.com/PharmGKB/PharmCAT/commit/13731b2059a4f5a8228928e119c1bf682d2d0afd))
* **pharmcat:** skip reading/writing files if possible ([37c0491](https://github.com/PharmGKB/PharmCAT/commit/37c0491e3efbfccca9adbe67b095c673a6b01fe1))

## [1.8.0](https://github.com/PharmGKB/PharmCAT/compare/v1.7.0...v1.8.0) (2022-05-06)


### Features

* update to latest PharmVar (5.1.14) data for CYP2C9 ([2d9de55](https://github.com/PharmGKB/PharmCAT/commit/2d9de55dd94274e6fd451e017526a33a5471843c))


### Bug Fixes

* fix VcfReaderTest for updated wording ([870b3b9](https://github.com/PharmGKB/PharmCAT/commit/870b3b9af9b8e95c515296cc72c49d1a7a311a59))
* **data:** update to CPIC 1.17.1 and PharmVar 5.1.14 ([d205472](https://github.com/PharmGKB/PharmCAT/commit/d20547215f0d13a221dfc393d4f122a1ba49a35a))
* **preprocessor:** clarify the handling of mismatched VCF entries ([b284637](https://github.com/PharmGKB/PharmCAT/commit/b284637d1928681aa993d2b02167b711a012d111))

## [1.7.0](https://github.com/PharmGKB/PharmCAT/compare/v1.6.0...v1.7.0) (2022-04-26)


### Features

* add a tracking event to the download button ([04f2062](https://github.com/PharmGKB/PharmCAT/commit/04f206211171eb68ef7e25efd10e5aff0d1da02c))
* add umami analytics to the pharmcat.org site ([82d8cd8](https://github.com/PharmGKB/PharmCAT/commit/82d8cd8215db45b21d4d38cab09b7958b365d324))
* CYP2D6 code and documentation for StellarPGx ([0b400ac](https://github.com/PharmGKB/PharmCAT/commit/0b400ac09832eabe8c229f6982542a57ee946665))
* update to v1.17 of CPIC and v5.1.12 of PharmVar ([0dcf2c9](https://github.com/PharmGKB/PharmCAT/commit/0dcf2c93d71cb5112fbbe20a46642da2024b7ff5))
* **preprocessor:** handle alt=<*> for INDELs ([776f32a](https://github.com/PharmGKB/PharmCAT/commit/776f32abea5bbb6489f552a48cae75a4743bd568))
* **reporter:** add a "test mode" to the Reporter ([7799d91](https://github.com/PharmGKB/PharmCAT/commit/7799d9118a6ea11dad398353382226525a287e01))
* **reporter:** add outside phenotype calls and support allele status genes ([d528d7a](https://github.com/PharmGKB/PharmCAT/commit/d528d7a92343ea20a8808aef4cd64729b97dac87))


### Bug Fixes

* fix command line arg for supplying your own named alleles ([4a8c84f](https://github.com/PharmGKB/PharmCAT/commit/4a8c84fa077d869b619e8e603509a7f2dd73fe6a))
* update site config ([07d23cc](https://github.com/PharmGKB/PharmCAT/commit/07d23cc0dea146a22db26d79f6f73ba52b185758))
* **namedallelematcher:** improve warnings about structural variations ([63903df](https://github.com/PharmGKB/PharmCAT/commit/63903df00f8c1fc744920a0571d3e35ad416f0bc))
* **preprocessor:** handle alt=<*> (unspecific alleles) for SNPs ([9c70001](https://github.com/PharmGKB/PharmCAT/commit/9c70001b6c8b393c46a977952fcf53358e92dd3e))
* **reporter:** fix handling of G6PD ([cbcfb05](https://github.com/PharmGKB/PharmCAT/commit/cbcfb050ac15269a319af1cb23025b278c7cbbdf))
* **reporter:** fix test outside call files for new syntax ([39ed203](https://github.com/PharmGKB/PharmCAT/commit/39ed20328a2ab6efd083aa5ee8cd80eddc5f251a))
* **reporter:** hide genes that are not reportable in the genotype table of the report ([51a1bf7](https://github.com/PharmGKB/PharmCAT/commit/51a1bf7ffc4e51451ebe7b3909a2e45fbaf6e82f))

## [1.6.0](https://github.com/PharmGKB/PharmCAT/compare/v1.5.1...v1.6.0) (2022-03-31)


### Features

* pharmcat.org website redesign and new content ([48cd154](https://github.com/PharmGKB/PharmCAT/commit/48cd15486bd342c96473e633f19ce1a735eb647b))
* **website:** tweak the website styling and layout ([b52b7d6](https://github.com/PharmGKB/PharmCAT/commit/b52b7d6f2bdd820cf506aa774c4ccd7beb5c1da3))


### Bug Fixes

* add more clarifying info to TestVcfBuilder alt allele mismatch message ([63d0dfd](https://github.com/PharmGKB/PharmCAT/commit/63d0dfd707d52317540d1a4b9095a8d190f3b69f))
* fix bundle call for running local jekyll ([a1034a7](https://github.com/PharmGKB/PharmCAT/commit/a1034a7c61494e2ba946775e3f0fdce37e0da1b2))
* fix CLI arg description for Phenotyper ([f31085c](https://github.com/PharmGKB/PharmCAT/commit/f31085c279c4ed163c665b6af0ebee438076bbc7))
* fix jekyll front matter on disclaimers page ([a2ecb79](https://github.com/PharmGKB/PharmCAT/commit/a2ecb790559b871d60767e15e9e40cd64f41f525))
* fix permissions on VCF scripts ([3d5cb34](https://github.com/PharmGKB/PharmCAT/commit/3d5cb3403f3755096bd4d0020d24077233093b65)), closes [#89](https://github.com/PharmGKB/PharmCAT/issues/89)
* **data:** update to CPIC 1.16 ([5ee8d37](https://github.com/PharmGKB/PharmCAT/commit/5ee8d37e7b4560c6db1c74eb97f2855634c553ce))
* **datamanager:** correctly loading definitions in dataManager when skipping alleles ([2687635](https://github.com/PharmGKB/PharmCAT/commit/26876359a58944a299be618e4e2760c85e3f6b53))
* **datamanager:** improve error when encounter external service error ([93de324](https://github.com/PharmGKB/PharmCAT/commit/93de324bcbccf5f45ebb7eabf2afdef2bee91a38))
* **docker:** make sure scripts are executable ([dfc080f](https://github.com/PharmGKB/PharmCAT/commit/dfc080f305da4a8e7e26ff78b38ee180ccefd3c0)), closes [#89](https://github.com/PharmGKB/PharmCAT/issues/89)
* **docker:** use docker 3.9 to work around numpy incompatibility ([44cf6d1](https://github.com/PharmGKB/PharmCAT/commit/44cf6d16552132c156bf44f4aed72dc3778af3fc))
* **namedallelematcher:** discard position with AD field ([6b717db](https://github.com/PharmGKB/PharmCAT/commit/6b717db24f9e64ab06f943958665dab7c3b71be7))
* **namedallelematcher:** do not discard position if novel ALT allele is found ([ba48472](https://github.com/PharmGKB/PharmCAT/commit/ba48472e4f3d44281f6efecaf0587f7acefe7972))
* **namedallelematcher:** handle `.` AD value ([2591ae9](https://github.com/PharmGKB/PharmCAT/commit/2591ae94fdcda24fdd88ec9bd9a4061c0def46a9))
* **namedallelematcher:** improve AD field handling (only catch reference overlap) ([cb152c6](https://github.com/PharmGKB/PharmCAT/commit/cb152c64399299bad9ecf2edd98abbefef2fe559))
* **namedallelematcher:** improve checking for unexpected ALT ([f74b309](https://github.com/PharmGKB/PharmCAT/commit/f74b309202affb07f0c0d7c35ff18f5a4b801346))
* **preprocessor:** improved way to identify block gVCF ([b57a6e2](https://github.com/PharmGKB/PharmCAT/commit/b57a6e2b1bb31cbaa42e5e08a5e883e83d35c0cc)), closes [#79](https://github.com/PharmGKB/PharmCAT/issues/79)
* **preprocessor:** sort VCF in a way that the non-PGx variants that occur at the PGx positions will appear after the line of the PGx variants ([3a2be37](https://github.com/PharmGKB/PharmCAT/commit/3a2be374a4973708aaa50dafae95371e7b0c1400)), closes [#95](https://github.com/PharmGKB/PharmCAT/issues/95)
* **reporter:** fix total gene count in report genotypes table ([02fd57d](https://github.com/PharmGKB/PharmCAT/commit/02fd57d4d3a30388c07847d22bc87669c0329d9a))
* **reporter:** make DrugLinks comparable to sort properly in final output ([501db22](https://github.com/PharmGKB/PharmCAT/commit/501db222b196b01100bb16c7cf8367d4c1ef0bab))
* **reporter:** update more PharmCATTest tests to new wrapper ([89e5354](https://github.com/PharmGKB/PharmCAT/commit/89e53548584f5ba8c7bedf2ec876954fdfb1aab0))


### Reverts

* update TPMT test for new calling rules ([63f4775](https://github.com/PharmGKB/PharmCAT/commit/63f4775e20cea117fa8ea8e61ea9dc3f31e8a644))

### [1.5.1](https://github.com/PharmGKB/PharmCAT/compare/v1.5.0...v1.5.1) (2022-02-22)


### Bug Fixes

* **data:** add ABCG2 ([92083db](https://github.com/PharmGKB/PharmCAT/commit/92083dbbe4bfdf20b32aa312960224b7de0cfda4))
* **reporter:** hide gene in the genotype summary table if no data present ([9db9de1](https://github.com/PharmGKB/PharmCAT/commit/9db9de16d72885b155616d85b09b731ac62f10bc))

## [1.5.0](https://github.com/PharmGKB/PharmCAT/compare/v1.4.0...v1.5.0) (2022-02-19)


### Features

* **reporter:** show Matcher variant warnings in the final report ([c247c99](https://github.com/PharmGKB/PharmCAT/commit/c247c99254427e22df4530ccdd656b49a1f4120b))
* **preprocessor:** flag non-PGx variants at PGx positions ([908f6d9](https://github.com/PharmGKB/PharmCAT/commit/908f6d9d83f867e7a496af0c25b73ce9f3cf29fb)), closes [#87](https://github.com/PharmGKB/PharmCAT/issues/87)


### Bug Fixes

* **data:** update to CPIC 1.14 ([e5ec432](https://github.com/PharmGKB/PharmCAT/commit/e5ec4324c8854e4c83817e995ac600e4b90d7e1c))
* **namedallelematcher:** add novel ALT warning ([0ed4462](https://github.com/PharmGKB/PharmCAT/commit/0ed44629527ad67dc0001791ac468ecceb453f8e))
* **namedallelematcher:** add support for PCATxALT and PCATxREF filters from preprocessor ([a81e35c](https://github.com/PharmGKB/PharmCAT/commit/a81e35c7e4ac5d5338a1f829c9ba1a9a67867c96))
* **preprocessor:** reading of input file list and sample list ([99d472c](https://github.com/PharmGKB/PharmCAT/commit/99d472c62c58fd92d1a065f8dee604bc2ceac9f7)), closes [#88](https://github.com/PharmGKB/PharmCAT/issues/88)
* **preprocessor:** remove key of chromosome positions only if the key is present in the dictionary ([ebf5ac2](https://github.com/PharmGKB/PharmCAT/commit/ebf5ac2d8d74d3472fe7c7530a4d045811fa6918))
* **preprocessor:** remove key of chromosome positions only if the key is present in the dictionary ([0177a38](https://github.com/PharmGKB/PharmCAT/commit/0177a384287a4ada2bbd97687b6453cd3124a0e6))
* **preprocessor:** remove key only if the key is present in the dictionary ([2f29fd1](https://github.com/PharmGKB/PharmCAT/commit/2f29fd1c31c4a54801a4681041242e08c2c47607))
* **preprocessor:** remove PASS if the position is flagged for PharmCAT; update FILTER flag descriptions ([f06c8c0](https://github.com/PharmGKB/PharmCAT/commit/f06c8c0900cbb84823da58f9f9ba513aea92268f))

## [1.4.0](https://github.com/PharmGKB/PharmCAT/compare/v1.3.1...v1.4.0) (2022-01-28)


### Features

* **data:** update data for clopidogrel guideline update ([b80a2ab](https://github.com/PharmGKB/PharmCAT/commit/b80a2ab745c9669a3939452f7a5f698f4b92e48d))
* **data:** update position data ([fad0485](https://github.com/PharmGKB/PharmCAT/commit/fad0485ee6218e57da143a2ebccc911b32ee979e))


### Bug Fixes

* **datamanager:** do not update docs if allele information not loaded ([e5ca7ac](https://github.com/PharmGKB/PharmCAT/commit/e5ca7accf7ee23677d5884a657712227bed34b64))
* **namedAlleleMatcher:** warn if ref in definition does not match ref in VCF ([e188e41](https://github.com/PharmGKB/PharmCAT/commit/e188e416bf8983558330402bcdc82e5c2b541419))
* **preprocessor:** detect VCF samples that contains ',' which violates the VCF convention ([59abc8a](https://github.com/PharmGKB/PharmCAT/commit/59abc8aa344e85703e7c7e7bfe1411479f029ef8))
* **preprocessor:** homozygous reference at a single-nucleotide locus will not infer the genotype status of the INDELs at the same genomic position ([261531b](https://github.com/PharmGKB/PharmCAT/commit/261531b24844df0eca7871644548be77a222c1f7))
* **preprocessor:** improve annotations of ID and info columns ([e0b8ba8](https://github.com/PharmGKB/PharmCAT/commit/e0b8ba87d8425e0a007e09b1c93e3defcc238040))
* **preprocessor:** remove redundant homozygous reference check ([bd8ba92](https://github.com/PharmGKB/PharmCAT/commit/bd8ba921140e9813a74febc86ef8eaa332e81aa0))

### [1.3.1](https://github.com/PharmGKB/PharmCAT/compare/v1.3.0...v1.3.1) (2022-01-14)


### Bug Fixes

* **data:** CPIC update ([097b275](https://github.com/PharmGKB/PharmCAT/commit/097b27597b2cb04aa83d1d0f58567c7eb0992845))

## [1.3.0](https://github.com/PharmGKB/PharmCAT/compare/v1.2.1...v1.3.0) (2021-12-09)


### Features

* **preprocessor:** improve support for phased data ("--phased") ([52f6ed0](https://github.com/PharmGKB/PharmCAT/commit/52f6ed0113445c9aef16e1972a71db85c92dc812)), closes [#75](https://github.com/PharmGKB/PharmCAT/issues/75) [#78](https://github.com/PharmGKB/PharmCAT/issues/78)


### Bug Fixes

* **data:** CPIC update ([e741c7f](https://github.com/PharmGKB/PharmCAT/commit/e741c7f991cbe0fda35839ceeef5340fc2112ceb))
* **preprocessor:** add missing multiallelic variants/positions as phased and bcftools determines phasing by GT delimiter accordingly ([f7762ad](https://github.com/PharmGKB/PharmCAT/commit/f7762adb6cb77b764dd2544183b7cb3b33e04f71)), closes [#78](https://github.com/PharmGKB/PharmCAT/issues/78)
* **preprocessor:** fix for PGx positions with missing ALT ([e2592b2](https://github.com/PharmGKB/PharmCAT/commit/e2592b2e3f12a44566140753aac51a8d8bcc9240)), closes [#77](https://github.com/PharmGKB/PharmCAT/issues/77)
* **preprocessor:** fix output dir of a temp ([f726303](https://github.com/PharmGKB/PharmCAT/commit/f72630345db80920a8869127564e6cf87b628f98))
* **preprocessor:** interrupt and print a warning message if a gVCF input is detected ([441a384](https://github.com/PharmGKB/PharmCAT/commit/441a38474b60e1918e4a7ce0ca9d7198b5408b02))

### [1.2.1](https://github.com/PharmGKB/PharmCAT/compare/v1.2.0...v1.2.1) (2021-11-18)


### Bug Fixes

* **data:** fix bad genotype in a CYP2C19 test case ([0a77c77](https://github.com/PharmGKB/PharmCAT/commit/0a77c7715ee86a81bbccebd202ae488ec83e31a2))
* **DataManager:** support wobble code in reference allele ([ada5a3a](https://github.com/PharmGKB/PharmCAT/commit/ada5a3a67e091ba53a309966144722c2f520c995))
* **DataManager:** treat HGVS dup as a form of repeat [2] ([81135db](https://github.com/PharmGKB/PharmCAT/commit/81135db70719a0f1e71e62e86e9687f0c550c7ca))
* **preprocessor:** fix vcf header parsing error ([b5c9814](https://github.com/PharmGKB/PharmCAT/commit/b5c981425d12856c15bf6ea39145e276f5a73ca5))

## [1.2.0](https://github.com/PharmGKB/PharmCAT/compare/v1.1.0...v1.2.0) (2021-10-27)


### Features

* set missing positions to ref ([d80e8a7](https://github.com/PharmGKB/PharmCAT/commit/d80e8a7c0be39c5ccc83b5d9b85f4e004ea52d39))
* **data:** update to CPIC v1.10 ([0547340](https://github.com/PharmGKB/PharmCAT/commit/05473404505229ce76493552a56615ff5d3a017a))


### Bug Fixes

* remove UGT1A1 special handling and add more SLCO1B1 examples ([74c9ae8](https://github.com/PharmGKB/PharmCAT/commit/74c9ae8004ff20c6153ec3d170c373ccc43864ff))
* update vcf header and properly sort vcf after normalization ([e512bc3](https://github.com/PharmGKB/PharmCAT/commit/e512bc321c86ae14596f4475bf5423f757bb5e24))
* validate bgzip ([78ccd71](https://github.com/PharmGKB/PharmCAT/commit/78ccd7187f12cd7c875a358da84e1efe8b525bf1))
* **data:** update SLC01B1 data ([47b572a](https://github.com/PharmGKB/PharmCAT/commit/47b572a3ebdb4e2bb80e0a23d145a6a1d064d33c))
* **docker:** update docker to use bgzipped reference FASTA ([15e5977](https://github.com/PharmGKB/PharmCAT/commit/15e597796cfc115f7681de2c8124890c79855ac3))
* **docker:** update docker to use bgzipped reference FASTA ([9b594f6](https://github.com/PharmGKB/PharmCAT/commit/9b594f6b6b3e1ecd3d13df88c70986851a51e1fc))
* **NamedAlleleMatcher:** improve warning message when GT in VCF doesn't have 2 alleles ([890ae92](https://github.com/PharmGKB/PharmCAT/commit/890ae9206d25a527844d7a65f55e19ca1c9d4043))
* **preprocessor:** if output_folder is not specified, use parent directory of input ([fef2722](https://github.com/PharmGKB/PharmCAT/commit/fef2722260ee5a15151a2345b1a44e1b4c6f039f))
* **preprocessor:** improve how reference FASTA is obtained ([9860ce2](https://github.com/PharmGKB/PharmCAT/commit/9860ce28df9844058a20bcad9bf21d2a3c9d4fbb))
* **preprocessor:** update usage docs ([0faf08e](https://github.com/PharmGKB/PharmCAT/commit/0faf08ea8126b414e8995a2c3da2e90f4cc2628c))

## [1.1.0](https://github.com/PharmGKB/PharmCAT/compare/v1.0.0...v1.1.0) (2021-10-14)


### Features

* default '--ref_pgx_vcf' to 'pharmcat_positions.vcf.bgz' in the current working directory ([eb34576](https://github.com/PharmGKB/PharmCAT/commit/eb3457642abd6a74ba1e2596624398cfb23abf2e))
* make output directory optional ([55c244b](https://github.com/PharmGKB/PharmCAT/commit/55c244b62564fffb01ca9d4da53862bd744f364b)), closes [#68](https://github.com/PharmGKB/PharmCAT/issues/68)
* normalize "chrMT" to "chrM" ([509c010](https://github.com/PharmGKB/PharmCAT/commit/509c010bf8381d46cda1e614f1cff4feda3e67e6))
* output dir of preprocessor now defaults to the dir of input VCF ([c677e61](https://github.com/PharmGKB/PharmCAT/commit/c677e6175e7e4aaa1847cd0f7334d24dc849869a))


### Bug Fixes

* display version with --version flag ([f7f6bbe](https://github.com/PharmGKB/PharmCAT/commit/f7f6bbe9fe3f7808dba8e6a9863fe6c56d395ac4))
* include URL to docs when multisample VCF is found ([6105bcb](https://github.com/PharmGKB/PharmCAT/commit/6105bcb836124aabd9d52cd5a50cb57816da4551))
* normalize "chrom" field to chrM for mitochondria ([da2a456](https://github.com/PharmGKB/PharmCAT/commit/da2a456cd2b7707f55b3c91af99698ccca3c9676))
* remove pre-release note in PharmCAT runtime ([81e9233](https://github.com/PharmGKB/PharmCAT/commit/81e9233b821baebbcd619f04c2b21f7e3b6b1fe7))
* sort pharmcat_positions.vcf, add support for .bgz and .tbi of pharmcat_positions.vcf ([2434f56](https://github.com/PharmGKB/PharmCAT/commit/2434f5634cb1ed1d45484e720e103a254024f248))
* update processor details to v1.0.0 ([ac3d001](https://github.com/PharmGKB/PharmCAT/commit/ac3d001fe35b6fa01064a0877e92ed4bc9b1f385))

## [1.0.0](https://github.com/PharmGKB/PharmCAT/compare/v0.8.0...v1.0.0) (2021-09-27)


### ⚠ BREAKING CHANGES

* The allele definition format has been updated and is not backwards compatible.
* updating to Java 14

### Features

* add "pj" flag to PharmCAT class for writing Phenotyper output to a JSON file ([5986b66](https://github.com/PharmGKB/PharmCAT/commit/5986b66c9af7b1543df34022a4962bb933e39516))
* add a summary page to PharmCAT website ([565f031](https://github.com/PharmGKB/PharmCAT/commit/565f0313f39d693b85a057aa5ce67210f7efbf5f))
* add AutogeneratedVcfTester ([e504c24](https://github.com/PharmGKB/PharmCAT/commit/e504c24871a175f56dd3f85bf2385cad16c04030))
* add CLI option to get all results from NamedAlleleMatcher ([40c4377](https://github.com/PharmGKB/PharmCAT/commit/40c437797151e7b539cec020778e550ae21e0232))
* add CPIC version to Reporter output ([83027f4](https://github.com/PharmGKB/PharmCAT/commit/83027f4c58c189a105be5c33e90f2c7d7401a72d))
* add docker support ([b53f46d](https://github.com/PharmGKB/PharmCAT/commit/b53f46de5849feb6016db8ef00274180c3effae9))
* add drugs file to DataManager and update drugs file ([d604652](https://github.com/PharmGKB/PharmCAT/commit/d604652f819a6d192a9fd844563c1e920926ae6a))
* add exact-match-only to AutogeneratedVcfTester ([fd14cd6](https://github.com/PharmGKB/PharmCAT/commit/fd14cd6023fa0269a94e3c0b074ca6f1beb50c62))
* add messages to drug reports for certain gene calls ([3da72a0](https://github.com/PharmGKB/PharmCAT/commit/3da72a0fe5c5d5640c877482f71425d18aefe192))
* add option to PharmCAT runner to retain all scoring matches ([f8b8ece](https://github.com/PharmGKB/PharmCAT/commit/f8b8ece124fa5e687ea932cd672a4ed922ab7765))
* add support for MT-RNR1 ([6d93598](https://github.com/PharmGKB/PharmCAT/commit/6d93598d26df1c8c6b12e74a3fdcda4939a4cd32))
* add warning messages for ambiguous diplotype calls ([2c2cc37](https://github.com/PharmGKB/PharmCAT/commit/2c2cc37456b7ed9149970075b92418356c4b51da))
* data update from CPIC and related changes ([3d23a85](https://github.com/PharmGKB/PharmCAT/commit/3d23a857b5f9d3cc24b8d21f6dff72c5bac36cee))
* extract only exactly matched PGx variants (used to based on position) ([e101d27](https://github.com/PharmGKB/PharmCAT/commit/e101d278a11344f5e714562819121c3c5de40af2))
* handle unassigned function alleles ([cebfda9](https://github.com/PharmGKB/PharmCAT/commit/cebfda9d5b605aca218cc2953a4bcb3caacf4ce2))
* make an explicit list of "reportable" drugs ([99bf3b4](https://github.com/PharmGKB/PharmCAT/commit/99bf3b45fae51606034071707881383cac457821))
* move CYP2D6 to list of preferred outside calls in summary report ([8d07f60](https://github.com/PharmGKB/PharmCAT/commit/8d07f60bec3a8fbe5eec812cd38b7f55030fb3f5))
* new unphased data note in final report ([826cbb5](https://github.com/PharmGKB/PharmCAT/commit/826cbb5752860e5e11239f5857a06a4c8327f484))
* normalize alleles for VCF ([bfd37d8](https://github.com/PharmGKB/PharmCAT/commit/bfd37d8614f8a2bd5705c99a2cc1a0f7be00589d))
* option to keep intermediate files ([882990b](https://github.com/PharmGKB/PharmCAT/commit/882990b3ce494cc39232586790ddf80dd1a6d331))
* option to provide a list of vcf files ([dbef0c4](https://github.com/PharmGKB/PharmCAT/commit/dbef0c4d9e95e86cac0d5b6d76d27121624948ab))
* show matching diplotypes in final report recommendations sections ([de18261](https://github.com/PharmGKB/PharmCAT/commit/de18261d117c8931b1a897be8c22509f1c50772f))
* support new message annotation matching for ambiguous het calls ([831fb79](https://github.com/PharmGKB/PharmCAT/commit/831fb798822d042867ac5188f8e72b64e2a01321))
* take a file of samples to preprocess ([b0f50f2](https://github.com/PharmGKB/PharmCAT/commit/b0f50f26469d295e839337573a68488ed3d76015))
* update report disclaimer template to match website ([75d1af3](https://github.com/PharmGKB/PharmCAT/commit/75d1af321e4133870e48669e7738e604879ab3ae))
* validate bcftools and tabix ([252f7c1](https://github.com/PharmGKB/PharmCAT/commit/252f7c11237d15e1c7d185be8a6cea12065de4dd))


### Bug Fixes

* add fuzzy match support to AutogeneratedVcfTester ([296fef6](https://github.com/PharmGKB/PharmCAT/commit/296fef6a2a06ea94a940be6245090ecd13754b68))
* add overlap check to AutogeneratedVcfTester ([bad7b98](https://github.com/PharmGKB/PharmCAT/commit/bad7b986c348d9567bcb4d3ef2078c6b7c6b2f3b))
* ambiguous code expansion ([f097ce7](https://github.com/PharmGKB/PharmCAT/commit/f097ce76877f62956e2a350c39f3e0d9ffefd75e))
* ambiguous REF in output VCF files ([d8a9c17](https://github.com/PharmGKB/PharmCAT/commit/d8a9c1739730ac26b278cb347ead19a6ae025090))
* apply same criteria for ambiguity messages to genes and drugs ([fa94e2a](https://github.com/PharmGKB/PharmCAT/commit/fa94e2a37fd8abac4ab4893d1f8d07bcf53355ea))
* change naming convention for IFNL3 to IFNL3/4 for final report ([ffd1aa8](https://github.com/PharmGKB/PharmCAT/commit/ffd1aa8507cd02eeafc527f79e49e16bd0430fe2))
* clean up message annotation matching ([1c0b4f4](https://github.com/PharmGKB/PharmCAT/commit/1c0b4f4c72e323f16204873cf3c4eb3bb66c9316))
* cleanup, appease linter ([b260c24](https://github.com/PharmGKB/PharmCAT/commit/b260c24c4a9d33b0b174db95ab306e29a70499e2))
* custom definition transform for CYP2C19 *1 and *38 ([1489005](https://github.com/PharmGKB/PharmCAT/commit/148900585d34038937c427e77fabcb77ae8ded9e))
* default "No Result" value for uncalled genes when doing recommendation lookup ([60961a8](https://github.com/PharmGKB/PharmCAT/commit/60961a80e1e7f27d48bbd628cab1cf5a0315f852))
* default allHits/assumeReference in DefinitionExemption to be null ([fcc23f2](https://github.com/PharmGKB/PharmCAT/commit/fcc23f2f0c3b731dcb347650d651c04c2f0f884f))
* download from url, test vcf ([5840864](https://github.com/PharmGKB/PharmCAT/commit/58408646e9d9f247cf1aac1c289da3bc81e7a6d7))
* error in reading the sample file ([9dccb85](https://github.com/PharmGKB/PharmCAT/commit/9dccb852fbf4ba9f71832a7ace724b3f74aeffe9))
* exclude CYP2D6 from ExtractPositions ([71ef0cb](https://github.com/PharmGKB/PharmCAT/commit/71ef0cbb7cd52df52168d7be278d4b165e4139fe))
* file path split ([62427e9](https://github.com/PharmGKB/PharmCAT/commit/62427e9420a0ffd903cc8481a4b9a47a99aba08b))
* files containing wobble correctly identified ([a561daf](https://github.com/PharmGKB/PharmCAT/commit/a561dafc5f2d9d0ffda534863d534f89d811c9ab))
* finalize vcf query caching ([b031691](https://github.com/PharmGKB/PharmCAT/commit/b0316912451a38b745ac917344ad49da38250a77))
* fix ambiguity criteria for message annotation ([2b0074e](https://github.com/PharmGKB/PharmCAT/commit/2b0074eb2204bc6f2033523bb86b387934be890c))
* fix bad import ([4642716](https://github.com/PharmGKB/PharmCAT/commit/46427163b40ee1ddea7628abfa41b1882344042b))
* fix COPY error in Dockerfile ([37ddbfa](https://github.com/PharmGKB/PharmCAT/commit/37ddbfa00e4b32f567bd6fe727955d2295ab52a6))
* fix executable flag for test script ([5274440](https://github.com/PharmGKB/PharmCAT/commit/5274440a57634d8353d191b6c80be17e0397e1e0))
* fix ExtractPositionsTest to also ignore genes ([60d7e90](https://github.com/PharmGKB/PharmCAT/commit/60d7e906bc09f2ce3d71d92095e5d343ccadd199))
* fix format of examples page on site ([f8f4216](https://github.com/PharmGKB/PharmCAT/commit/f8f4216994c2872da36f3764fc2ebe5b5984a887))
* fix gradle "dataUpdate" task file paths to currently used paths ([90e7372](https://github.com/PharmGKB/PharmCAT/commit/90e7372d74194676f2be2b2c3424553d99e5e7ff))
* fix missing variant column in genotype table of report ([512742a](https://github.com/PharmGKB/PharmCAT/commit/512742ae4a5220c0350572ee9972a926c2e11ee5))
* fix NPE when variant has no dbSNP ID ([047313d](https://github.com/PharmGKB/PharmCAT/commit/047313d6085af2bb70371cb0531efc87657b8612))
* fix pre-release URL ([a63e703](https://github.com/PharmGKB/PharmCAT/commit/a63e703d58a7c8f568f4f23e6438a26c1c320583))
* fix report layout ([59b8e1c](https://github.com/PharmGKB/PharmCAT/commit/59b8e1c55e2ea5af55443708f4363bac96277ebd))
* fix sequence for deletion in NUDT15 definition ([9a369d7](https://github.com/PharmGKB/PharmCAT/commit/9a369d78a06d59c40e4cc1a55e5728d4c3b2acda))
* fix summary report of "outside call" genes and update summary page ([a8e341c](https://github.com/PharmGKB/PharmCAT/commit/a8e341ca106b5c8a3bb213c538c751c217728034))
* fix the image URL for warfarin diagram ([643317c](https://github.com/PharmGKB/PharmCAT/commit/643317c4b2b001d412223034e175b5c25c80f7af))
* fix typo in message annotation data file ([3b93329](https://github.com/PharmGKB/PharmCAT/commit/3b9332939638abb3e0be25e1b26cec164e3549bf))
* fix warfarin display of recommendation text ([57eaf10](https://github.com/PharmGKB/PharmCAT/commit/57eaf10bc02bef4ef5eae4d03338ab953d4f7659))
* fix wording for outside call alert ([61419c9](https://github.com/PharmGKB/PharmCAT/commit/61419c990127a15f14bfdafc2cd31094fd4c4076))
* fold pharmcat_positions.vcf into DataManager, remove pharmcat_intervals.txt ([bf0caa5](https://github.com/PharmGKB/PharmCAT/commit/bf0caa5aa5ad23bcb7ab63077a6eaedd232954f4))
* generate uncompressed vcf ([91bd1d2](https://github.com/PharmGKB/PharmCAT/commit/91bd1d2af1e864ce7c93ac6149fa47395657bb9b))
* handle ambiguous IUPAC codes properly ([fef7251](https://github.com/PharmGKB/PharmCAT/commit/fef72519ffdd1b1e2d32ff5b5a2d3e3ee08b3b0d))
* handle long list of biobank samples ([078f688](https://github.com/PharmGKB/PharmCAT/commit/078f6880cccc5510c89950b3aeac75a53b48d98c))
* handle unexpected alleles gracefully ([2dfbf0e](https://github.com/PharmGKB/PharmCAT/commit/2dfbf0ec817bf07538d3f11489460bceeb1e54ca))
* ignore MT-RNR1 on the reporter side ([ed4ddb1](https://github.com/PharmGKB/PharmCAT/commit/ed4ddb14f9c3784409ca9ed1b7ae5f539ecb606b))
* ignore positions with empty reference allele ([b5198b0](https://github.com/PharmGKB/PharmCAT/commit/b5198b0817c87645957c865cd2b97a226c799674))
* import package ([69ea88e](https://github.com/PharmGKB/PharmCAT/commit/69ea88e91edaae194871400d35d8a1ea80056c81))
* improve error message on reference allele mismatch, update positions_reference.tsv ([e4f414d](https://github.com/PharmGKB/PharmCAT/commit/e4f414d032d3595b12540e54a3b7c5fd72b4e955))
* indel ALT/REF and positions in output VCF ([2f311e5](https://github.com/PharmGKB/PharmCAT/commit/2f311e594b31f779ab240988214783babb29a8bd))
* make gene section name consistent in final report ([f8453ce](https://github.com/PharmGKB/PharmCAT/commit/f8453ce8cdf83787964cfac6e0f26421adfb616a))
* make het function phrases display consistently ([d800c69](https://github.com/PharmGKB/PharmCAT/commit/d800c69567b2fa15fc3ee7921b4eaf3ddc092606))
* make Reporter follow the modular pattern ([4b4f567](https://github.com/PharmGKB/PharmCAT/commit/4b4f5679d1ef2c49618625f2964afbaf335342ae))
* merge vcf position extraction and intervals into DataManager ([ee7e70e](https://github.com/PharmGKB/PharmCAT/commit/ee7e70eb8730631d5213308a9042901a2012cf6c))
* modify tabix error message ([9a0fd2d](https://github.com/PharmGKB/PharmCAT/commit/9a0fd2d970739a3fb4d1e7be3e7fe8d4ebe9153a))
* preprocessing test file format errors ([b4234b1](https://github.com/PharmGKB/PharmCAT/commit/b4234b1dbc234765f855c9764b6e6581538f5b78))
* prevent *1 from being shown as a relevent allele for all positions in CYP2C19 ([57b8b27](https://github.com/PharmGKB/PharmCAT/commit/57b8b27833a2593462e33b8a262a7a97325e2e94))
* print out the full error traceback message ([a39b6c5](https://github.com/PharmGKB/PharmCAT/commit/a39b6c55820cb966e3f0e19667763d11465c0d27))
* pull Sheets by URL instead of using Sheets API ([5c1b482](https://github.com/PharmGKB/PharmCAT/commit/5c1b4823923e7ac9315de783199c85a62bc191e5))
* remove "show-all-matches" option from PharmCAT class ([062edec](https://github.com/PharmGKB/PharmCAT/commit/062edeccdd4561bc5c450440fc2f8f543bb23915))
* remove cyvcf2 package that is not compatible with FIPS ([37ec7e9](https://github.com/PharmGKB/PharmCAT/commit/37ec7e972f2ce66a888acb0f100f12321c7e4ecc))
* remove duplicate recommendations from Reporter output ([0d319c5](https://github.com/PharmGKB/PharmCAT/commit/0d319c5231ff934bf2d05f5d8aaffd1a8bd111ce))
* remove references to unneeded pharmcat.properties file ([66d726e](https://github.com/PharmGKB/PharmCAT/commit/66d726efb45948f35072d85b44c87a5f1e1d6cd8))
* remove the import of cyvcf2 ([62fc70c](https://github.com/PharmGKB/PharmCAT/commit/62fc70cf9a18935bbaa3c42f79c73c3773c39881))
* remove unnecessary footnote from genotypes table in final report ([191e469](https://github.com/PharmGKB/PharmCAT/commit/191e469a82f20c934c3c5a19f4bfa766b14fb93c))
* restore default "assumeReference" behavior to UGT1A1 ([8e871bb](https://github.com/PharmGKB/PharmCAT/commit/8e871bbd8b625b6a26a9d94b064b397fe5d92d37))
* show DiplotypeMatch names in order of haplotype names ([83e31e5](https://github.com/PharmGKB/PharmCAT/commit/83e31e5b89cdcdcca4413c6f4cb57451449d797c))
* show unphased footnote superscript on applicable calls ([d28e181](https://github.com/PharmGKB/PharmCAT/commit/d28e1819b9e157bfada0b4569677c451e634ffd4))
* support "." in VCF allele field ([fbd20f0](https://github.com/PharmGKB/PharmCAT/commit/fbd20f0d3381777b9347857abd914a422628e254))
* support renaming downloaded fasta files ([1c5ff92](https://github.com/PharmGKB/PharmCAT/commit/1c5ff92de8713600cb732225e75e656cee7a4c7d))
* support single allele call in VCF ([988771b](https://github.com/PharmGKB/PharmCAT/commit/988771b0e145fc68328dd38ddfd672d6f47f6a25))
* switch named allele collection from List to SortedSet ([c734716](https://github.com/PharmGKB/PharmCAT/commit/c7347162e0918a378229b2ae74971d3a3ff2881b))
* take sorted by-chromosome VCFs as input ([18a7fc9](https://github.com/PharmGKB/PharmCAT/commit/18a7fc920a7c36cd472624d57228f37747fef119))
* test_gen scripts no longer need positions.vcf ([d593d6e](https://github.com/PharmGKB/PharmCAT/commit/d593d6e6e675cfd1e790ef9119d1f20c24210b9a))
* update and fixes for allele definition data ([ce11f6d](https://github.com/PharmGKB/PharmCAT/commit/ce11f6ddad72a1424cfc2ad42cc48053d436ac60))
* update copy for missing alleles in gene match section ([4540cad](https://github.com/PharmGKB/PharmCAT/commit/4540cad002d5c382004dc4e435516bd2841a3b14))
* update CYP2C19 to account for new reference haplotype ([e9856e1](https://github.com/PharmGKB/PharmCAT/commit/e9856e140485a95f7459fdaac53ae736ee6f2330))
* update definitions ([47c549f](https://github.com/PharmGKB/PharmCAT/commit/47c549f6f8878ef0152be0b5e09d91f9aca771e0))
* update definitions/exemptions/messages ([9a45d05](https://github.com/PharmGKB/PharmCAT/commit/9a45d0513c4848c090566181cd7008ca9c9f8cfd))
* update shebang to use python3 ([f103fd6](https://github.com/PharmGKB/PharmCAT/commit/f103fd68ffc60343e3a9d182a648603d41c383cf))
* VCF filename matching with wobbles across runs ([0b77cde](https://github.com/PharmGKB/PharmCAT/commit/0b77cdeba64525c4c3e0eb9e300b285653a1aa05))


### Performance Improvements

* optimize log messages ([a79ec99](https://github.com/PharmGKB/PharmCAT/commit/a79ec99b4e6877133693445ab8522639bcd58744))


### Miscellaneous Chores

* updating to Java 14 ([c91edeb](https://github.com/PharmGKB/PharmCAT/commit/c91edeb103a5d056caa61273f773cfb140ab9ea9))

## [0.8.0](https://github.com/PharmGKB/PharmCAT/compare/v0.7.0...v0.8.0) (2021-03-31)


### Features

* add "label" field to Phenotyper output for diplotypes ([b92b914](https://github.com/PharmGKB/PharmCAT/commit/b92b9144ba8b90c62c143c912a69283a44c9529e))
* add new GenotypeInterpretation class ([c90e358](https://github.com/PharmGKB/PharmCAT/commit/c90e3580f8562130e547087fc01c99801aed20e8))
* add the reference flag to namedAllele objects ([f02d872](https://github.com/PharmGKB/PharmCAT/commit/f02d87287460fe61db05746e84fe080e3d37f1b5))
* add timer ([eb5c997](https://github.com/PharmGKB/PharmCAT/commit/eb5c99790a9e759c8f8abee788eedc2add7a930b))
* add warfarin and peginterferon back in to drug list ([18ed7f9](https://github.com/PharmGKB/PharmCAT/commit/18ed7f94334265e02fdb1bdd5c88e1bf349e1bba))
* change gene-phenotype to use new layout ([151de09](https://github.com/PharmGKB/PharmCAT/commit/151de0949add7f9a1846673e42e44cd503348d49))
* download to temp file ([5c46985](https://github.com/PharmGKB/PharmCAT/commit/5c46985438deddd3fdd49cd58e69c4f5ee8975f7))
* enable Phenotyper to take either VCF input or NamedAlleleMatcher output JSON ([1631d52](https://github.com/PharmGKB/PharmCAT/commit/1631d528f0f494eadf450e537359576e7e6a4acf)), closes [#39](https://github.com/PharmGKB/PharmCAT/issues/39)
* handle local files ([9d0c46b](https://github.com/PharmGKB/PharmCAT/commit/9d0c46b33c89c355c0ec7fcaecd74bba6fb6526c))
* improve and expand outside call features ([e2eedfc](https://github.com/PharmGKB/PharmCAT/commit/e2eedfcbfa81a2bea7f6084a4fb14f76400c87b6))
* include "comments" on recommendations in final report ([71ce411](https://github.com/PharmGKB/PharmCAT/commit/71ce411a6bcb57da9d6d8c42890892c2449f8fb2))
* pull definitions from S3 and support ignored positions ([4702f04](https://github.com/PharmGKB/PharmCAT/commit/4702f04e4c86e0bb65a7633ca26b2b5b7b36cfa6))
* recursive output directory creation ([b547294](https://github.com/PharmGKB/PharmCAT/commit/b54729441ababa4d0b10b3cad7d0a65d5850db50))
* reporter update intermediate check-in ([33c560b](https://github.com/PharmGKB/PharmCAT/commit/33c560bdad8797fea5100fbd136962a5784ddbe2))
* update gene definition files ([141bed6](https://github.com/PharmGKB/PharmCAT/commit/141bed6125654b4868f1658f177a110d3c26ade8))
* update to latest CPIC drugs and phenotypes ([780a1f6](https://github.com/PharmGKB/PharmCAT/commit/780a1f68b4dde093a3bbbf829cd237116813ca8e))


### Bug Fixes

* adjust TPMT variant count ([dceb6ba](https://github.com/PharmGKB/PharmCAT/commit/dceb6ba28f6d8da344054e2dc9b0723dd50860d4))
* appease javadoc ([6153145](https://github.com/PharmGKB/PharmCAT/commit/615314546aa2f4e4d3be24150ed52cb96d78735d))
* avoid warning for transient Pattern in NamedAllele ([4e27107](https://github.com/PharmGKB/PharmCAT/commit/4e2710716a5fd06f334507a8526e4b3c272ce8a3))
* clear rsid map before rebuilding it ([d9973b8](https://github.com/PharmGKB/PharmCAT/commit/d9973b8b45eaefed88e85d3b06067a150eb4d865))
* combine duplicate position columns from CYP2D6 translation ([e70648d](https://github.com/PharmGKB/PharmCAT/commit/e70648d9285c4006a620711fe9898911ef93cd13))
* display number of files produced ([842414d](https://github.com/PharmGKB/PharmCAT/commit/842414db9ca5a8dcc2f37e66a6f0a1c79d81b378))
* do not include data for anything involving blacklisted genes ([408f503](https://github.com/PharmGKB/PharmCAT/commit/408f503be7bf1eebbf1b31c245cbd5382490df0a))
* DPYD chromosomal HGVS name ([d82cb44](https://github.com/PharmGKB/PharmCAT/commit/d82cb44df8efa2722479b433f85934f1c23d5510))
* explicitly set date format ([876182e](https://github.com/PharmGKB/PharmCAT/commit/876182e6c1914f686285f6764855343ffb24c4a7))
* fix bug when diplotypes are specified in reverse order (fixes DPYD bug) ([3849c47](https://github.com/PharmGKB/PharmCAT/commit/3849c478c79e2a34793c591f9e52dbcba814c40c))
* fix bug when overriding callable genes with outside calls ([85ad9f5](https://github.com/PharmGKB/PharmCAT/commit/85ad9f5de54dbdbbd3a9198ab5fc38e5ef4deae8))
* fix bugs and performance in ExtractPositions ([95f3725](https://github.com/PharmGKB/PharmCAT/commit/95f3725dba91afe34ce142338777090af4315fc4)), closes [#34](https://github.com/PharmGKB/PharmCAT/issues/34)
* fix CFTR tests to remove F508del and change "Reference" ([c50cfd4](https://github.com/PharmGKB/PharmCAT/commit/c50cfd4d1d5a79227b2c10b974a35f99972e3fa5))
* fix CYP2C9 *2/*3 unit test ([d82fd7e](https://github.com/PharmGKB/PharmCAT/commit/d82fd7e1b1fcba56eb12b4d4a26ce6f5102428fd))
* fix delete obsolete files ([11da562](https://github.com/PharmGKB/PharmCAT/commit/11da5620e244df6af718d8651b0bda016fcf01fd))
* fix DPYD integration test ([524c3c3](https://github.com/PharmGKB/PharmCAT/commit/524c3c3865818b81fc9f2f4ae714827ca8259dcb))
* fix gene definition files to make reference allele be first ([0951f57](https://github.com/PharmGKB/PharmCAT/commit/0951f579957e9f2cf24f8f64f4316c42bc235279))
* fix NamedAlleleMather tests to account for changed allele names ([14f0f7f](https://github.com/PharmGKB/PharmCAT/commit/14f0f7f497a569cc1502d56718704232025a07bf))
* fix recommendation matching for multi-gene guidelines ([bd1ee0c](https://github.com/PharmGKB/PharmCAT/commit/bd1ee0c0cfdf8e77a4bc725dd1547d819f543eeb))
* fix remove ignored positions not removing associated alleles ([9ca4a2c](https://github.com/PharmGKB/PharmCAT/commit/9ca4a2cc34c9f1d5b804b1986b816a6a2dcfaee0)), closes [#36](https://github.com/PharmGKB/PharmCAT/issues/36)
* fix unsafe operation compiler warning ([a081bb7](https://github.com/PharmGKB/PharmCAT/commit/a081bb74985248138da133f50e24a6c40331f2e2))
* fix variant ordering bug ([ee7e1af](https://github.com/PharmGKB/PharmCAT/commit/ee7e1af0b3f697e92c75de06499281454ea471be))
* fix VCF syntax for unspecified and deletion genotypes ([5b6ae8e](https://github.com/PharmGKB/PharmCAT/commit/5b6ae8ec015327a8064e8d33e8bb182016167841))
* improve handling of "Unknown" calls ([a46866f](https://github.com/PharmGKB/PharmCAT/commit/a46866f894fa2a02a779440b4e88f9b0c44b88d2))
* names for position chr6:18132163 in TPMT ([39a99f7](https://github.com/PharmGKB/PharmCAT/commit/39a99f79b5773c6e4fedb518d723beb90dd6fe6f))
* remove "highlighted" drugs in final report ([4a1f9ef](https://github.com/PharmGKB/PharmCAT/commit/4a1f9efb8a47bf48c049c61bce480a0d507989ef))
* remove "no calls" from sample files ([1fbb002](https://github.com/PharmGKB/PharmCAT/commit/1fbb002379f6631b0d153ef29d81caaa9ac64dd9))
* remove genes not used in recommendation match ([7c027d9](https://github.com/PharmGKB/PharmCAT/commit/7c027d91cf864d1e65407776d43e0ef642d3c55e))
* remove ignored positions from named alleles as well ([351979f](https://github.com/PharmGKB/PharmCAT/commit/351979f2c56ed23e2db73ddb2217c97041e8b8bb))
* remove styling for Rx change in report ([4e89125](https://github.com/PharmGKB/PharmCAT/commit/4e891252dc6e7b9c20b28b9cb5a65d23ae74a2f3))
* remove tests for *60 UGT1A1 allele ([80fbd5f](https://github.com/PharmGKB/PharmCAT/commit/80fbd5f18795f14a1f5a549432aa2b5414297c0b))
* remove unnecessary variant allele options ([f931b89](https://github.com/PharmGKB/PharmCAT/commit/f931b89a02e31a55369e7acae2677c8855cffcc0))
* remove unused "g" option for PharmCAT CLI ([f161a67](https://github.com/PharmGKB/PharmCAT/commit/f161a672e2db442bc32dec7bee2e25da159fb988))
* removed redundant convert_to_*.py scripts; condensed the scripts to one main script and one function library ([8ef9f21](https://github.com/PharmGKB/PharmCAT/commit/8ef9f2189a86a8075ec4cb3362e5b292f442b315))
* show genotype of "highlighted" variants in guideline section of report ([f2bf726](https://github.com/PharmGKB/PharmCAT/commit/f2bf726ef06f21b39f67ab18aed52c6195e88113)), closes [#31](https://github.com/PharmGKB/PharmCAT/issues/31)
* skip import of allele definitions that have all alleles ignored ([65dacd9](https://github.com/PharmGKB/PharmCAT/commit/65dacd9f660673e55a8ad92d342179a172f23df5))
* support ignored position exemptions ([5ecb6e1](https://github.com/PharmGKB/PharmCAT/commit/5ecb6e1b5991931146f12ee93a5d076f424af068))
* switch to PEP8 code style, clean up output, add basic input error checking ([dac626c](https://github.com/PharmGKB/PharmCAT/commit/dac626ca7272a064e075e805949782bb6625cd05))
* take chr## or ## (-> chr##) for CHROM ([9bce353](https://github.com/PharmGKB/PharmCAT/commit/9bce35313ef802f3dfc1a8174699ced9f4803478))
* update input argument ([2f57352](https://github.com/PharmGKB/PharmCAT/commit/2f573526a92befba7e23ba22ae6ca71b5978dace))
* update test cases to adjust for changes to allele definitions and exemptions ([cc0d997](https://github.com/PharmGKB/PharmCAT/commit/cc0d99733cb0fa62b1aaf0aa90796b4ab6d99dcd))


### Performance Improvements

* speed up VCF preprocessing ([d5a847d](https://github.com/PharmGKB/PharmCAT/commit/d5a847d147529482301197974407ddd5fc740414))
