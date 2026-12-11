# Checking behavior on a real run

Use this to see what PharmCAT actually does with an input, not just what a unit test asserts. Also use
it to settle what a review claims the code does.


## Running the jar on a hand-made VCF

1. Build the current tree with `./gradlew shadowJar`. The jar is `build/libs/pharmcat-<describe>-all.jar`.
2. Run `java -jar build/libs/<...>-all.jar -vcf x.vcf -o <dir> -reporterJson -reporterHtml`.
3. For the matcher alone, add `-matcher` and read `<dir>/x.match.json`.

Put outputs under `build/`, which git ignores, not in the repo or a scratch directory you'll lose.


## Pitfalls

- **The report JSON can say a gene is called while the HTML says otherwise.** When the question is what
  the report shows, check the HTML itself.
- **`build/pharmcat.jar` is not the current tree.** It's whatever `make docker` (or a hand copy) last
  put there, and is often months old. It's useful as a "before" jar to show that a behavior is old, and
  useless for checking current behavior. Rebuild with `./gradlew shadowJar`.
- Running the matcher on a lone record versus among reference positions can give different answers.
  See the `TestVcfBuilder` note in `.agents/docs/testing.md`.


## Claims from a review

A claim of the form "the matcher does X with this line" or "the preprocessor writes Y" gets run before
it goes into a spec, a fix or a bead. See `.agents/docs/investigating.md`.
