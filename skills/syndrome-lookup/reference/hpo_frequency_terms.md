# HPO frequency terms: source for the labels printed in the report

Source: `docs/annotations/frequency.md` in https://github.com/obophenotype/human-phenotype-ontology,
section "Frequency terms", at commit `88c1afac075552b6e5f87d2956906483de8b264a` of the main branch
(file blob `00e15cfc79226cacd443ea83a09380ebe0ea6f2f`), read on 2026-12-05 through the GitHub API.
This is the documentation on the main branch, not a file of release v2026-09-01. The table below is
copied unaltered. `tests/test_syndrome_lookup.py` checks the labels in `syndrome_lookup.py` against it.
`HP:0040285` does not occur in the bundled `genes_to_phenotype` file and is not labelled by the skill.

| Frequency      | Link                                                               | Definition                               |
|----------------|--------------------------------------------------------------------|-------------------------------------------|
| Excluded       | [HP:0040285](https://hpo.jax.org/browse/term/HP:0040285)           | 0% of affected individuals                 |
| Very rare      | [HP:0040284](https://hpo.jax.org/browse/term/HP:0040284)           | 1–4% of affected individuals               |
| Occasional     | [HP:0040283](https://hpo.jax.org/browse/term/HP:0040283)           | 5–29% of affected individuals              |
| Frequent       | [HP:0040282](https://hpo.jax.org/browse/term/HP:0040282)           | 30–79% of affected individuals             |
| Very frequent  | [HP:0040281](https://hpo.jax.org/browse/term/HP:0040281)           | 80–99% of affected individuals             |
| Obligate       | [HP:0040280](https://hpo.jax.org/browse/term/HP:0040280).          | 100% of affected individuals               |
