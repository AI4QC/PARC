# D1 reactant-grouped split

`build_reactant_groups.py` and `build_group_split.py` create
`data/splits/reactant_grouped_v1.json`, a partition in which reactions that
share a reactant geometry stay together (9,575 train / 1,099 validation /
1,252 test, seed 42).

`analyze_d1_results.py` evaluates the existing fine-tuned model on the test
part of that partition. **This is not a test of generalization to unseen
reactants.** The model was fine-tuned on the random reaction-level split, and
1,001 of the 1,252 grouped-test reactions (80%) were in its training set; the
remaining 251 are the original validation and test reactions, whose reactants
were themselves in training. The resulting forward MAE of 0.73 kcal/mol is
therefore lower than the honest held-out value of 0.84 kcal/mol and should not
be quoted as a robustness result.

To answer the question, fine-tune again from the UMA-S-1p1 checkpoint using the
train partition of this split, then evaluate on its test partition.
