# Evaluation splits

## reactant_grouped_v1

Grouped evaluation split for unseen-reactant generalization.

Reactions sharing the same reactant geometry are assigned to the same partition.
The grouping is generated from the reactant XYZ files in `data/geometries/RDB7_xyz.zip`.

Generation:
- reactant coordinates are centered
- coordinates are rounded to 4 decimals
- atom-coordinate representations are hashed

Split:
- Train: 9575 reactions
- Validation: 1099 reactions
- Test: 1252 reactions

Random seed: 42

The split guarantees no overlap of reactant groups across train/validation/test partitions.
