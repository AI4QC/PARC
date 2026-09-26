import pandas as pd

df = pd.read_csv(
    "data/splits/reactant_groups.csv"
)

stats = (
    df
    .groupby("reactant_group")
    .size()
    .describe()
)

print(stats)


counts = (
    df
    .groupby("reactant_group")
    .size()
    .sort_values(ascending=False)
)

print("\nLargest groups:")
print(counts.head(20))
