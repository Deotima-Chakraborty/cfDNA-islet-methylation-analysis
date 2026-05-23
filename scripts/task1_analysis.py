import pandas as pd
import numpy as np

file_path = "data/methylation_data.csv"

# -------- STEP 1: READ FILE IN CHUNKS (BEST METHOD) --------
chunks = []

for chunk in pd.read_csv(file_path, chunksize=50000):
    # Keep only valid tissue rows
    chunk = chunk[chunk["Tissue"].notna()]
    
    # Collect small sample from each chunk
    chunks.append(chunk.sample(min(2000, len(chunk))))

df = pd.concat(chunks, ignore_index=True)

print("Loaded shape:", df.shape)

# -------- STEP 2: CLEAN COLUMN NAMES --------
df.columns = df.columns.astype(str).str.strip()

print("\nColumns:")
print(df.columns)

# -------- STEP 3: MANUALLY FIX PMP COLUMN NAMES --------
# Instead of relying on names, we use POSITION

# PMP columns are usually columns 2 to 9
pmp_cols = df.columns[2:10]

print("\nUsing PMP columns:", pmp_cols)

# Convert to numeric
df[pmp_cols] = df[pmp_cols].apply(pd.to_numeric, errors='coerce')

# -------- STEP 4: CALCULATE COVERAGE --------
df["Coverage"] = df[pmp_cols].sum(axis=1)

print("\nCoverage sample:")
print(df["Coverage"].head())

# -------- STEP 5: CHECK TISSUES --------
print("\nUnique tissues:")
print(df["Tissue"].unique())

# -------- STEP 6: COVERAGE STATS --------
coverage_stats = df.groupby("Tissue")["Coverage"].agg(
    median="median",
    mean="mean",
    std="std"
)

coverage_stats["CV"] = coverage_stats["std"] / coverage_stats["mean"]

print("\nCoverage stats:")
print(coverage_stats)
# -------- STEP 8: CREATE DOMINANT PMP --------

# Get dominant pattern (highest count)
df["Dominant_PMP"] = df[pmp_cols].idxmax(axis=1)

print("\nDominant PMP sample:")
print(df[["Dominant_PMP", "Tissue"]].head())
# -------- STEP 9: PMP COUNT TABLE --------

pmp_counts = pd.crosstab(df["Dominant_PMP"], df["Tissue"])

print("\nPMP counts:")
print(pmp_counts.head())
# -------- STEP 10: SPECIFICITY SCORE --------

# Normalize counts
pmp_freq = pmp_counts.div(pmp_counts.sum(axis=0), axis=1)

# Specificity = difference between tissues
pmp_freq["Specificity"] = abs(pmp_freq.iloc[:,0] - pmp_freq.iloc[:,1])

# Sort
top_pmp = pmp_freq.sort_values("Specificity", ascending=False)

print("\nTop PMPs:")
print(top_pmp.head(10))
from scipy.stats import fisher_exact

results = []

for pmp in pmp_counts.index:
    row = pmp_counts.loc[pmp]

    # contingency table
    table = [
        [row.iloc[0], row.iloc[1]],
        [pmp_counts.iloc[:,0].sum(), pmp_counts.iloc[:,1].sum()]
    ]

    _, p = fisher_exact(table)
    results.append((pmp, p))

pval_df = pd.DataFrame(results, columns=["PMP", "p_value"])
pval_df = pval_df.sort_values("p_value")

print("\nTop significant PMPs:")
print(pval_df.head(10))
# -------- STEP 11: VRF --------

df["Total_Reads"] = df[pmp_cols].sum(axis=1)

vrf_results = []

for col in pmp_cols:
    df[col + "_VRF"] = df[col] / df["Total_Reads"]

vrf_summary = df.groupby("Tissue")[[col + "_VRF" for col in pmp_cols]].mean()

print("\nVRF summary:")
print(vrf_summary)
import matplotlib.pyplot as plt
import seaborn as sns

# -------- PLOT 1: Coverage Distribution --------
plt.figure(figsize=(8,5))
sns.boxplot(x="Tissue", y="Coverage", data=df)
plt.title("Coverage Distribution by Tissue")
plt.savefig("results/plots/coverage_boxplot.png")
plt.close()

# -------- PLOT 2: PMP Frequency --------
pmp_freq_plot = pmp_counts.div(pmp_counts.sum(axis=0), axis=1)

pmp_freq_plot.plot(kind='bar', figsize=(10,6))
plt.title("PMP Frequency Across Tissues")
plt.ylabel("Frequency")
plt.savefig("results/plots/pmp_frequency.png")
plt.close()

# -------- PLOT 3: Specificity --------
top_pmp_plot = top_pmp.head(10)

top_pmp_plot["Specificity"].plot(kind='bar', figsize=(8,5))
plt.title("Top 10 PMP Specificity")
plt.savefig("results/plots/pmp_specificity.png")
plt.close()

print("\nPlots saved in results/plots/")
# Save tables
pmp_counts.to_csv("results/tables/pmp_counts.csv")
top_pmp.to_csv("results/tables/top_pmp.csv")
pval_df.to_csv("results/tables/pvalues.csv")
vrf_summary.to_csv("results/tables/vrf_summary.csv")

print("Tables saved in results/tables/")
