import pandas as pd
import matplotlib.pyplot as plt

# Load VCF
vcf_file = "results/tumor_variants.vcf"

variants = []

with open(vcf_file, "r") as f:
    for line in f:
        if line.startswith("#"):
            continue
        
        fields = line.strip().split("\t")
        
        chrom = fields[0]
        pos = fields[1]
        ref = fields[3]
        alt = fields[4]
        qual = fields[5]
        
        variants.append([chrom, pos, ref, alt, qual])

# Convert to dataframe
df = pd.DataFrame(
    variants,
    columns=["Chromosome", "Position", "REF", "ALT", "QUAL"]
)

# Convert QUAL to numeric
df["QUAL"] = pd.to_numeric(df["QUAL"], errors="coerce")

print("\nVariant summary:")
print(df.head())

print("\nTotal variants:")
print(len(df))

print("\nTop chromosomes:")
print(df["Chromosome"].value_counts().head(10))

print("\nQuality statistics:")
print(df["QUAL"].describe())

# Save table
df.to_csv("results/tables/variant_summary.csv", index=False)

# Plot chromosome distribution
chrom_counts = df["Chromosome"].value_counts().head(10)

plt.figure(figsize=(10,6))
chrom_counts.plot(kind="bar")
plt.title("Top Variant-containing Chromosomes")
plt.ylabel("Variant Count")
plt.xlabel("Chromosome")
plt.tight_layout()

plt.savefig("results/plots/variant_chromosomes.png")

# Plot quality distribution
plt.figure(figsize=(8,6))
df["QUAL"].dropna().hist(bins=30)

plt.title("Variant Quality Distribution")
plt.xlabel("QUAL Score")
plt.ylabel("Frequency")
plt.tight_layout()

plt.savefig("results/plots/variant_quality.png")

print("\nAnalysis complete.")
print("Plots saved in results/plots/")
print("Tables saved in results/tables/")
