
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from collections import defaultdict

S1 = "AGCTAAGATC"
S2 = "CGCTACAACTGGTAC"

T = "CATGCTAATCCGTAATCCGTACTGTAACACG"

DNA = ["A", "C", "G", "T"]
ALPHA = 1

training_sequences = [S1, S2]

# Rows = current nucleotide
# Columns = next nucleotide

counts = pd.DataFrame(
    0,
    index=DNA,
    columns=DNA
)

for seq in training_sequences:

    for i in range(len(seq) - 1):

        current = seq[i]
        following = seq[i + 1]

        counts.loc[current, following] += 1

print("\nDINUCLEOTIDE COUNTS:")
print(counts)

# Normalize each row
# Each row represents P(next nucleotide / current nucleotide)

frequency_matrix = (
    counts.add(ALPHA)
    .div(counts.sum(axis=1) + ALPHA * len(DNA), axis=0)
)

print("\nFrequency matrix:")
print(frequency_matrix.round(2))

log_matrix = np.log2(frequency_matrix)

print("\nLogarithmic Likelihood Matrix:")
print(log_matrix.round(2))

results = []

cumulative_score = 0

for i in range(len(T) - 1):

    current = T[i]
    following = T[i + 1]

    score = log_matrix.loc[current, following]

    cumulative_score += score

    results.append({
        "Position": i + 1,
        "Pair": current + following,
        "Score": score,
        "Cumulative Score": cumulative_score
    })

likelihood_table = pd.DataFrame(results)

print("\nLikelihood Table:")
print(likelihood_table.round(2).to_string(index=False))

#sequence score

total_score = likelihood_table["Score"].sum()
average_score = likelihood_table["Score"].mean()

print("\nSEQUENCE ANALYSIS:")
print("Test sequence:", T)
print("Total log-likelihood:", round(total_score, 2))
print("Average log-likelihood:", round(average_score, 2))

plt.figure(figsize=(12, 5))

plt.plot(
    likelihood_table["Position"],
    likelihood_table["Score"],
    marker="o",
    label="Score per dinucleotide"
)

plt.plot(
    likelihood_table["Position"],
    likelihood_table["Cumulative Score"],
    marker=".",
    label="Cumulative log-likelihood"
)

plt.axhline(0, linestyle="--", alpha=0.5)

plt.xlabel("Position in test sequence")
plt.ylabel("Log-likelihood score")
plt.title("DNA Dinucleotide Likelihood Analysis")

plt.legend()
plt.grid(True, alpha=0.3)
plt.tight_layout()
plt.show()
