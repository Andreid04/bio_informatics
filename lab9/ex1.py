import random
import math
import pandas as pd
from collections import Counter

WINDOW_SIZE = 6
SEQUENCE_LENGTH = 60
PSEUDOCOUNT = 1

DNA = ["A", "T", "C", "G"]

motif_sequences = [
    "ATGCTA",
    "ATGCTA",
    "ATGCCA",
    "ATGCTA",
    "ATGATA",
    "ATGCTA"
]

random.seed(42)

sequence = "".join(
    random.choices(DNA, k=SEQUENCE_LENGTH)
)

print("Random DNA sequence:")
print(sequence)
print("Sequence length:", len(sequence))

PFM = {
    base: [] for base in DNA
}

for position in range(WINDOW_SIZE):

    counts = Counter(
        motif[position]
        for motif in motif_sequences
    )

    for base in DNA:
        PFM[base].append(counts[base])

pfm_df = pd.DataFrame(
    PFM,
    index=range(1, WINDOW_SIZE + 1)
)

print("\nposition frequency matrix (PFM)")
print(pfm_df)

number_motifs = len(motif_sequences)

PWM = {
    base: [] for base in DNA
}

for base in DNA:

    for position in range(WINDOW_SIZE):

        probability = (
            PFM[base][position] + PSEUDOCOUNT
        ) / (
            number_motifs + PSEUDOCOUNT * len(DNA)
        )

        PWM[base].append(probability)

pwm_df = pd.DataFrame(
    PWM,
    index=range(1, WINDOW_SIZE + 1)
)

print("\nposition weight matrix (PWM)")
print(pwm_df.round(3))

def calculate_score(window, pwm):

    score = 0

    # Uniform background probability
    background = 0.25

    for position, nucleotide in enumerate(window):

        motif_probability = pwm[nucleotide][position]

        score += math.log2(
            motif_probability / background
        )

    return score

results = []

for start in range(
    len(sequence) - WINDOW_SIZE + 1
):

    # Extract window of 6 nucleotides
    window = sequence[
        start:start + WINDOW_SIZE
    ]

    # Calculate motif score
    score = calculate_score(window, PWM)

    results.append({
        "Start": start + 1,
        "End": start + WINDOW_SIZE,
        "Window": window,
        "Score": round(score, 3)
    })

results_df = pd.DataFrame(results)

print("\nsliding window motif scores")
print(results_df.to_string(index=False))

ranked_results = results_df.sort_values(
    by="Score",
    ascending=False
)

print("\ntop 6 motif matches")
print(ranked_results.head(6).to_string(index=False))

# best match

best_match = ranked_results.iloc[0]

print("\nBEST MOTIF MATCH")
print("Position:", best_match["Start"])
print("Sequence:", best_match["Window"])
print("Score:", best_match["Score"])
