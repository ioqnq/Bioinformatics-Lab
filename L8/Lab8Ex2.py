'''
Implement a software application that makes DNA patterns from DNA sequences of gene promoters, compute the C+G% and the information content values from each sliding window. To ensure that the alg impl works correctly, use the following steps:

Use S = "CGGACTGATCTAT(27 * A)CGTAGCATCTATCGATCTATCTAGCGATCTA

1. Use a sliding window of length 30.
2. Build a function to process the C+G content. the value that f must return is CG approx 29.27
3. Build a function to process the information content.
4. Calculate the cenetr of weight of the pattern.
5. Take the center of each aptterna and plot it on a second chart
6. Take the DNA sequence of a promotor and generate the pattern.
7. Open Promk from GitHub. Run it to check if your pattern is the same.
'''

import matplotlib.pyplot as plt
import numpy as np


# 1. Build a function to process the C+G content. the value that f must return is CG approx 29.27
def calculate_cg_content(sequence: str) -> float:
    if not sequence:
        return 0.0
    cg_count = sequence.count("C") + sequence.count("G")
    return (cg_count / len(sequence)) * 100.0

# 3. Build a function to process the information content.
def calculate_information_content(sequence: str) -> float:
    # based on formula given in class
    S_len = len(sequence)
    if S_len <= 1:
        return 0.0

    total_similarity = 0.0
    for v in range(1, S_len):
        # f(x_i, x_{v+i}) = 1 if base matches, else 0
        matches = sum(
            1 for i in range(S_len - v) if sequence[i] == sequence[i + v]
        )
        match_pct = (matches / (S_len - v)) * 100.0
        total_similarity += match_pct

    avg_similarity = total_similarity / (S_len - 1)

    sigma_S = 100.0 - avg_similarity
    return sigma_S

# 4. Calculate the cenetr of weight of the pattern.
def calculate_center_of_weight(sequence_window: str) -> float:
    weights = np.array(
        [1.0 if base in "CG" else 0.25 for base in sequence_window], dtype=float
    )
    indices = np.arange(len(sequence_window))
    total_weight = np.sum(weights)

    if total_weight == 0:
        return len(sequence_window) / 2.0
    return float(np.sum(indices * weights) / total_weight)

# 1. Use a sliding window of length 30.
def analyze_promoter_pattern(sequence: str, window_size: int = 30):
    """Processes sequence with a sliding window and generates promoter metrics:

    - CG% profile
    - Information content sigma(S) profile
    - Center of Weight per window
    """
    num_windows = len(sequence) - window_size + 1
    if num_windows <= 0:
        raise ValueError(
            f"Sequence length ({len(sequence)}) must be >= window size ({window_size})."
        )

    cg_profiles = []
    info_profiles = []
    cow_local = []
    cow_global = []
    window_centers = []

    for i in range(num_windows):
        window = sequence[i : i + window_size]

        cg = calculate_cg_content(window)
        info = calculate_information_content(window)
        cow_in_window = calculate_center_of_weight(window)

        cg_profiles.append(cg)
        info_profiles.append(info)
        cow_local.append(cow_in_window)
        cow_global.append(i + cow_in_window)
        window_centers.append(i + window_size / 2.0)

    return {
        "cg": np.array(cg_profiles),
        "info": np.array(info_profiles),
        "cow_local": np.array(cow_local),
        "cow_global": np.array(cow_global),
        "window_centers": np.array(window_centers),
    }


def plot_promoter_patterns(sequence: str, results: dict, window_size: int = 30):
    """Plots Chart 1 (CG% & Information Content) and Chart 2 (Center of Weight)."""
    windows = np.arange(len(results["cg"]))

    # Chart 1: CG% and Information Content Profiles
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(12, 10), sharex=True)

    ax1.plot(
        windows,
        results["cg"],
        color="crimson",
        linewidth=2,
        marker="o",
        label="C+G Content (%)",
    )
    ax1.plot(
        windows,
        results["info"],
        color="darkblue",
        linewidth=2,
        marker="s",
        linestyle="--",
        label=r"Info Content $\sigma(S)$ (%)",
    )
    ax1.set_ylabel("Percentage (%)", fontsize=12)
    ax1.set_title(
        f"DNA Promoter Pattern Analysis (Window Size = {window_size} bp)",
        fontsize=14,
        fontweight="bold",
    )
    ax1.grid(True, linestyle=":", alpha=0.7)
    ax1.legend(loc="upper right", fontsize=11)

    # 5. Take the center of each pattern and plot it on a second chart
    ax2.plot(
        windows,
        results["cow_local"],
        color="darkgreen",
        linewidth=2,
        marker="^",
        label="Local Center of Weight (within window)",
    )
    ax2.axhline(
        y=window_size / 2.0,
        color="gray",
        linestyle=":",
        label="Geometric Center (15.0)",
    )
    ax2.set_xlabel("Sliding Window Index", fontsize=12)
    ax2.set_ylabel("Center of Weight (bp)", fontsize=12)
    ax2.set_title(
        "Chart 2: Center of Weight per Window Pattern",
        fontsize=13,
        fontweight="bold",
    )
    ax2.grid(True, linestyle=":", alpha=0.7)
    ax2.legend(loc="upper right", fontsize=11)

    plt.tight_layout()
    plt.show()


S = "CGGACTGATCTAT" + ("A" * 27) + "CGTAGCATCTATCGATCTATCTAGCGATCTA"
WINDOW_SIZE = 30

# 6. Take the DNA sequence of a promotor and generate the pattern
results = analyze_promoter_pattern(S, window_size=WINDOW_SIZE)

print(f"Sequence S Length: {len(S)} bp")
print(f"Total Sliding Windows: {len(results['cg'])}\n")
print(f"Average C+G Content across windows: {np.mean(results['cg']):.2f}%")
print(
    f"Average Information Content sigma(S): {np.mean(results['info']):.2f}%"
)
print(
    f"Average Center of Weight (local): {np.mean(results['cow_local']):.2f} bp\n"
)

print("Window # | C+G Content (%) | Info Content sigma(S) | Center of Weight")
for i in range(min(5, len(results["cg"]))):
    print(
        f"{i:8d} | {results['cg'][i]:15.2f} | {results['info'][i]:21.2f} | {results['cow_local'][i]:16.2f}"
    )

plot_promoter_patterns(S, results, window_size=WINDOW_SIZE)