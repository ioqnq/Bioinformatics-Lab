'''
Implement a software app that aligns two DNA sequence by using Needlemab-Wunsch algorithm.

S1 = "ACCGTGAAGCCAATAC"
S2= "AGCGTGCAGCCAATAC"
'''


import matplotlib.pyplot as plt
import seaborn as sns


# match: reward score for matching identical characters.
# mismatch: penalty score for aligning differing characters (substitution).
# gap: penalty score for inserting a gap ('-') in either sequence (indel).
def needleman_wunsch(seq1, seq2, match=1, mismatch=-1, gap=-1):
    m, n = len(seq1), len(seq2)

    score = [[0] * (n + 1) for _ in range(m + 1)]

    # fill base case column 0: aligning prefix of seq1 against empty seq2
    for i in range(m + 1):
        score[i][0] = i * gap

    # fill base case row 0: aligning empty seq1 against prefix of seq2
    for j in range(n + 1):
        score[0][j] = j * gap

    # go over seq1
    for i in range(1, m + 1):
        # go over seq2
        for j in range(1, n + 1):

            if seq1[i - 1] == seq2[j - 1]:
                s = match
            else:
                s = mismatch

            # calculate the cell value as the max of the 3 choices
            # diagonal: align seq1[i-1] directly with seq2[j-1]
            # top: align seq1[i-1] with a gap '-' in seq2 (delete)
            # left: align a gap '-' in seq1 with seq2[j-1] (insert)
            score[i][j] = max(
                score[i - 1][j - 1] + s,  # diagonal
                score[i - 1][j] + gap,    # top
                score[i][j - 1] + gap,    # left
            )

    # lists to collect aligned characters in reverse order to begin reconstruct
    align1, align2 = [], []

    # start from bottom-right
    i, j = m, n

    while i > 0 and j > 0:
        s = match if seq1[i - 1] == seq2[j - 1] else mismatch

        # check if current cell originated from a diagonal move (Match/Mismatch)
        if score[i][j] == score[i - 1][j - 1] + s:
            align1.append(seq1[i - 1])
            align2.append(seq2[j - 1])
            i -= 1
            j -= 1
        # check if current cell originated from a top move (gap in seq2)
        elif score[i][j] == score[i - 1][j] + gap:
            align1.append(seq1[i - 1])
            align2.append("-")
            i -= 1
        # the cell originated from a left move (gap in seq1)
        else:
            align1.append("-")
            align2.append(seq2[j - 1])
            j -= 1

    while i > 0:
        align1.append(seq1[i - 1])
        align2.append("-")
        i -= 1
    while j > 0:
        align1.append("-")
        align2.append(seq2[j - 1])
        j -= 1

    # reverse for final sequemce
    align1 = "".join(reversed(align1))
    align2 = "".join(reversed(align2))

    return align1, align2, score[m][n], score


def plot_heatmap(seq1, seq2, score_matrix):
    x_labels = ["-"] + list(seq2)
    y_labels = ["-"] + list(seq1)

    plt.figure(figsize=(10, 8))

    sns.heatmap(
        score_matrix,
        annot=True,
        fmt="d",
        cmap="coolwarm",
        xticklabels=x_labels,
        yticklabels=y_labels,
        cbar_kws={"label": "Alignment Score"},
    )

    plt.title("Needleman-Wunsch Dynamic Programming Matrix")
    plt.xlabel("Sequence 2 (S2)")
    plt.ylabel("Sequence 1 (S1)")

    plt.tight_layout()
    plt.show()


S1 = "ACCGTGAAGCCAATAC"
S2 = "AGCGTGCAGCCAATAC"

aligned_s1, aligned_s2, alignment_score, dp_matrix = needleman_wunsch(S1, S2)

print(f"Alignment Score: {alignment_score}\n")
print(f"S1: {aligned_s1}")
print(f"S2: {aligned_s2}")

plot_heatmap(S1, S2, dp_matrix)