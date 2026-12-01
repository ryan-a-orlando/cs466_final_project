import matplotlib.pyplot as plt

def plot_optimal_local_traceback(v, w, M, pointers, init_positions,
                          save_path="fasta_optimal_traceback.png"):
    """
    Plot only the cells and arrows belonging to optimal local tracebacks.

    All optimal paths are included, including tied traceback directions.
    """

    print("\n==============\nPlotting started\n==============\n")

    m, n = len(v), len(w)

    # Collect optimal traceback edges and visited cells
    edges = set()
    visited = set()
    origins = set()
    endpoints = set()

    def backtrack(i, j):

        if (i, j) in visited:
            return

        visited.add((i, j))

        if M[i][j] == 0:
            origins.add((i, j))
            return

        for di, dj in pointers[i][j]:

            ni, nj = i + di, j + dj

            edges.add(((i, j), (ni, nj)))
            backtrack(ni, nj)

    # Start from all maximum-scoring endpoints
    for i, j in init_positions:
        endpoints.add((i, j))
        backtrack(i, j)

    # Determine the smallest region containing optimal paths
    rows = [i for i, j in visited]
    cols = [j for i, j in visited]

    # min_i, max_i = min(rows), max(rows)
    # min_j, max_j = min(cols), max(cols)
    min_i, max_i = 0, m
    min_j, max_j = 0, n

    fig, ax = plt.subplots(
        figsize=(
            max(7, (max_j - min_j + 1) * 0.5),
            max(5, (max_i - min_i + 1) * 0.5)
        )
    )

    # Draw only visited cells
    for i, j in visited:

        x, y = j, max_i - i

        ax.scatter(
            x, y,
            color="lightgray",
            s=100,
            zorder=2
        )

        if (i, j) in origins:
            ax.scatter(
                x, y,
                marker="s",
                color="gray",
                s=120,
                zorder=4
            )

        if (i, j) in endpoints:
            ax.scatter(
                x, y,
                marker="o",
                facecolors="none",
                edgecolors="red",
                linewidths=2,
                s=180,
                zorder=5
            )

    # Draw only optimal traceback arrows
    for (i, j), (ni, nj) in edges:

        x1, y1 = j, max_i - i
        x2, y2 = nj, max_i - ni

        ax.annotate(
            "",
            xy=(x2, y2),
            xytext=(x1, y1),
            arrowprops=dict(
                arrowstyle="->",
                color="steelblue",
                lw=1.5,
                shrinkA=8,
                shrinkB=8
            ),
            zorder=3
        )

    # Label sequence positions
    ax.set_xticks(range(min_j, max_j + 1))
    ax.set_xticklabels(
        [f"{j}:{w[j-1] if j > 0 else '-'}"
         for j in range(min_j, max_j + 1)],
        rotation=45
    )

    ax.set_yticks(range(max_i - max_i, max_i - min_i + 1))
    ax.set_yticklabels(
        [f"{i}:{v[i-1] if i > 0 else '-'}"
         for i in range(max_i, min_i - 1, -1)]
    )

    ax.set_xlim(min_j - 0.5, max_j + 0.5)
    ax.set_ylim(-0.5, max_i - min_i + 0.5)

    ax.set_xlabel("Reference sequence (w)")
    ax.set_ylabel("Short sequence (v)")
    ax.set_title("Optimal Local Alignment Tracebacks")

    ax.set_aspect("equal")
    ax.grid(True, alpha=0.3)

    plt.tight_layout()
    # plt.savefig(save_path, dpi=200, bbox_inches="tight")
    # plt.close(fig)

    # return visited, edges
    return fig