from config import ORIGIN, LEFT, UP, TOPLEFT
from utils import (
    traceback_global, 
    traceback_fitting, 
    traceback_local,
    traceback_local_all,
    traceback_gap_affine,
    traceback_fitting_affine,
    traceback_local_affine,
    get_default_scoring,
    prepare_affine_input,
    json_safe_matrices,
    validate_affine_state
)

#=====================================================================
#                   GLOBAL ALIGNMENT
#=====================================================================

def global_align(v, w, delta, _print=False):
    """
    Returns the score of the maximum scoring alignment of the strings v and w, as well as the actual alignment as
    computed by traceback_global.

    :param: v - input
    :param: w - compare against
    :param: delta - cost function (dict[input][against U {"-"}])
    """
    M = [[0 for j in range(len(w)+1)] for i in range(len(v)+1)]
    pointers = [[ORIGIN for j in range(len(w)+1)] for i in range(len(v)+1)]
    score, alignment = None, None

    # YOUR CODE HERE

    # ------------- work on pointers and score -------------

    pointers[0][0] = ORIGIN

    # ------------- first column - full deletion -------------
    for i in range(1, len(v) + 1):
        M[i][0] = M[i-1][0] + delta[v[i-1]]["-"]
        pointers[i][0] = UP

    # ------------- first row - full insertion -------------
    for j in range(1, len(w) + 1):
        M[0][j] = M[0][j-1] + delta["-"][w[j-1]]
        pointers[0][j] = LEFT

    # ------------- DP algo - global alignment -------------
    for i in range (1, len(v)+1):
        for j in range (1, len(w)+1):

            del_score = M[i-1][j] + delta[v[i-1]]["-"] # deletion
            ins_score = M[i][j-1] + delta["-"][w[j-1]] # insertion
            match_mismatch_score = M[i-1][j-1] + delta[v[i-1]][w[j-1]] # if match or mismatch

            # Note: we are using i-1, j-1 for strings v,w since the i-th element index is from 0 in python-string and 1 in the for-loop

            M[i][j] = max(del_score, ins_score, match_mismatch_score)

            # record the pointer action at i,j position
            if M[i][j] == del_score:
                pointers[i][j] = UP
            elif M[i][j] == ins_score:
                pointers[i][j] = LEFT
            elif M[i][j] == match_mismatch_score:
                pointers[i][j] = TOPLEFT

    # ------------- return and print the final values -------------
    
    score = M[len(v)][len(w)]
    alignment = traceback_global(v,w,pointers)

    if _print:

        print("\nGlobal edit-distance score for:\n-> ", v, "\n-> ", w, "\n--------\n = ", score)
        print("\nAlignment:\n")

        for i in range(0, len(v)+1):
            for j in range(0, len(w)+1):

                if pointers[i][j] == UP:
                    print("UP ", end="")
                elif pointers[i][j] == TOPLEFT:
                    print("TL ", end="")
                elif pointers[i][j] == LEFT:
                    print("LF ", end="")
                elif pointers[i][j] == ORIGIN:
                    print("OG ", end="")
            print("\n")

    return score, alignment, pointers, M

#=====================================================================
#                   FITTING ALIGNMENT
#=====================================================================

def fitting_align(short, reference, delta):
    """
    Returns the score of the maximum scoring alignment of short and all
    substrings of reference.

    :param: short the shorter of the two strings we are trying to align
    :param: reference the longer string among whose substrings we are doing global alignment
    :param: delta the scoring function for the alphabet of the two strings

    :returns: a tuple (score, alignment)
    """
    M = [[0 for j in range(len(reference)+1)] for i in range(len(short)+1)]
    pointers = [[ORIGIN for j in range(len(reference)+1)] for i in range(len(short)+1)]

    # which last row element (m,"j") will hold the max score - assign score and j to these vars
    score = None
    init_j = 0

    #string lengths
    m = len(short)
    n = len(reference)

    # ------------------ YOUR CODE HERE ------------------

    # ------------------ first row - start anywhere - full origins ------------------
    for j in range(1, n+1):
        M[0][j] = 0
        pointers[0][j] = ORIGIN

    # ------------------ first column - full deletion ------------------

    for i in range(1, m+1):
        M[i][0] = M[i-1][0] + delta[short[i-1]]["-"]
        pointers[i][0] = UP

    # ------------------ do normal alignment algo now ------------------

    for i in range (1, m+1):
        for j in range (1, n+1):

            del_score = M[i-1][j] + delta[short[i-1]]["-"] # deletion
            ins_score = M[i][j-1] + delta["-"][reference[j-1]] # insertion
            match_mismatch_score = M[i-1][j-1] + delta[short[i-1]][reference[j-1]] # if match or mismatch

            # Note: we are using i-1, j-1 for strings v,w since the i-th element index is from 0 in python-string and 1 in the for-loop

            M[i][j] = max(del_score, ins_score, match_mismatch_score)

            # record the pointer action at i,j position
            if M[i][j] == del_score:
                pointers[i][j] = UP
            elif M[i][j] == ins_score:
                pointers[i][j] = LEFT
            elif M[i][j] == match_mismatch_score:
                pointers[i][j] = TOPLEFT

    # ------------------ get max fitting alignment score - from last row ------------------

    score = M[m][0]
    end_j = 0

    for j in range(1, n+1):
        if M[m][j] >= score:
            score = M[m][j]
            end_j = j

    alignment = traceback_fitting(short, reference, M, end_j, pointers)
    return score, alignment, pointers, end_j, M

#=====================================================================
#                   LOCAL ALIGNMENT
#=====================================================================

def local_align(v, w, delta):
    """
    Returns all maximum-scoring local alignments of v and w.

    Returns:
        score: Maximum local alignment score.
        alignments: List of all optimal alignments.
        pointers: DP traceback pointer matrix.
        init_positions: All endpoints with maximum score.
    """

    print("\n==============\nLocal Alignment invoked\n==============\n")

    m = len(v)
    n = len(w)

    M = [[0 for j in range(n+1)] for i in range(m+1)]
    pointers = [[[] for j in range(n+1)] for i in range(m+1)]

    score = 0
    init_positions = []

    # ------------------ Fill DP matrix ------------------

    for i in range(1, m+1):
        for j in range(1, n+1):

            del_score = M[i-1][j] + delta[v[i-1]]["-"]
            ins_score = M[i][j-1] + delta["-"][w[j-1]]
            match_mismatch_score = M[i-1][j-1] + delta[v[i-1]][w[j-1]]

            M[i][j] = max(
                del_score,
                ins_score,
                match_mismatch_score,
                0
            )

            # Store ALL optimal traceback directions

            if M[i][j] == 0:
                pointers[i][j] = [ORIGIN]

            else:
                if M[i][j] == del_score:
                    pointers[i][j].append(UP)

                if M[i][j] == ins_score:
                    pointers[i][j].append(LEFT)

                if M[i][j] == match_mismatch_score:
                    pointers[i][j].append(TOPLEFT)

            # ------------------ Track maximum score ------------------

            if M[i][j] > score:
                score = M[i][j]
                init_positions = [(i, j)]

            elif M[i][j] == score and score > 0:
                init_positions.append((i, j))

    # ------------------ Traceback all optimal alignments ------------------

    alignments = []

    for i, j in init_positions:
        alignments.extend(
            traceback_local_all(v, w, M, i, j, pointers)
        )

    # Remove duplicate alignments while preserving order
    alignments = list(dict.fromkeys(alignments))

    return score, alignments, pointers, init_positions, M

#=====================================================================
#                   GLOBAL ALIGNMENT WITH AFFINE GAPS
#=====================================================================

def global_align_affine(v, w, delta, gap_open, gap_extend):
    """
    Global sequence alignment using affine gap penalties.

    Parameters:
        v: First sequence.
        w: Second sequence.
        delta: Substitution scoring dictionary.
        gap_open: Penalty for opening a gap.
        gap_extend: Penalty for extending an existing gap.

    Returns:
        score: Optimal global alignment score.
        alignments: All optimal alignments.
        matrices: Dictionary containing M, X, Y DP matrices.
        pointers: Dictionary containing M, X, Y traceback pointers.
        end_states: All optimal ending states.
    """

    import math

    m, n = len(v), len(w)
    NEG_INF = float("-inf")

    # --------------------------------------------------
    # Initialize DP matrices
    # --------------------------------------------------

    M = [[NEG_INF for _ in range(n + 1)] for _ in range(m + 1)]
    X = [[NEG_INF for _ in range(n + 1)] for _ in range(m + 1)]
    Y = [[NEG_INF for _ in range(n + 1)] for _ in range(m + 1)]

    # --------------------------------------------------
    # Initialize traceback pointer matrices
    # Each cell stores all optimal predecessor states.
    # --------------------------------------------------

    M_ptr = [[[] for _ in range(n + 1)] for _ in range(m + 1)]
    X_ptr = [[[] for _ in range(n + 1)] for _ in range(m + 1)]
    Y_ptr = [[[] for _ in range(n + 1)] for _ in range(m + 1)]

    # States:
    # M = match/mismatch
    # X = gap in w (UP)
    # Y = gap in v (LEFT)

    M[0][0] = 0

    # --------------------------------------------------
    # First column: gaps in w
    # --------------------------------------------------

    for i in range(1, m + 1):

        if i == 1:
            X[i][0] = M[i - 1][0] + gap_open
            X_ptr[i][0] = ["M"]

        else:
            X[i][0] = X[i - 1][0] + gap_extend
            X_ptr[i][0] = ["X"]

    # --------------------------------------------------
    # First row: gaps in v
    # --------------------------------------------------

    for j in range(1, n + 1):

        if j == 1:
            Y[0][j] = M[0][j - 1] + gap_open
            Y_ptr[0][j] = ["M"]

        else:
            Y[0][j] = Y[0][j - 1] + gap_extend
            Y_ptr[0][j] = ["Y"]

    # --------------------------------------------------
    # Fill DP matrices
    # --------------------------------------------------

    for i in range(1, m + 1):
        for j in range(1, n + 1):

            # ------------------ M: Match / mismatch ------------------

            diagonal_scores = {
                "M": M[i - 1][j - 1],
                "X": X[i - 1][j - 1],
                "Y": Y[i - 1][j - 1]
            }

            best_diagonal = max(diagonal_scores.values())

            M[i][j] = (
                best_diagonal + delta[v[i - 1]][w[j - 1]]
            )

            M_ptr[i][j] = [
                state
                for state, value in diagonal_scores.items()
                if value == best_diagonal
            ]

            # ------------------ X: Gap in w (UP) ------------------

            x_scores = {
                "M": M[i - 1][j] + gap_open,
                "X": X[i - 1][j] + gap_extend
            }

            X[i][j] = max(x_scores.values())

            X_ptr[i][j] = [
                state
                for state, value in x_scores.items()
                if value == X[i][j]
            ]

            # ------------------ Y: Gap in v (LEFT) ------------------

            y_scores = {
                "M": M[i][j - 1] + gap_open,
                "Y": Y[i][j - 1] + gap_extend
            }

            Y[i][j] = max(y_scores.values())

            Y_ptr[i][j] = [
                state
                for state, value in y_scores.items()
                if value == Y[i][j]
            ]

    # --------------------------------------------------
    # Determine optimal final score and ending states
    # --------------------------------------------------

    final_scores = {
        "M": M[m][n],
        "X": X[m][n],
        "Y": Y[m][n]
    }

    score = max(final_scores.values())

    end_states = [
        state
        for state, value in final_scores.items()
        if value == score
    ]

    # --------------------------------------------------
    # Traceback
    # --------------------------------------------------

    alignments = traceback_gap_affine(
        v,
        w,
        M_ptr,
        X_ptr,
        Y_ptr,
        end_states
    )

    matrices = {
        "M": M,
        "X": X,
        "Y": Y
    }

    pointers = {
        "M": M_ptr,
        "X": X_ptr,
        "Y": Y_ptr
    }

    return score, alignments, matrices, pointers, end_states


def fitting_align_affine(v, w, delta, gap_open, gap_extend):
    """
    Fitting sequence alignment using affine gap penalties.

    Aligns all of v to a substring of w.

    Gap cost:
        gap_open + (k - 1) * gap_extend

    Returns:
        score
        alignments
        matrices
        pointers
        end_positions
    """
    import math

    m, n = len(v), len(w)
    NEG_INF = float("-inf")

    # Three DP matrices
    M = [[NEG_INF for _ in range(n + 1)] for _ in range(m + 1)]
    X = [[NEG_INF for _ in range(n + 1)] for _ in range(m + 1)]
    Y = [[NEG_INF for _ in range(n + 1)] for _ in range(m + 1)]

    # Predecessor-state pointers
    M_ptr = [[[] for _ in range(n + 1)] for _ in range(m + 1)]
    X_ptr = [[[] for _ in range(n + 1)] for _ in range(m + 1)]
    Y_ptr = [[[] for _ in range(n + 1)] for _ in range(m + 1)]

    # Free prefix of w: alignment may start anywhere in w.
    for j in range(n + 1):
        M[0][j] = 0

    # First column: v characters aligned against gaps in w.
    for i in range(1, m + 1):
        if i == 1:
            X[i][0] = M[i - 1][0] + gap_open
            X_ptr[i][0] = ["M"]
        else:
            X[i][0] = X[i - 1][0] + gap_extend
            X_ptr[i][0] = ["X"]

    # Fill matrices
    for i in range(1, m + 1):
        for j in range(1, n + 1):

            # M: match/mismatch
            diagonal_scores = {
                "M": M[i - 1][j - 1],
                "X": X[i - 1][j - 1],
                "Y": Y[i - 1][j - 1]
            }

            best = max(diagonal_scores.values())
            M[i][j] = best + delta[v[i - 1]][w[j - 1]]

            M_ptr[i][j] = [
                state for state, value in diagonal_scores.items()
                if value == best
            ]

            # X: gap in w
            x_scores = {
                "M": M[i - 1][j] + gap_open,
                "X": X[i - 1][j] + gap_extend
            }

            X[i][j] = max(x_scores.values())

            X_ptr[i][j] = [
                state for state, value in x_scores.items()
                if value == X[i][j]
            ]

            # Y: gap in v
            y_scores = {
                "M": M[i][j - 1] + gap_open,
                "Y": Y[i][j - 1] + gap_extend
            }

            Y[i][j] = max(y_scores.values())

            Y_ptr[i][j] = [
                state for state, value in y_scores.items()
                if value == Y[i][j]
            ]

    # Fitting alignment can end at any column in the last row.
    final_scores = []

    for j in range(n + 1):
        final_scores.extend([
            (M[m][j], m, j, "M"),
            (X[m][j], m, j, "X"),
            (Y[m][j], m, j, "Y")
        ])

    score = max(item[0] for item in final_scores)

    end_positions = [
        (i, j, state)
        for value, i, j, state in final_scores
        if value == score
    ]

    # Traceback
    alignments = traceback_fitting_affine(
        v, w,
        M_ptr, X_ptr, Y_ptr,
        end_positions
    )

    matrices = {
        "M": M,
        "X": X,
        "Y": Y
    }

    pointers = {
        "M": M_ptr,
        "X": X_ptr,
        "Y": Y_ptr
    }

    return score, alignments, matrices, pointers, end_positions


def local_align_affine(v, w, delta, gap_open, gap_extend):
    """
    Local sequence alignment using affine gap penalties.

    Gap cost:
        gap_open + (k - 1) * gap_extend

    Returns:
        score
        alignments
        matrices
        pointers
        end_positions
    """
    import math

    m, n = len(v), len(w)

    # Three DP matrices
    M = [[0 for _ in range(n + 1)] for _ in range(m + 1)]
    X = [[0 for _ in range(n + 1)] for _ in range(m + 1)]
    Y = [[0 for _ in range(n + 1)] for _ in range(m + 1)]

    # Predecessor-state pointers
    M_ptr = [[[] for _ in range(n + 1)] for _ in range(m + 1)]
    X_ptr = [[[] for _ in range(n + 1)] for _ in range(m + 1)]
    Y_ptr = [[[] for _ in range(n + 1)] for _ in range(m + 1)]

    # Track the global maximum across all states.
    score = 0
    end_positions = []

    for i in range(1, m + 1):
        for j in range(1, n + 1):

            # M: match/mismatch or local reset
            diagonal_scores = {
                "M": M[i - 1][j - 1],
                "X": X[i - 1][j - 1],
                "Y": Y[i - 1][j - 1]
            }

            best_diagonal = max(diagonal_scores.values())

            match_score = (
                best_diagonal + delta[v[i - 1]][w[j - 1]]
            )

            M[i][j] = max(0, match_score)

            if M[i][j] > 0:
                M_ptr[i][j] = [
                    state
                    for state, value in diagonal_scores.items()
                    if value == best_diagonal
                ]

            # X: gap in w or local reset
            x_scores = {
                "M": M[i - 1][j] + gap_open,
                "X": X[i - 1][j] + gap_extend
            }

            best_x = max(x_scores.values())
            X[i][j] = max(0, best_x)

            if X[i][j] > 0:
                X_ptr[i][j] = [
                    state
                    for state, value in x_scores.items()
                    if value == best_x
                ]

            # Y: gap in v or local reset
            y_scores = {
                "M": M[i][j - 1] + gap_open,
                "Y": Y[i][j - 1] + gap_extend
            }

            best_y = max(y_scores.values())
            Y[i][j] = max(0, best_y)

            if Y[i][j] > 0:
                Y_ptr[i][j] = [
                    state
                    for state, value in y_scores.items()
                    if value == best_y
                ]

            # Update global maximum and endpoints.
            cell_scores = [
                (M[i][j], "M"),
                (X[i][j], "X"),
                (Y[i][j], "Y")
            ]

            for cell_score, state in cell_scores:

                if cell_score > score:
                    score = cell_score
                    end_positions = [(i, j, state)]

                elif cell_score == score and cell_score > 0:
                    end_positions.append((i, j, state))

    # Traceback
    alignments = traceback_local_affine(
        v, w,
        M, X, Y,
        M_ptr, X_ptr, Y_ptr,
        end_positions
    )

    matrices = {
        "M": M,
        "X": X,
        "Y": Y
    }

    pointers = {
        "M": M_ptr,
        "X": X_ptr,
        "Y": Y_ptr
    }

    return score, alignments, matrices, pointers, end_positions
