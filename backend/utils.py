from config import LEFT, UP, TOPLEFT, ORIGIN, keys
from fastapi import HTTPException

def traceback_global(v, w, pointers, init_i=None, init_j=None):
    i = len(v) if init_i is None else init_i
    j = len(w) if init_j is None else init_j

    new_v = []
    new_w = []

    while i > 0 or j > 0:
        di, dj = pointers[i][j]

        if (di, dj) == LEFT:
            new_v.append('-')
            new_w.append(w[j-1])
        elif (di, dj) == UP:
            new_v.append(v[i-1])
            new_w.append('-')
        elif (di, dj) == TOPLEFT:
            new_v.append(v[i-1])
            new_w.append(w[j-1])

        i, j = i + di, j + dj

    return ''.join(new_v[::-1]) + '\n' + ''.join(new_w[::-1])

#------------------------------------------------------

def traceback_fitting(v, w, M, init_j, pointers):
    i, j = len(v), init_j
    new_v = []
    new_w = []
    while True:
        di, dj = pointers[i][j]
        if (di,dj) == LEFT:
            new_v.append('-')
            new_w.append(w[j-1])
        elif (di,dj) == UP:
            new_v.append(v[i-1])
            new_w.append('-')
        elif (di,dj) == TOPLEFT:
            new_v.append(v[i-1])
            new_w.append(w[j-1])
        i, j = i + di, j + dj
        if (i <= 0):
            break
    return ''.join(new_v[::-1]) + '\n'+''.join(new_w[::-1])

#------------------------------------------------------

def traceback_local(v, w, M, init_i, init_j, pointers):
    i,j = init_i, init_j
    new_v = []
    new_w = []
    while True:
        di, dj = pointers[i][j]
        if (di,dj) == LEFT:
            new_v.append('-')
            new_w.append(w[j-1])
        elif (di,dj) == UP:
            new_v.append(v[i-1])
            new_w.append('-')
        elif (di,dj) == TOPLEFT:
            new_v.append(v[i-1])
            new_w.append(w[j-1])
        i, j = i + di, j + dj
        if (M[i][j] == 0):
            break
    return ''.join(new_v[::-1]) + '\n'+''.join(new_w[::-1])

#------------------------------------------------------

def traceback_local_all(v, w, M, init_i, init_j, pointers):
    """
    Returns all possible optimal local alignments
    starting from a given maximum-scoring endpoint.
    """

    results = []

    def backtrack(i, j, aligned_v, aligned_w):

        # Stop when we reach a zero-score cell
        if M[i][j] == 0:
            alignment = (
                ''.join(aligned_v[::-1])
                + '\n'
                + ''.join(aligned_w[::-1])
            )

            results.append(alignment)
            return

        for di, dj in pointers[i][j]:

            if (di, dj) == LEFT:
                backtrack(
                    i,
                    j-1,
                    aligned_v + ['-'],
                    aligned_w + [w[j-1]]
                )

            elif (di, dj) == UP:
                backtrack(
                    i-1,
                    j,
                    aligned_v + [v[i-1]],
                    aligned_w + ['-']
                )

            elif (di, dj) == TOPLEFT:
                backtrack(
                    i-1,
                    j-1,
                    aligned_v + [v[i-1]],
                    aligned_w + [w[j-1]]
                )

    backtrack(init_i, init_j, [], [])

    return results

#------------------------------------------------------

def get_default_scoring(list_of_chars: list = keys):

    if '-' not in list_of_chars:
        list_of_chars.append('-')

    delta = {}
    for i in range(len(list_of_chars)):
        delta[list_of_chars[i]] = {k : v for (k,v) in zip(list_of_chars, 
                                                          [1 if list_of_chars[i] == list_of_chars[j]  
                                                           else -1 for j in range(len(list_of_chars))])}
    return delta

#------------------------------------------------------

def has_valid_chars(s: str, chars:list = keys):
    return all(char in chars for char in s)

#------------------------------------------------------

def parse_pointers(pointers: list):
    pointer_map = {
        ORIGIN: "_O",
        LEFT: "LE",
        UP: "UP",
        TOPLEFT: "TL"
    }

    return [
        [pointer_map.get(cell, "") for cell in row]
        for row in pointers
    ]

#------------------------------------------------------

def parse_pointers_local(pointers):

    pointer_map = {
        ORIGIN: "_O",
        LEFT: "LE",
        UP: "UP",
        TOPLEFT: "TL"
    }

    return [
        [
            [pointer_map[p] for p in cell]
            for cell in row
        ]
        for row in pointers
    ]

#------------------------------------------------------
# AFFINE GAP TRACEBACK - Global
#------------------------------------------------------

def traceback_gap_affine(v, w, M_ptr, X_ptr, Y_ptr, end_states):
    """
    Return all optimal global alignments using affine gap penalties.

    States:
        M: Match/mismatch (diagonal)
        X: Gap in w (UP)
        Y: Gap in v (LEFT)

    M_ptr, X_ptr, Y_ptr store predecessor states for each cell.
    end_states contains all optimal ending states.
    """

    results = []

    def backtrack(i, j, state, aligned_v, aligned_w):

        # Reached the global alignment origin
        if i == 0 and j == 0:
            results.append(
                ''.join(aligned_v[::-1])
                + '\n'
                + ''.join(aligned_w[::-1])
            )
            return

        if state == "M":

            for prev_state in M_ptr[i][j]:
                backtrack(
                    i - 1,
                    j - 1,
                    prev_state,
                    aligned_v + [v[i - 1]],
                    aligned_w + [w[j - 1]]
                )

        elif state == "X":

            for prev_state in X_ptr[i][j]:
                backtrack(
                    i - 1,
                    j,
                    prev_state,
                    aligned_v + [v[i - 1]],
                    aligned_w + ['-']
                )

        elif state == "Y":

            for prev_state in Y_ptr[i][j]:
                backtrack(
                    i,
                    j - 1,
                    prev_state,
                    aligned_v + ['-'],
                    aligned_w + [w[j - 1]]
                )

    m, n = len(v), len(w)

    for state in end_states:
        backtrack(m, n, state, [], [])

    # Remove duplicate alignments
    return list(dict.fromkeys(results))

#------------------------------------------------------
# AFFINE GAP TRACEBACK - Fitting
#------------------------------------------------------

def traceback_fitting_affine(
    v, w, M_ptr, X_ptr, Y_ptr, end_positions
):
    """
    Return all optimal fitting alignments using affine gap penalties.

    The entire sequence v is aligned to a substring of w.

    States:
        M: Match/mismatch (diagonal)
        X: Gap in w (UP)
        Y: Gap in v (LEFT)

    Traceback stops when i == 0 because v has been fully consumed.
    Any unaligned prefix of w is omitted.
    """
    results = []

    def backtrack(i, j, state, aligned_v, aligned_w):

        # Entire short sequence has been consumed.
        if i == 0:
            results.append(
                ''.join(aligned_v[::-1])
                + '\n'
                + ''.join(aligned_w[::-1])
            )
            return

        if state == "M":
            for prev_state in M_ptr[i][j]:
                backtrack(
                    i - 1, j - 1, prev_state,
                    aligned_v + [v[i - 1]],
                    aligned_w + [w[j - 1]]
                )

        elif state == "X":
            for prev_state in X_ptr[i][j]:
                backtrack(
                    i - 1, j, prev_state,
                    aligned_v + [v[i - 1]],
                    aligned_w + ['-']
                )

        elif state == "Y":
            for prev_state in Y_ptr[i][j]:
                backtrack(
                    i, j - 1, prev_state,
                    aligned_v + ['-'],
                    aligned_w + [w[j - 1]]
                )

    for i, j, state in end_positions:
        backtrack(i, j, state, [], [])

    return list(dict.fromkeys(results))

#------------------------------------------------------
# AFFINE GAP TRACEBACK - Local
#------------------------------------------------------

def traceback_local_affine(
    v, w, M, X, Y,
    M_ptr, X_ptr, Y_ptr,
    end_positions
):
    """
    Return all optimal local alignments using affine gap penalties.

    Traceback stops when it reaches a zero-valued DP cell.

    States:
        M: Match/mismatch (diagonal)
        X: Gap in w (UP)
        Y: Gap in v (LEFT)
    """
    results = []

    def backtrack(i, j, state, aligned_v, aligned_w):

        # Stop at the local-alignment reset point.
        if (
            state == "M" and M[i][j] == 0
            or state == "X" and X[i][j] == 0
            or state == "Y" and Y[i][j] == 0
        ):
            if aligned_v:
                results.append(
                    ''.join(aligned_v[::-1])
                    + '\n'
                    + ''.join(aligned_w[::-1])
                )
            return

        if state == "M":
            for prev_state in M_ptr[i][j]:
                backtrack(
                    i - 1, j - 1, prev_state,
                    aligned_v + [v[i - 1]],
                    aligned_w + [w[j - 1]]
                )

        elif state == "X":
            for prev_state in X_ptr[i][j]:
                backtrack(
                    i - 1, j, prev_state,
                    aligned_v + [v[i - 1]],
                    aligned_w + ['-']
                )

        elif state == "Y":
            for prev_state in Y_ptr[i][j]:
                backtrack(
                    i, j - 1, prev_state,
                    aligned_v + ['-'],
                    aligned_w + [w[j - 1]]
                )

    for i, j, state in end_positions:
        backtrack(i, j, state, [], [])

    return list(dict.fromkeys(results))


#------------------------------------------------------
# AFFINE GAP TRACEBACK - General helper - Cell
#------------------------------------------------------

def traceback_gap_affine_from_cell(
    v, w,
    matrices,
    pointers,
    i, j, state,
    mode="global"
):
    """
    Trace back affine alignment from a specified cell and state.

    mode:
        global  - stop at (0, 0)
        fitting - stop when i == 0
        local   - stop when the current state's score is zero
    """

    M = matrices["M"]
    X = matrices["X"]
    Y = matrices["Y"]

    M_ptr = pointers["M"]
    X_ptr = pointers["X"]
    Y_ptr = pointers["Y"]

    results = []

    def backtrack(i, j, state, aligned_v, aligned_w):

        # Mode-specific stopping conditions
        if mode == "global" and i == 0 and j == 0:
            results.append(
                ''.join(aligned_v[::-1])
                + '\n'
                + ''.join(aligned_w[::-1])
            )
            return

        if mode == "fitting" and i == 0:
            results.append(
                ''.join(aligned_v[::-1])
                + '\n'
                + ''.join(aligned_w[::-1])
            )
            return

        if mode == "local":
            current_matrix = {
                "M": M,
                "X": X,
                "Y": Y
            }[state]

            if current_matrix[i][j] == 0:
                if aligned_v:
                    results.append(
                        ''.join(aligned_v[::-1])
                        + '\n'
                        + ''.join(aligned_w[::-1])
                    )
                return

        # Select the appropriate predecessor pointers
        current_ptr = {
            "M": M_ptr,
            "X": X_ptr,
            "Y": Y_ptr
        }[state]

        for prev_state in current_ptr[i][j]:

            if state == "M":
                backtrack(
                    i - 1, j - 1, prev_state,
                    aligned_v + [v[i - 1]],
                    aligned_w + [w[j - 1]]
                )

            elif state == "X":
                backtrack(
                    i - 1, j, prev_state,
                    aligned_v + [v[i - 1]],
                    aligned_w + ['-']
                )

            elif state == "Y":
                backtrack(
                    i, j - 1, prev_state,
                    aligned_v + ['-'],
                    aligned_w + [w[j - 1]]
                )

    backtrack(i, j, state, [], [])

    return list(dict.fromkeys(results))


#------------------------------------------------------
# Gap Affine - Helper functions
#------------------------------------------------------

def prepare_affine_input(req):

    V = req.short
    W = req.reference

    keys = req.sigma if req.sigma is not None else keys

    if req.scoring is None:
        delta = get_default_scoring(list_of_chars=list(keys))
    else:
        delta = req.scoring

    if not has_valid_chars(V, chars=keys) or \
       not has_valid_chars(W, chars=keys):

        raise HTTPException(
            status_code=400,
            detail="Short and/or Reference contains invalid characters"
        )

    return V, W, delta


def json_safe_matrices(matrices):
    """
    Convert -inf values to None so matrices can be JSON serialized.
    """
    import math

    return {
        state: [
            [
                value if math.isfinite(value) else None
                for value in row
            ]
            for row in matrix
        ]
        for state, matrix in matrices.items()
    }


def validate_affine_state(state):

    if state not in ("M", "X", "Y"):
        raise HTTPException(
            status_code=400,
            detail="Invalid state. Use M, X, or Y."
        )