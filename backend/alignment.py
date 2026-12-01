from config import ORIGIN, LEFT, UP, TOPLEFT
from utils import (
    traceback_global, 
    traceback_fitting, 
    traceback_local,
    traceback_local_all,
    get_default_scoring,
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