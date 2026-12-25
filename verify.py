"""First check for the note "The negative part of the adjacency matrix of a connected graph can be reducible".

This program knows only the definitions and the graph with 160 vertices, and nothing of the proofs.

  A is the adjacency matrix of a graph. It has eigenvalues m with orthonormal eigenvectors v. The positive part B is the sum
  of m v v^T over all m > 0, and the negative part C is the sum of (-m) v v^T over all m < 0. So A = B - C.
  A symmetric matrix is reducible if its rows can be divided into two sets, both not empty, such that every entry with its
  row in one set and its column in the other set is 0.

All numbers are whole numbers or fractions, so there are no rounding errors.

Python 3, no packages:   python3 verify.py
"""
from fractions import Fraction
from itertools import product
from math import prod


def need(condition, text):
    if not condition:
        raise SystemExit("ERROR: " + text)


# ------------------------------------------------------------------------------------------------ the graph with 160 vertices

# The field with four elements 0, 1, 2, 3. The sum of a and b is a ^ b, and 2 * 2 = 3, 2 * 3 = 1, 3 * 3 = 2.
TIMES = [[0, 0, 0, 0], [0, 1, 2, 3], [0, 2, 3, 1], [0, 3, 1, 2]]
DIRECTIONS = [(1, x, TIMES[x][x]) for x in range(4)] + [(0, 1, 0), (0, 0, 1)]

points = list(product(range(4), repeat=3))
lines = sorted({tuple(sorted(tuple(a ^ TIMES[c][b] for a, b in zip(p, d)) for c in range(4))) for p in points for d in DIRECTIONS})
vertices = points + lines
n = len(vertices)


def adjacent(x, y):
    if x == y:
        return False
    if len(x) == len(y) == 3:                                  # two points: is there a line with both of them?
        return any(x in L and y in L for L in lines)
    if len(x) == len(y) == 4:                                  # two lines: do they have a common point?
        return any(p in y for p in x)
    return x in y or y in x                                    # a point and a line: is the point on the line?


neighbors = [[j for j, y in enumerate(vertices) if adjacent(x, y)] for x in vertices]


# ------------------------------------------------------------------------------------------------------------ exact matrices


def times_A_minus(r, M):
    """The matrix (A - r) M."""
    return [[a - r * b for a, b in zip(map(sum, zip(*(M[j] for j in neighbors[i]))), M[i])] for i in range(n)]


def product_over(roots):
    """The product of all matrices A - r with r in the list."""
    M = [[int(i == j) for j in range(n)] for i in range(n)]
    for r in roots:
        M = times_A_minus(r, M)
    return M


def blocks(M):
    """The smallest sets of rows such that all entries of M between different sets are 0, by their sizes."""
    todo, sizes = set(range(n)), []
    while todo:
        stack, found = [min(todo)], set()
        while stack:
            i = stack.pop()
            if i not in found:
                found.add(i)
                stack += [j for j in range(n) if M[i][j] and j not in found]
        todo -= found
        sizes.append(sorted(found))
    return sizes


need(len(points) == 64 and len(lines) == 96, "64 points and 96 lines")
A = [[int(j in N) for j in range(n)] for N in map(set, neighbors)]
need(all(A[i][j] == A[j][i] for i in range(n) for j in range(n)), "A is symmetric")
print("vertices %d, edges %d, degrees %s" % (n, sum(map(sum, A)) // 2, sorted({sum(row) for row in A})))
need(len(blocks(A)) == 1, "the graph is connected")
print("the graph is connected, so A is irreducible")

# If the product of the matrices A - r is 0, then every eigenvalue of A is one of the numbers r.
EIGENVALUES = [24, 14, 6, 0, -4, -6]
need(not any(map(any, product_over(EIGENVALUES))), "all eigenvalues of A are in the list")
projection = {}
for r in EIGENVALUES:
    others = [m for m in EIGENVALUES if m != r]
    M, c = product_over(others), prod(r - m for m in others)
    projection[r] = [[Fraction(a, c) for a in row] for row in M]            # the projection to the eigenvectors for r
multiplicity = {r: sum(P[i][i] for i in range(n)) for r, P in projection.items()}
print("eigenvalues of A: " + ", ".join("%d (%s times)" % q for q in multiplicity.items()))
need(sum(multiplicity.values()) == n and all(m > 0 for m in multiplicity.values()), "the multiplicities")


def part(sign):
    """The sum of |r| times the projection for r, over all eigenvalues r with this sign."""
    M = [[Fraction(0)] * n for _ in range(n)]
    for r in EIGENVALUES:
        if r * sign > 0:
            M = [[a + abs(r) * b for a, b in zip(x, y)] for x, y in zip(M, projection[r])]
    return M


B, C = part(1), part(-1)
need(all(B[i][j] - C[i][j] == A[i][j] for i in range(n) for j in range(n)), "A = B - C")

print("\nThe positive part B:")
print("  sizes of the blocks: %s" % [len(b) for b in blocks(B)])
need(len(blocks(B)) == 1, "B is irreducible")

print("The negative part C:")
found = blocks(C)
print("  sizes of the blocks: %s" % [len(b) for b in found])
need(found == [list(range(64)), list(range(64, 160))], "C has one block for the points and one for the lines")
for name, b in (("points", found[0]), ("lines", found[1])):
    values = {kind: {C[i][j] for i in b for j in b if kind == ("same" if i == j else "adjacent" if A[i][j] else "not adjacent")}
              for kind in ("same", "adjacent", "not adjacent")}
    print("  entries for two %s: " % name + ", ".join("%s %s" % (k, "/".join(map(str, v))) for k, v in values.items()))
    expected = (Fraction(27, 16), Fraction(-9, 16), Fraction(3, 16)) if name == "points" else (Fraction(25, 12), Fraction(-5, 12), Fraction(1, 12))
    need([v for v in values.values()] == [{e} for e in expected], "the entries of C")
between = sum(A[i][j] for i in found[0] for j in found[1])
print("  between points and lines all entries of C are 0, but the graph has %d edges there" % between)
need(between == 384, "384 edges between points and lines")
print("\nCONFIRMED")
