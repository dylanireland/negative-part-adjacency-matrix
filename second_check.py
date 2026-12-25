"""Second check for the note "The negative part of the adjacency matrix of a connected graph can be reducible".

It shares no code with verify.py.

1. It makes generalized quadrangles of both kinds in the note and tests the axioms and the equation N N^T N = (s + t) N + J.
2. For the quadrangles of order (3, 5) and (4, 4) it writes down the matrix C with the formula of the note and puts B = A + C.
   It checks that B C = 0, and it proves with fractions, by symmetric elimination, that B and C are positive semidefinite. These
   properties determine B and C. For quadrangles that are too small the same elimination finds a negative number.
3. It computes C for a graph with 1200 vertices, made from two copies of the points and one copy of the lines of a quadrangle.
4. It tests the inequalities in the proof of Theorem 3 on the graphs of 2, and the count that gives 14 vertices.
5. It computes B and C for all connected graphs with at most 6 vertices and for random graphs, here with rounding, and tests
   that B is irreducible.
6. It checks the example with weights and four vertices.

Python 3, no packages:   python3 second_check.py
"""
import random
from fractions import Fraction
from itertools import combinations, permutations
from struct import unpack

random.seed(20261224)


def need(condition, text):
    if not condition:
        raise SystemExit("ERROR: " + text)


# --------------------------------------------------------------------------------------------------- 1. quadrangles


class Field:
    """The field with q elements 0, ..., q - 1. For q = 4 and 8 the binary digits are the coefficients of a polynomial."""

    def __init__(self, q):
        self.q, self.even = q, q % 2 == 0
        modulus = {2: 0b11, 4: 0b111, 8: 0b1011}.get(q)

        def times(a, b):
            if not self.even:
                return a * b % q
            r = 0
            while b:
                if b & 1:
                    r ^= a
                a, b = a << 1, b >> 1
                if a >= q:
                    a ^= modulus
            return r

        self.table = [[times(a, b) for b in range(q)] for a in range(q)] if q > 2 else [[0, 0], [0, 1]]
        need(all(sorted(row) == list(range(q)) for row in self.table[1:]), "every number except 0 has an inverse")

    def plus(self, a, b):
        return a ^ b if self.even else (a + b) % self.q

    def minus(self, a, b):
        return a ^ b if self.even else (a - b) % self.q

    def combine(self, a, x, b, y):
        return tuple(self.plus(self.table[a][u], self.table[b][v]) for u, v in zip(x, y))


def affine_quadrangle(q):
    """Points: all (x, y, z). Lines: those with a direction in the set of all (1, x, x^2), (0, 1, 0), (0, 0, 1)."""
    F = Field(q)
    oval = [(1, x, F.table[x][x]) for x in range(q)] + [(0, 1, 0), (0, 0, 1)]
    for a, b, c in combinations(oval, 3):
        m = lambda i, j: F.minus(F.table[b[i]][c[j]], F.table[b[j]][c[i]])
        det = F.plus(F.minus(F.table[a[0]][m(1, 2)], F.table[a[1]][m(0, 2)]), F.table[a[2]][m(0, 1)])
        need(det, "no three of the directions are dependent")
    space = [(x, y, z) for x in range(q) for y in range(q) for z in range(q)]
    index = {p: i for i, p in enumerate(space)}
    lines = []
    for d in oval:
        seen = set()
        for p in space:
            if p not in seen:
                line = [F.combine(1, p, c, d) for c in range(q)]
                seen.update(line)
                lines.append(frozenset(index[r] for r in line))
    return q - 1, q + 1, len(space), lines


def symplectic_quadrangle(q):
    """Points: those of the projective space with 4 coordinates. Lines: those on which x0 y1 - x1 y0 + x2 y3 - x3 y2 is always 0."""
    F = Field(q)
    T = F.table
    space = [(0,) * i + (1,) + rest for i in range(4) for rest in
             [tuple(k // q ** j % q for j in range(3 - i)) for k in range(q ** (3 - i))]]
    index = {p: i for i, p in enumerate(space)}
    inverse = {a: b for a in range(1, q) for b in range(1, q) if T[a][b] == 1}

    def form(x, y):
        return F.plus(F.minus(T[x[0]][y[1]], T[x[1]][y[0]]), F.minus(T[x[2]][y[3]], T[x[3]][y[2]]))

    def normal(x):
        c = inverse[next(a for a in x if a)]
        return tuple(T[c][a] for a in x)

    lines = set()
    for x, y in combinations(space, 2):
        if form(x, y) == 0:
            lines.add(frozenset([index[x]] + [index[normal(F.combine(a, x, 1, y))] for a in range(q)]))
    return q, q, len(space), sorted(lines, key=sorted)


def check_quadrangle(s, t, v, lines):
    """The axioms, and the equation (2) of the note, entry by entry."""
    need(v == (s + 1) * (s * t + 1) and len(lines) == (t + 1) * (s * t + 1), "numbers of points and lines")
    need(all(len(L) == s + 1 for L in lines), "s + 1 points on every line")
    through = [set() for _ in range(v)]
    for i, L in enumerate(lines):
        for p in L:
            through[p].add(i)
    need(all(len(a) == t + 1 for a in through), "t + 1 lines through every point")
    joined = [dict() for _ in range(v)]                                         # how many lines contain both points
    for L in lines:
        for p in L:
            for r in L:
                joined[p][r] = joined[p].get(r, 0) + 1
    need(all(joined[p][r] == 1 for p in range(v) for r in joined[p] if r != p), "at most one line through two points")
    for p in range(v):
        near = joined[p]
        for i, L in enumerate(lines):
            need(sum(near.get(r, 0) for r in L) == (s + t + 1 if i in through[p] else 1), "N N^T N = (s + t) N + J")
    return through, joined


# ------------------------------------------------------------------------------------------- 2. the negative part


def signs_of(M):
    """Symmetric elimination with fractions. Returns the number of steps if M is positive semidefinite, and None if not."""
    M = {i: {j: Fraction(a) for j, a in enumerate(row) if a} for i, row in enumerate(M)}
    steps = 0
    while M:
        k = next((i for i in M if M[i].get(i, 0) != 0), None)
        if k is None:
            return None if any(M.values()) else steps
        row = M.pop(k)
        pivot = row.pop(k)
        if pivot < 0:
            return None
        steps += 1
        for i, a in row.items():
            c, target = a / pivot, M[i]
            target.pop(k)
            for j, b in row.items():
                x = target.get(j, 0) - c * b
                if x:
                    target[j] = x
                else:
                    target.pop(j, None)
    return steps


def graph_of(s, t, v, lines, through, joined):
    """The adjacency matrix A, and the matrix C of the note, both multiplied by (s+t)(s+1)(t+1)."""
    n, unit = v + len(lines), (s + t) * (s + 1) * (t + 1)
    A, C = ([[0] * n for _ in range(n)] for _ in range(2))
    for p in range(v):
        for r in range(v):
            kind = "same" if p == r else "near" if r in joined[p] else "far"
            A[p][r] = unit * (kind == "near")
            C[p][r] = (t + 1) ** 2 * {"same": s * s, "near": -s, "far": 1}[kind]
        for i in through[p]:
            A[p][v + i] = A[v + i][p] = unit
    for i, L in enumerate(lines):
        for j, K in enumerate(lines):
            kind = "same" if i == j else "near" if L & K else "far"
            A[v + i][v + j] = unit * (kind == "near")
            C[v + i][v + j] = (s + 1) ** 2 * {"same": t * t, "near": -t, "far": 1}[kind]
    return A, C


def product_is_zero(B, C):
    columns = list(zip(*C))
    return all(sum(a * b for a, b in zip(row, column)) == 0 for row in B for column in columns)


def quadrangles():
    print("quadrangle                order   points  lines  vertices  degree   (s-2)(t-2)   A + C, by elimination")
    for name, make, q in (("all of (a) with q = 4", affine_quadrangle, 4), ("symplectic, q = 4", symplectic_quadrangle, 4),
                          ("symplectic, q = 2", symplectic_quadrangle, 2), ("symplectic, q = 3", symplectic_quadrangle, 3),
                          ("symplectic, q = 5", symplectic_quadrangle, 5), ("all of (a) with q = 8", affine_quadrangle, 8)):
        s, t, v, lines = make(q)
        through, joined = check_quadrangle(s, t, v, lines)
        text = "not computed"
        if q <= 4:
            A, C = graph_of(s, t, v, lines, through, joined)
            n = len(A)
            unit = (s + t) * (s + 1) * (t + 1)
            need({sum(row) for row in A} == {unit * (s + 1) * (t + 1)}, "the graph is regular of degree (s+1)(t+1)")
            B = [[a + c for a, c in zip(x, y)] for x, y in zip(A, C)]
            need(product_is_zero(B, C), "B C = 0")
            rank_C = signs_of(C)
            rank_B = signs_of(B)
            need(rank_C is not None, "C is positive semidefinite")
            good = (s - 2) * (t - 2) >= 3
            need((rank_B is not None) == good, "B is positive semidefinite if and only if (s-2)(t-2) is at least 3")
            text = "positive semidefinite, rank %d (C has rank %d)" % (rank_B, rank_C) if good else "a negative number occurs"
            if good:
                small_parts(s, t, v, A, B, unit)
        print("%-24s (%d,%2d)   %4d   %4d     %4d      %3d       %3d        %s"
              % (name, s, t, v, len(lines), v + len(lines), (s + 1) * (t + 1), (s - 2) * (t - 2), text))


# ------------------------------------------------------------------------------------------------- 3. more than two blocks



def three_blocks():
    """Two copies of the points and one copy of the lines for q = 7. The matrix A has 1200 rows. A row of a matrix is stored as
    one whole number: the entry in column j is multiplied by 2^(64 j)."""
    s, t, v, lines = symplectic_quadrangle(7)
    through, joined = check_quadrangle(s, t, v, lines)
    n = 3 * v
    neighbors = [[c * v + r for r in joined[p] if r != p] + [2 * v + i for i in through[p]] for c in (0, 1) for p in range(v)]
    for i, L in enumerate(lines):
        meeting = set().union(*(through[p] for p in L)) - {i}
        neighbors.append([2 * v + j for j in meeting] + [c * v + p for c in (0, 1) for p in L])

    def A_times(M):
        return [sum(M[j] for j in neighbors[i]) for i in range(n)]

    M = [1 << 64 * j for j in range(n)]
    for r in (6, 56):                                                           # M becomes (A - r) M
        M = [a - r * b for a, b in zip(A_times(M), M)]
    for b, c in ((-12, 8), (-112, 3008)):                                       # M becomes (A^2 + b A + c) M
        need(b < 0 < c <= b * b / 4, "both roots of x^2 + b x + c are positive")
        first = A_times(M)
        M = [x + b * y + c * z for x, y, z in zip(A_times(first), first, M)]
    need(not any(a + 8 * b for a, b in zip(A_times(M), M)), "all eigenvalues of A are positive except -8")
    # So C is 8 times the projection to the eigenvectors for -8, and M is this projection times the following number.
    number = (-8 - 6) * (-8 - 56) * (64 + 12 * 8 + 8) * (64 + 112 * 8 + 3008)
    shift = sum(1 << 64 * j + 63 for j in range(n))
    near = [set(a) for a in neighbors]
    for i in range(n):
        row = unpack("<%dQ" % n, (M[i] + shift).to_bytes(8 * n, "little"))
        for j in range(n):
            entry = 0 if i // v != j // v else 49 if i == j else -7 if j in near[i] else 1
            need(14 * 8 * (row[j] - 2 ** 63) == entry * number, "C has three blocks with the entries 49/14, -7/14 and 1/14")
    print("two copies of the points and one copy of the lines, symplectic, q = 7: 1200 vertices, C has three blocks")


# --------------------------------------------------------------------------------------------- 4. the proof of Theorem 3


def small_parts(s, t, v, A, B, unit):
    """For every vertex: k neighbors in the other part, d in its own part, e edges between the k neighbors."""
    n = len(A)
    part = lambda x: x < v
    for y in range(n):
        S = [x for x in range(n) if A[x][y] and part(x) != part(y)]
        d = sum(1 for x in range(n) if A[x][y] and part(x) == part(y))
        k, e = len(S), sum(1 for x, z in combinations(S, 2) if A[x][z])
        need(sum(B[x][z] for x in S for z in S) == 2 * e * unit, "the vector of the neighbors in the other part")
        need(k * k * unit <= 2 * e * B[y][y] and 4 * B[y][y] ** 2 <= d * unit ** 2, "the two inequalities")
        need(k >= 2 and d >= 5 and d * (k - 1) ** 2 >= 4 * k * k, "the conclusion for one vertex")


def fourteen():
    allowed = [(d, k) for d in range(1, 40) for k in range(1, 40) if k > 1 and d * (k - 1) ** 2 >= 4 * k * k]
    need(min(d for d, k in allowed) == 5 and min(k for d, k in allowed if d == 5) == 10, "d = 5 needs k at least 10")
    least = min(max(d + 1, k1) + max(d1 + 1, k) for d, k in allowed for d1, k1 in allowed)
    print("\nleast number of vertices that the inequalities of Theorem 3 allow: %d" % least)
    need(least == 14, "at least 14 vertices")


# ------------------------------------------------------------------------------------------------------ 5. small graphs


def parts_with_rounding(A):
    """B and C for a small matrix, by Jacobi rotations."""
    n = len(A)
    M = [[float(a) for a in row] for row in A]
    V = [[float(i == j) for j in range(n)] for i in range(n)]
    while max(abs(M[i][j]) for i, j in combinations(range(n), 2)) > 1e-13:
        for i, j in combinations(range(n), 2):
            if abs(M[i][j]) > 1e-15:
                h = (M[j][j] - M[i][i]) / (2 * M[i][j])
                r = (1 if h >= 0 else -1) / (abs(h) + (h * h + 1) ** 0.5)
                c = 1 / (r * r + 1) ** 0.5
                z = r * c
                for X in (M, V):
                    for row in X:
                        row[i], row[j] = c * row[i] - z * row[j], z * row[i] + c * row[j]
                M[i], M[j] = [c * a - z * b for a, b in zip(M[i], M[j])], [z * a + c * b for a, b in zip(M[i], M[j])]
    parts = []
    for sign in (1, -1):
        weight = [max(0.0, sign * M[i][i]) for i in range(n)]
        parts.append([[sum(w * V[i][k] * V[j][k] for k, w in enumerate(weight)) for j in range(n)] for i in range(n)])
    return parts


def is_connected(n, joined):
    seen, stack = {0}, [0]
    while stack:
        i = stack.pop()
        for j in range(n):
            if j not in seen and joined(i, j):
                seen.add(j)
                stack.append(j)
    return len(seen) == n


def graphs_up_to(limit):
    """One graph for every type with at most limit vertices, as sets of edges."""
    level = [frozenset()]
    for n in range(2, limit + 1):
        found = {}
        orders = list(permutations(range(n)))
        for g in level:
            for mask in range(1 << (n - 1)):
                h = g | {(i, n - 1) for i in range(n - 1) if mask >> i & 1}
                key = min(tuple(sorted((min(p[a], p[b]), max(p[a], p[b])) for a, b in h)) for p in orders)
                found[key] = h
        level = list(found.values())
        yield n, level


def test_graph(n, edges, both):
    A = [[int((min(i, j), max(i, j)) in edges) for j in range(n)] for i in range(n)]
    need(is_connected(n, lambda i, j: A[i][j]), "connected")
    B, C = parts_with_rounding(A)
    need(all(abs(B[i][j] - C[i][j] - A[i][j]) < 1e-9 for i in range(n) for j in range(n)), "A = B - C")
    need(is_connected(n, lambda i, j: abs(B[i][j]) > 1e-6), "B is irreducible")
    if both:
        need(is_connected(n, lambda i, j: abs(C[i][j]) > 1e-6), "C is irreducible for small graphs")
    need(all(abs(B[i][i] - C[i][i]) < 1e-9 and 2 * B[i][i] <= sum(A[i]) ** 0.5 + 1e-9 for i in range(n)), "the diagonal of B")


def small_graphs():
    counts = []
    for n, level in graphs_up_to(6):
        connected = [g for g in level if is_connected(n, lambda i, j: (min(i, j), max(i, j)) in g)]
        for g in connected:
            test_graph(n, g, True)
        counts.append(len(connected))
    print("connected graphs with 2, ..., 6 vertices: %s, B and C are irreducible for all of them" % counts)
    need(counts == [1, 2, 6, 21, 112], "the numbers of connected graphs")
    tested = 0
    while tested < 300:
        n, density = random.randint(7, 14), random.uniform(0.15, 0.9)
        g = {e for e in combinations(range(n), 2) if random.random() < density}
        if is_connected(n, lambda i, j: (min(i, j), max(i, j)) in g):
            test_graph(n, g, False)
            tested += 1
    print("random connected graphs with 7 to 14 vertices: %d, B is irreducible for all of them" % tested)


# -------------------------------------------------------------------------------------------------------- 6. weights


def weights():
    half = Fraction(1, 2)
    for w in (Fraction(1, 5), half, Fraction(3, 5)):
        A = [[0, 1, w, w], [1, 0, w, w], [w, w, 0, 1], [w, w, 1, 0]]
        C = [[half, -half, 0, 0], [-half, half, 0, 0], [0, 0, half, -half], [0, 0, -half, half]]
        B = [[a + c for a, c in zip(x, y)] for x, y in zip(A, C)]
        need(product_is_zero(B, C) and signs_of(C) == 2, "B C = 0")
        need((signs_of(B) is not None) == (w <= half), "B is positive semidefinite if and only if w is at most 1/2")
    print("weights with four vertices: C has two blocks for w = 1/5 and 1/2, but not for 3/5")


quadrangles()
three_blocks()
fourteen()
small_graphs()
weights()
print("\nCONFIRMED")
