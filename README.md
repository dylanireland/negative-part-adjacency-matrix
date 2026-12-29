# The negative part of the adjacency matrix of a connected graph can be reducible

By Dylan Ireland, December 2026. Not peer reviewed. Corrections are welcome: please open an issue.

The paper is on Hexagon: [hexagon:2612.10746](https://hexagonmath.org/2612.10746).

A graph can be written as a table A with one row and one column for every vertex. An entry is 1 if the two vertices are
joined by an edge, and 0 if they are not. There is exactly one way to write A = B - C with two symmetric tables B and C that
have no negative eigenvalues and whose product BC is 0. The positive eigenvalues of A are in B, and the negative ones are in C.

If the graph has two pieces without an edge between them, then B and C also have only zeros between the two pieces. Clive
Elphick and William Linz asked [1] about the other direction. If the graph is connected, can the vertices
still be divided into two groups, both not empty, such that B, or C, has only zeros between the groups?

The note in this repository, [paper.tex](paper.tex), gives the answers.

1. For B this never happens.
2. For C it can happen. There is an example with 160 vertices, and there are infinitely many others. There are also examples
   with more than two groups, as many as one likes.
3. It does not happen if the graph has fewer than 14 vertices. Between 14 and 159 vertices I do not know.

## A small example with weights

If the entries of A may also be 1/2, then four vertices are enough. Here is A = B - C:

      0    1   1/2  1/2       1/2  1/2  1/2  1/2       1/2 -1/2   0    0
      1    0   1/2  1/2   =   1/2  1/2  1/2  1/2   -  -1/2  1/2   0    0
     1/2  1/2   0    1        1/2  1/2  1/2  1/2        0    0   1/2 -1/2
     1/2  1/2   1    0        1/2  1/2  1/2  1/2        0    0  -1/2  1/2

The product BC is 0, because the four numbers in every column of C have the sum 0. In A there is no 0 between the first two
and the last two vertices, but in C there are only zeros. In a graph all entries of A are 0 or 1, and this makes it harder.

## The graph with 160 vertices

Let F be the field with four elements. There are 64 points: the triples (x, y, z) of elements of F. A line consists of the four
points p + c d for all c in F, where p is a point and d is one of the six directions (1, u, u^2) for u in F, (0, 1, 0) and
(0, 0, 1). This gives 96 lines. The vertices of the graph are the 64 points and the 96 lines. Two points are joined if they
are on a common line, two lines are joined if they have a common point, and a point is joined to every line that contains it.
So every vertex has 24 neighbors, and 384 of the 1920 edges join a point and a line. These are the entries of C:

|                 | the same | joined | not joined |
| --------------- | -------- | ------ | ---------- |
| two points      | 27/16    | -9/16  | 3/16       |
| two lines       | 25/12    | -5/12  | 1/12       |
| point and line  |          | 0      | 0          |

The points and the lines form a generalized quadrangle: if a point p is not on a line, then exactly one point of this line is
joined to p. The proof works for all generalized quadrangles that are not too small.

## Check it

    python3 verify.py
    python3 second_check.py

They need Python 3.8 or later and no other packages, and they take about one second and about ten seconds. The last line has
to be CONFIRMED. The first program knows only the definitions of B and C and of the graph with 160 vertices. It finds the
eigenvalues and computes B and C with fractions. The second program shares no code with the first one. It makes seven
quadrangles, tests the formula for C, and tests the inequalities behind the number 14. Both programs run on GitHub after every
change. That B is irreducible for every connected graph, and that there are infinitely many examples, rests on the proofs.

## Where the question comes from

The question comes from a conjecture on the sums of the squares of the positive and of the negative eigenvalues of a connected
graph [2]. A positive answer might have helped to prove it. The conjecture has been proved in another way in July 2026 [3]. A
public list of computer experiments [4] reports that for all connected graphs with at most 10 vertices both B and C are
irreducible.

How the work was made is stated in the Acknowledgments of the note.

## References

1. C. Elphick and W. Linz, [Symmetry and asymmetry between positive and negative square energies of
   graphs](https://arxiv.org/abs/2311.11530v3), Electronic Journal of Linear Algebra 40 (2024), 418-432. Question 5.
2. C. Elphick, M. Farber, F. Goldberg and P. Wocjan, [Conjectured bounds for the sum of squares of positive eigenvalues of a
   graph](https://doi.org/10.1016/j.disc.2016.01.021), Discrete Mathematics 339 (2016), 2215-2223.
3. Y. Liu, Q. Tang and S. Zhang, [The positive and negative square-energy conjecture](https://arxiv.org/abs/2607.18031),
   preprint, 2026.
4. vmoney12, [math-conjecture-hunts](https://github.com/vmoney12/math-conjecture-hunts), file TALLY-spectral.md, no. 94.

## License and citation

Programs: MIT License. Note and text: CC BY 4.0. See [LICENSE](LICENSE) and [LICENSE-TEXT.md](LICENSE-TEXT.md). To cite this
work, use [CITATION.cff](CITATION.cff) or the "Cite this repository" button on GitHub.
