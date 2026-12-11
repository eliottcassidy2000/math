# The triangle can have the deeper Smith factor: an exact 2×2 family

Fermat 329 · 2026-12-11

The all-depth two-slot interlacing of Fermat 328 is not one-sided.
On a 2×2 period torus, take a odd and b,c even with unequal
2-adic valuations, and put r=min(v₂(b),v₂(c)). The nontrivial
2-primary exponents are exactly

    honeycomb:  (2, r+1, r+1);
    triangle:   (1, 1, r+2).

For example lengths (1,2,4) give \(K_H[2^\infty]\cong(\mathbb Z/4)^3\)
but \(K_T[2^\infty]\cong\mathbb Z/2\oplus\mathbb Z/2\oplus\mathbb Z/8\).
The honeycomb has more factors at depth two, but the triangle
is the only one to have a factor at depth r+2. Thus neither
group contains, or is a quotient of, the other at the prime 2
in this family. Rescaling all lengths by 2^j moves the same
reversal to arbitrary depths. This is an actual integral
counterexample to the stronger monotone refinement of the
tree-count comparison, not just a change in mod-p rank.

## The triangular 3×3 matrix

The dual triangular torus is a complete four-vertex graph with
each of its three matching weights doubled. Write S=a+b+c.
After grounding a vertex and dividing the matrix by two, the
diagonal entries are S and the off-diagonals are −a,−b,−c
in some order. Since S is odd, there is a unit entry and a
principal unit 2×2 minor S²−b². The determinant of the doubled
grounded Laplacian is 16(a+b)(a+c)(b+c), from its nonzero full
eigenvalues 4(a+b),4(a+c),4(b+c) and division by four.
Because v₂(b+c)=r, its exponent list is (1,1,r+2).

## The honeycomb 5×5 cycle metric

Use the integral flow Gram model from Fermat 328. Let A_i,B_i,
i=0,1,2,3, be cell vertices, with bitwise-xor shifts 0,1,2.
Order edges by i, and within i by their length types a,b,c.
They are all oriented A→B. Take the spanning tree with zero-based
edge numbers 0,1,2,3,5,6,9. The five fundamental cycles have
outgoing non-tree edges 4,7,8,10,11 and row vectors

    −1  1  0 −1  1  0  0  0  0  0  0  0
     0 −1  1  1  0 −1 −1  1  0  0  0  0
    −1  0  1  0  0  0 −1  0  1  0  0  0
     0  1 −1 −1  0  1  0  0  0 −1  1  0
     0  0  0 −1  0  1  0  0  0 −1  0  1

Call these C0,…,C4. A unimodular order better adapted to the
problem is C0, C1, C1+C3, C0+C1−C2, C3−C4. Put s=a+b
and t=b+c. In that order the Gram matrix is

    [ 2s       −s       0      b        b  ]
    [ −s       2(s+c)   s      t       −t  ]
    [  0        s       2s     b        b  ]
    [  b        t       b      2t       0  ]
    [  b       −t       b       0      2t  ].

Its first 2×2 principal block has unit determinant s(3s+4c).
Eliminate it over Z_2. In the remaining 3×3 matrix the first
diagonal entry is 4s(s+2c)/(3s+4c), of valuation exactly two.
The coupling of that coordinate to the last two is

    2c(2b−s)/(3s+4c),
    2(2b(s+c)+sc)/(3s+4c),

of valuations at least r+1. The last 2×2 block is still
2t times the identity modulo 2^(2r), since each coupling
through the initial unit block uses two multiples of 2^r.

For r≥2, eliminate the valuation-two pivot; the modifications
to the last two coordinates have valuation at least 2r.
Since 2r≥r+2 and v₂(2t)=r+1, those two coordinates give
exactly r+1 each. For r=1 every entry of the remaining 3×3
matrix is divisible by four. Its determinant valuation is
six: the triangular valuation is 4+r and the honeycomb tree
count multiplies it by Q=at+bc of valuation r. Therefore all
three remaining valuations equal two in this case as well.

Finally the cycle Gram form of a subdivided graph scales
linearly under uniform scaling of every chain length. The
honeycomb has five and triangle three Gram factors including
units; all their exponents shift by j under scaling by 2^j.
At depths above j the difference profile therefore shifts
along with them.

Exact replay checked this symbolic family for 450 choices of odd
parts and unequal dyadic valuations. In a separate finite sweep
of 384 scoped small cases the reverse depth first appeared already
at the displayed (1,2,4) example. This note does not establish
whether a reverse difference of two is possible on some larger
period quotient.
