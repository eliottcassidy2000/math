# The tetrahedral switch, the seven-point cubic shell, and the signed Collatz register

## Two different cube dissections

In the unit square the triangle (0,0),(1,0),(1/2,1) has area 1/2.
Its two flanking triangles are congruent to the halves obtained by
bisecting it through (1/2,0). The middle triangle is isosceles;
the exact equilateral version uses a rectangle of width 2 and height sqrt(3).
In the unit 3-cube the even-weight corners 000,011,101,110 form a
regular tetrahedron of volume 1/3. At each odd corner, take the simplex
with its three even neighbors. Each has volume 1/6, so there are four
halves by volume (not Euclidean copies of literal halves of the regular tetrahedron).
Its six edge midpoints are the six cube face centers.

For every d>=2, the cube is the parity polytope (convex hull of its even
vertices) together with the corner simplexes at the 2^(d-1) odd vertices.
Proof: retain the inequalities dist_1(x,v)>=1 for all odd corners v.
The discarded open corners are disjoint by the triangle inequality.
A vertex of the retained region with one tight new inequality lies in
the simplex section dist_1=1, whose vertices are even neighbors of v.
If two new inequalities are tight, their corners differ in exactly two
coordinates, and the intersection of their equality sets is the segment
between their two common even neighbors. The whole segment is retained.
With zero new tight inequalities only cube corners can be vertices.
Thus the parity core has volume 1-2^(d-1)/d!, including the degenerate
core in d=2. In d=4 its eight corners form a cross-polytope after recentering:
antipodal pairs give four orthogonal axes (nonopposite distinct corners
are at distance sqrt(2), so their centered inner product is zero).

The other dissection sorts all d coordinates, making d! equal continuous
simplex chambers. On the integer cube [1,x]^d, stable tie-breaking
forces a strict inequality at each descent of the sorting permutation.
A chamber with j descents consequently contains binom(x+d-1-j,d)
lattice points. In d=4 the 24 transitive orders split 1,11,11,1,
giving x^4=binom(x+3,4)+11 binom(x+2,4)+11 binom(x+1,4)+binom(x,4).
This is Worpitzky's identity, not a formula counting intransitive tournaments.

## The seven-point packet and four switches

The even-weight code in F_2^4 has dimension three. Its seven nonzero
words are six edge indicators of K4 and one all-ones word w=1111.
Adding w pairs opposite edges, exactly the three lines through w in
the Fano plane, or the three perfect matchings M1,M2,M3 of K4.
The same seven sites appear as the six edge midpoints of the inscribed
tetrahedron plus its center. Here the bijection is incidence-based;
the mod-2 code and real midpoint geometry are different realizations.

For an arbitrary labelled reference tournament, let a bit flip both
arcs of the corresponding matching. This realizes a free binary 3-cube
of eight boards. The four even flip words give a regular tetrahedron
in the flip cube. Flipping two matchings is exactly the cut switch
separating the two edges of the remaining matching; this gives the
balanced-switch Klein four group. It is not an assertion about all
Seidel switches. Exhausting the 16 orbits of size four gives:

- 12 orbits: two transitive boards and two strongly connected boards,
  with Hamiltonian path multiset {1,1,5,5};
- 2 orbits: all have a sink below a directed triangle (canonical mask 2); {3,3,3,3};
- 2 orbits: all have a source above a directed triangle (canonical mask 5); {3,3,3,3}.

Thus the four states are distinguishable as labelled boards, but never
give four unlabelled classes or four distinct Hamiltonian counts.

## The signed Collatz readout is the character tetrahedron

For positive x let T_e(x)=x/2 for even x and (3x+e)/2 for odd x,
where e=+1 or -1. Write a=x mod 2, b=T_-(x) mod 2, c=T_+(x) mod 2.
The identity T_+(x)-T_-(x)=a gives c=a+b in F_2. The four residues
0,1,2,3 modulo 4 give the four distinct even words 000,110,011,101.
Use these as matching-flip masks on the same reference board.
For N=2x+1, the corresponding three signs are Jacobi symbols
(-1/N), (2/N), (-2/N), by the quadratic reciprocity supplements.
Those are the three nontrivial characters of (Z/8Z)^x; multiplicativity
forces the product +1. This invokes the supplements, not the full
two-odd-prime reciprocity formula. Replacing x with x+4 leaves its board
unchanged but adds 2 or 6 to either image. Thus it toggles the high bit
of the next corner, and one extra input bit is both necessary and
sufficient for one successor corner. This is an exact obstruction to
a closed four-state deterministic quotient on the integers.

The four familiar nonzero cycles have distinct residue itineraries,
written modulo 4 under the shortcut convention:
T_+ at 1: 12; T_- at 1: 1; T_- at 5: 132; T_- at 17: 11132113002.
These are the four known cycles in this signed formulation, not a
classification of possible cycles. Mod-4 words do not by themselves
certify that an integer trajectory closes.

## Why the affine geometric center must be freed

In cube coordinates [-1,1]^3, write the six face centers as +/-e_i.
The three-pair-plus-singleton template is exactly samples of
F(z)=u+sum_i a_i z_i+sum_i (m_i-u)z_i^2 at +/-e_i and 0.
The samples are m_i +/- a_i and u, and all seven can be integers even
if means and offsets are half-integral. The previous mixed-center
construction uses these independent diagonal quadratic coefficients.
A genuinely affine readout forces m_1=m_2=m_3=u=m. With positive
summands, the affine version misses infinitely many targets in EVERY
family, as follows.

For f(x)=kx^3+b x^2+cx the total on this affine shell is
N=7 f(m)+(6km+2b)Q, Q=sum_i a_i^2. (All offsets are integers
when the singleton index m is an integer.)

- Shifted tetrahedral: 6N=m(7(m^2-1)+6Q). If N is prime and m>=N
  then f(m)>N for primes N>=5. Otherwise m divides 6. With m<=6
  and all indices at least 2, convexity lets us bound each reflected
  pair by f(2)+f(10)=166 and the center by f(6)=35. Thus every
  prime N>533 is missed.
- Octahedral: 3N=m(14m^2+7+12Q). For large prime N, m>=N is impossible
  and m divides 3. The maximum with m<=3 is
  3(O(1)+O(5))+O(3)=277, so every prime N>277 is missed.
- Dodecahedral: for m>=2 the total factors with divisor
  (3m-1)/gcd(2,3m-1) and a second factor >1, using
  f(m)=m(3m-1)(3m-2)/2. With m=1 the shell gives 7 alone.
- Icosahedral: (3m-1) divides 2(27N-28), from
  54f_A(m)-2(9-A)=(3m-1)(9A m^2-6A m+18-2A), with A=5.
  For 27N-28 prime, m=1 would give N=7 (not such a target) and
  every m>=2 requires 3m-1>=27N-28, giving m>=9N-9>N for N>=2.
  Since f_A(m)>=m, impossible. Dirichlet supplies infinitely many
  primes 26 mod 27, hence infinitely many of these targets.

This does not obstruct Pollock's conjectures or a common pair center
with an independent singleton. It rules out identifying the singleton
and pair centers via one affine height function, even if the function
is selected separately for every target.

References: quadratic supplements, https://www.maths.dur.ac.uk/users/jack.g.shotton/Teaching/number-theory/notes.html ;
signed cycles, https://mural.maynoothuniversity.ie/id/eprint/19476/1/Tristan%20Sterin%20thesis.pdf ;
Worpitzky, https://mathcs.pugetsound.edu/~mspivey/PowerSumsCombo.pdf.
