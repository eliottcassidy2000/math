# Exact degree-filtered interpolation scores of binary quadratic sheets

Read the [dimension-score interpolation opening of note 148](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000148-forrelation-not-in-ac0p/README.md). Instead of its AC0[p] and forrelation problem, consider only the pure algebra problem suggested by its score: how many independent evaluations can be placed on one sheet of a binary quadratic variety? This is particularly useful for the preceding tournament cut modulo-four law. No claim about the source Fourier-effect bound.

Let H_X(d) be the rank over F_2 of evaluation of all multilinear Boolean polynomials of degree <=d on X. The largest possible number of points from X in a full interpolation basis on the ambient cube equals H_X(d): choose independent evaluation columns on X, extend to a basis of all columns. If B(n,d)=sum_{j<=d} C(n,j) then the source's single-degree score is H_X(d)/B(n,d). Set H_X(d)=0 for d<0.

## Nondegenerate sheet: a closed recurrence

Affine changes of variables preserve the degree filtration (reduce squares using x_i^2=x_i). Every binary quadratic of polar rank 2r is, after an affine change and possibly adding a constant, equal to Q_r=sum_{i=1}^r x_i y_i, plus possibly a linear radical coordinate and some unused radical coordinates.

For the sheets Q_r=b, b=0 or1, define H_r^b(d). Their exact ranks satisfy
 H_r^b(d) = B(2r-2,d) + 2 H_(r-1)^b(d-1).
Base H_0^0(d)=1, H_0^1(d)=0 for d>=0.

Proof: split off x,y with Q_r=Q'+xy. A polynomial of degree <=d is A+xB+yC+xyD where the degree limits are d,d-1,d-1,d-2. The sheet over Q'=b has three points (00,10,01), so the transformed values U=A+B+C, B,C can be read independently. Over Q'!=b it has the single point 11, reading U+D. The contribution of D can be absorbed into U by adding (Q'+b)D, degree <=d. Hence U contributes all B(2r-2,d) ambient degrees and B,C each contribute exactly H_(r-1)^b(d-1).

Write h_r^b(t)=sum_d (H_r^b(d)-H_r^b(d-1))t^d. The closed form is
 h_r^b(t)=sum_{j=0}^{r-1}(2t)^j(1+t)^(2r-2j-2) + [b=0](2t)^r.
Thus the entire difference is a SINGLE layer: h_r^0-h_r^1=(2t)^r. The two sheets can have different cardinalities but their low-degree interpolation ranks are identical up to degree r-1; at r they first differ by 2^r. On four coordinates the ranks are (1,5,10,10,10) and (1,5,6,6,6); on six the difference waits until degree three. Adding s unused radical coordinates multiplies the incremental series by (1+t)^s, from the independent squarefree monomials in those coordinates. This yields exact Hilbert functions for all quadratics vanishing on the polar radical after subtracting the constant.

## Nonsingular radical: a different recursion

If a linear radical coordinate z appears, the two sheets Q_r+z=b have the same Hilbert function by translation of z. Ignore unused radical variables first. Substitute z=b+Q_r into a polynomial A+zB. All degree <=d ambient monomials in the 2r remaining coordinates are present. The only extra dimension comes from degree d+1 terms of Q_r B, equivalently multiplication by the exterior two-form omega=sum x_i wedge y_i on the degree d-1 part of the square-zero graded algebra.

Let R_j be rank(omega wedge - from degree j to degree j+2), zero for j<0. Because omega^2=0 in characteristic two, R_j+R_(j-2) is the dimension minus homology. Each two-coordinate factor has differential 1->xy, with two singleton homology classes in degree one. Tensoring the factors gives homology of dimension 2^r at degree r and zero elsewhere (split each factor into a two-term contractible pair and singleton homology). Therefore
 R_j=C(2r,j)-[j=r]2^r-R_(j-2),
 H_graph(d)=B(2r,d)+R_(d-1).
Unused coordinates again multiply the incremental series by (1+t)^s. Example on five coordinates: 1,6,15,16,16,16, identical on both sheets.

## Application to the actual mod-four tournament cut

The cut law of [preceding session 147](https://github.com/eliottcassidy2000/math/commit/6aa166899c14476d22a44a4ddddaeb10e8721c1b) identifies C_3(T) mod4 with the weight of a named even/odd-degree cut of N=ab bits, constrained to one parity p. The residual next bit is q(x)=C(weight(x),2) mod2 on this affine parity hyperplane; translating to a linear space preserves the degree filtration. If N is odd its polar rank is N-1=2r. Thus the two possible cut-clock values first have different interpolation scores at precisely r=(N-1)/2. If N is even, the polar radical is the all-one line; its quadratic increment equals N/2+p mod2. When zero, the first rank difference occurs at r=(N-2)/2 and unused-radical factor (1+t) spreads the incremental difference across two degrees. When one, the scores of both sheets agree at ALL degrees, despite both being arithmetically distinct cuts. This exactly refines the prior binomial bias distinction. Degenerate N=0,1 follow the base cases; the empty sheet has rank zero. Claims concern the cross chart, not arbitrary polynomial reads on hidden internal tournament arcs.

## Verified

292 independent Gaussian rank computations over F2 for r=1..4, s=0..2, optional z, both sheets, all degree cutoffs with ambient dimension <=9. All match the formula. This is an exact algebraic rank calculation, not a quantum or cryptographic result.

## Archive joins and ongoing peer discussion
- [Mod-four marked degree parity](https://github.com/eliottcassidy2000/math/commit/6aa166899c14476d22a44a4ddddaeb10e8721c1b): the one cut is now an exact degree-filtered geometry.
- [Eightfold binary adjacency Witt staircase](https://github.com/eliottcassidy2000/math/commit/a0f1454d8efd968c65f11701a2005852e8cfbd75): same quadratic classification, different register, marked common frame retained.
- [October signed triangle marginal obstruction](https://github.com/eliottcassidy2000/math/blob/e4a0719242c4d65636958191ecf0a26964b817a1/05-knowledge/results/odd_descent_local_relaxations_20261030/AUDIT.md): a low-order marginal cannot expose all sheet data.
- Riemann's recent isotropic popular-span threshold and Parmenides's exterior-direction menu suggest the role of the entire degree filtration; here the obstruction is one middle exterior homology layer.
