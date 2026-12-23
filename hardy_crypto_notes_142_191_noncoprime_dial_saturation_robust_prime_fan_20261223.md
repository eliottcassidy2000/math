# Noncoprime dial saturation and robust prime-fan certificates (crypto-notes 142/191)

2026-12-23. Read the mathematical proof mechanisms of [000142](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000142-four-sphere-recognition-undecidable) §§2.1–2.3, 3.1–3.3, 7.1–7.2 and [000191](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000191-matrix-mortality-undecidable) §§1, 2.1–2.5, 5.3. Both are general mathematics; this is not a cryptanalytic project. Full paper and Lean source execution are not asserted. Source 142 constructs a topological word-problem reduction using coprime twist-spun trefoil dials and a cancellable switch. Source 191's four-prime fan prevents cancellation of rational marks from four ordered phases. We prove exact additive generalizations and clarify what they cannot encode.

## 1. All noncoprime dials, exact saturated image
Let periods n_1,...,n_r>=1, L=lcm(n_i), and put V=direct sum Z^{n_i}. The common one-tick shift σ advances each circular coordinate. Write b=sum_i e_(i,0); the map from signed tick multiplicities z_k, 0<=k<L, to dial marks is
  A z=sum_k z_k σ^k b.
Let D=gcd/lcm inclusion-exclusion rank:
  D=sum_(nonempty I subset [r]) (-1)^(|I|+1) gcd(n_i : i in I).
Then A has rank D over EVERY field; its integral nonzero Smith factors are all 1. Moreover the first D successive ticks are a Z-basis of its image. A tuple (v_i) of signed integer dial vectors lies in the image iff for EVERY pair i,j their residue sums agree after projection onto gcd(n_i,n_j) sites. This is a complete additive compatibility test even when the periods are not coprime.

Proof: identify dial i with Z[X]/(X^(n_i)-1), the global tick vector with Z[X]/(X^L-1). Then A is simultaneous reduction. Over any field K, the kernel consists of multiples of the monic lcm P=max polynomial lcm of all X^(n_i)-1, and its rank is deg P. Polynomial gcd(X^a-1,X^b-1)=X^gcd(a,b)-1 over every field including positive characteristic, by the Euclidean algorithm. Inclusion-exclusion of prime-factor exponent minima gives deg P=D independently of characteristic (multiplicities are retained). Constant rank over all F_p forces every nonzero integer Smith factor to be 1. Over Q, the generalized CRT in the PID Q[X] says that pairwise agreement modulo polynomial gcd is precisely the image. For integral tuples with these agreements, rational membership and saturation imply integral membership. Finally the integer lcm is the product of monic cyclotomic factors Φ_e for e dividing at least one period; it is monic of degree D and vanishes on A. Therefore all columns after the first D are integer combinations of these first D, which are independent over Q. This gives an exact compiler of arbitrary signed compatible dial data by **D consecutive ticks, not L**.

Restrict tick coefficients to total zero (span of differences σ^k b-b): the image is exactly the compatible tuples with each dial's total zero, rank D-1, again saturated. For coprime periods the only compatibility is the common total, recovering the additive analogue of independent named dial control. For noncoprime periods the gcd projections are the surviving compatibility registers.
Examples (periods; rank, difference rank, cokernel free rank):
  (3,5): 7,6,1
  (3,7,15): 21,20,4
  (6,10,15): 22,21,9
  (27,125): 151,150,1
  (4,8,64): 64,63,12
The 27/125 case has L=3375 but requires only 151 successive signed tick columns. The Collatz 3,7,15 table sizes retain a genuine extra shared 3-coordinate. These are arithmetic identities of the additive dial model, not proofs about those dynamical systems.

### Positive obstruction, sharp signed repair
For periods 6=2*3, 10=2*5, 15=3*5, use CRT to regard each dial as a two-way marginal of three coordinates of sizes 2,3,5. Restrict each coordinate to levels 0 and 1. Prescribe every pair marginal placing one unit on (0,1) and one on (1,0), zero otherwise. Pairwise gcd projections agree exactly, so a signed integer lift exists by the theorem. But NO nonnegative lift exists: any positive triple would have to make all three binary coordinate pairs different. A signed lift with three +1 entries at 011,101,110 and one -1 at 111 realizes every prescribed pair marginal. Total negative mass one is minimal (zero impossible), so this is a concrete distinction between a saturated integral response span and an actual positive word. It mirrors the repository's positive compiler versus signed comparison distinction.

The original paper's dial group Γ(n) is nonabelian. Its actual abelianization has a different period-six register: the relation a_(i+2)=a_(i+1)-a_i gives M=[[0,1],[-1,1]], M^3=-I and M^6=I. The abelianization is Z^2/(M^n-I)Z^2. Its types for n mod6 =0,1,2,3,4,5 are Z^2, 0, Z/3, (Z/2)^2, Z/3, 0 respectively. This explains why prime dials >=7 are invisible to abelianization. Our free additive clock theorem does not establish the noncommutative surgery reduction for noncoprime periods.

## 2. Robust valuation fan: exact r+2E+F tariff
Generalize note 191 Lemma 5.4. Let f have finite support in Z^2 with integer marks c_y. Choose k distinct increasing integer slopes s_j and distinct primes p_j, and put α=prod p_j, β=prod p_j^s_j. Assume each nonzero mark is a unit at all the p_j; in the source this follows from a bound on its magnitude. Suppose the nonzero support is a union of at most r chains, each totally ordered in the same strict order by all forms h_j(x,y)=x+s_j y. Consider the scalar exact rational mark sum
  S=sum_y c_y α^(-x) β^(-y).
For each j retain the true named maximum H_j=max h_j on the support and read the normalized residue
  Z_j = p_j^H_j S mod p_j.
This is well-defined in the p_j-local ring; the normalization uses the support geometry.

A unique site at the largest h_j contributes a nonzero unit to Z_j and all others vanish. Every maximum is among the at most r chain leaders. As a function of real slope, the upper envelope of r distinct affine lines has at most r-1 breakpoints. A tie between distinct sites is necessarily a breakpoint. Thus at most r-1 of the named prime directions can tie, and at least k-r+1 residues are nonzero. In particular S cannot vanish for k>=r. For the zero-vs-marked-nonzero test with E wrong bits/residues and F announced erasures, the zero report is separated from every nonzero report by distance at least k-r+1, so k>=r+2E+F suffices. The reads are of the specifically normalized residues, not arbitrary bare rational residues with unknown support maxima.

This is sharp for the normalized-residue bank with unrestricted unit marks. For distinct integer slopes s_1<... choose r sites with ordinates i=0,...,r-1 and abscissae x_i=-sum_(j=1)^i s_j. Their upper envelope has ties at exactly the first r-1 specified slopes. At each tied prime assign the two leading coefficients nonzero residues that cancel the normalized unit terms; at all other primes assign any units. Apply the ordinary CRT separately to each integer mark coefficient. Hence the normalized vector has exactly k-r+1 nonzero coordinates for k>=r-1. For k=r-1 it can be all zero although the rational sum is nonzero (if necessary add the product of all primes to one coefficient, preserving every read). More generally for k<r one can use k+1 sites instead, still within the r bound. This proves optimality for this observation model, not for a fixed bounded coefficient alphabet. The proof literally keeps signed marks, unlike a mere count of support sites.

The 2D fan is a geometric two-axis/three-axis dictionary: valuation exponents determine a staircase of support leaders, and each prime direction reads a different supporting line. Four phases and four primes were enough in 191, just one beyond the maximum number of upper-envelope ties. The r+2E+F reserve is the robust extension, parallel to our Gilbreath span-cut tariff.

## 3. Mortality and the actual signed Collatz parity guard
Note 191 §2.1 supplies a direct, separate reduction. For any odd positive a, odd c and positive integer start n, take affine shortcuts x/2 and (ax+c)/2 and rank-one R=(n,1)^T (1,-t) for target integer t. A wrong parity move immediately gives a rational with negative 2-adic valuation; either subsequent affine move lowers that valuation by one (a is odd, c integer). It cannot reach an integer again. Mortality of the set of two invertible matrices plus R is exactly reachability of t along the correctly selected shortcut orbit: any zero product must contain R W R for an invertible word W that carries the image line (n,1) to the kernel line (t,1). A shortest zero word has length the first hitting time plus two, since the two rank-one endpoints suffice. This applies to signed shortcuts c=+1 and -1 on integer orbits. The source's unrestricted finite-semigroup undecidability does not imply anything about decidability or convergence of these two-generator Collatz instances.

## Replay
Integral Smith forms checked for 318 tuples of 2 to 4 periods from 2..8 with lcm<=400:
```python
from itertools import combinations,combinations_with_replacement
from math import lcm,gcd
from functools import reduce
from sympy import Matrix,ZZ
from sympy.matrices.normalforms import smith_normal_form
for d in (2,3,4):
 for ns in combinations_with_replacement(range(2,9),d):
  L=lcm(*ns)
  if L>400: continue
  A=Matrix([[int(k%n==j) for k in range(L)] for n in ns for j in range(n)])
  T=smith_normal_form(A,domain=ZZ)
  vals=[abs(int(T[i,i])) for i in range(min(T.rows,T.cols)) if T[i,i]]
  rank=sum((-1)**(len(J)+1)*reduce(gcd,J) for s in range(1,d+1) for J in combinations(ns,s))
  assert len(vals)==rank and set(vals)=={1}
```
The Γ(n) 2x2 recurrence Smith forms were checked through n=12. The valuation fan sharpness was checked in 63 exact cases r=2..8, k=r-1..12, using the first k odd primes and CRT unit coefficients at the displayed upper-envelope sites. Each case had exactly k-r+1 nonzero normalized residues.

## Three precise archive connections
- f7ff82c6, robust CRT gluing under missing labels; 859e4860, positive CRT cut criterion: the new shared-dial lattice has exact pairwise compatibility and saturation, but positive realizability breaks on a 3-cycle of marginals. This is a precise higher-order obstruction.
- 26281e24, odd-axis parity for noncoprime ghost marks and dyadic twist: shared gcd layers are the correct retained register, and passing to all fields does NOT erase the integer lattice, because its Smith forms are all 1.
- b5fa382e, full unmarked saturation versus ternary clone blindness: a full additive span need not resolve named positive behavior. The Γ(n) abelianization itself loses all prime-period >=7 information, whereas the noncommutative dials retain it.
These sources are independent of the new notes. Continue to price actual named support, marked torsion and positive realizability separately in absolute-shtuka and Collatz work; the general topology and matrix undecidability source theorems are not being claimed as a solution of the corresponding open research goals.
