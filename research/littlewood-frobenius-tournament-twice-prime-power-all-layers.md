# Twice a prime power: all rank increments occur for p at least five

Let the cyclic packet size be 2p^r, with p≥5 prime and r≥1. Tie exactly the antipodal pairs. Then the exact skew-rank spectrum over characteristic zero is
```
p^r−1 + sum of φ(p^j) over any subset of {1,…,r}.
```
This extends the [twice-prime classification](./littlewood-frobenius-tournament-twice-odd-prime-skew-ranks.md) and the [twice-prime-square result](./riemann-frobenius-tournament-twice-prime-square-skew-ranks.md). In particular it needs no assumption that the prime-power layers are independent a priori.

Split the row on C_2×C_(p^r) into the two complementary sparse skew rows u,v from the twice-prime proof. At each nonzero Fourier order p^j at least one of these rows survives: their sum is a full odd skew tournament row on C_(p^r), whose skew matrix has rank p^r−1 already by reduction mod 2. Each block contributes either all φ(p^j) modes or none, by rationality. This proves the upper list of possible ranks.

## Make one block full and give the other any chosen support

Put all nonzero entries of v in residues ±1 modulo p. Write its generating Laurent polynomial
```
v(X) = X V(X^p) − X^(−1) V(X^(−p)),
```
where V is a ternary word on C_(p^(r−1)). For j≥2, at a primitive p^j root X the terms in the two residue classes ±1 are linearly independent over Q(X^p). Thus v vanishes at order p^j iff V vanishes at order p^(j−1). At order p the test is just whether the coefficient sum of V is zero. It is enough to build a ternary V with any prescribed set of Fourier orders from 1,p,…,p^(r−1), including possibly the trivial order 1.

Use base-p digits from least to most significant. For a nontrivial target order p^s, a pure signed wavelet takes +1 and −1 on two residue classes having digits 1 and 2 respectively in position s, all earlier digits zero, and takes value zero elsewhere. It is periodic modulo p^s and averages to zero on every fiber of the reduction modulo p^(s−1). Hence it has exactly the target primitive order. Different values of s have disjoint supports, because their first nonzero digits occur at different addresses. If the trivial order is not requested, sum the required wavelets. The empty set uses V=0.

If only the trivial order is requested, take V=1. Otherwise let s be the smallest requested nontrivial order index. Start with the indicator that digit s is 1, with every other digit unrestricted. This has only trivial and primitive order p^s: its average on each earlier residue class is the same nonzero constant, but it is nonconstant and has period p^s. Add the pure wavelets for larger requested orders; all have digit s zero and so avoid the indicator. The result remains ternary and has precisely the prescribed spectrum.

Now fill all unused difference pairs with ±1 in u. Because p≥5, the residue pair ±2 is unused by v. On residue +2 take every entry +1 except one −1, and extend by skew symmetry to residue −2. The polynomial on residue +2 is the all-ones word minus twice a singleton. At each primitive order p^j with j≥2 its partial Fourier coefficient is nonzero since the all-ones contribution vanishes at order p^(j−1); the different residue classes are independent over Q(X^p). At order p the sums in each residue class form an odd skew word, with the +2 residue sum p^(r−1)−2 nonzero. A nonzero skew word of length p cannot vanish at a primitive p-th root. Thus u has full nonzero Fourier rank, independently of how we sign its other unused pairs.

This constructs every rank on the list. The residue-pair separation explains the p≥5 hypothesis; the 18-sheet exception at p=3 does not contradict it. The result concerns the cyclic tournament dictionary, not the descended lattice or Frobenius-equivariant repair.
