# Put the logarithmic full-part gain on an already marked neighbor

The variable-seed Pell lift of [Shannon's even-threshold result](https://github.com/eliottcassidy2000/math/blob/d7e4dc40f66496636123f2cc0fb43304a488e376/research/erdos367-even-full-pell-log-gain-all-thresholds.md) can add local mass to an already full neighbor, rather than needing a fresh site. Combined with [the odd symmetric-endpoint construction](https://github.com/eliottcassidy2000/math/blob/eeb118aee5f67f99a20e2aafc6a462f12666f4c0/research/erdos367-odd-full-pell-three-site-power-and-four-site-log.md), this proves the following unconditional lower bounds for B_r, the product of the full prime powers of exponent at least r:
```
even r>=4: infinitely often B_r(n) B_r(n+1) >= c_r n^(r/(r-1)) log n;
odd  r>=3: infinitely often product of the three successive B_r
            >= c_r n^[1+(r+1)/r²] log n.
```
The odd exponent still trails r/(r-1) by 1/[r²(r-1)]. For r=2 a two-site logarithmic gain over power 2 is impossible by B_2(n)B_2(n+1)<=n(n+1), so the absence of an extra root in that case is substantive.

## Use a prime root from the residual factor

In the even case use the majority polynomial P in v=(x+1)/2 from Shannon's note, degree r-1 and endpoint orders r/2 at -1 and 1. In the odd case use the majority polynomial of degree r with endpoint orders (r+1)/2 as in the linked odd proof. Write a for the order at 1. Then
```
P(2v-1)-1 = (v-1)^a H(v),       H in Z[v],
```
where H is nonconstant in all the stated cases, H(0)!=0 because P(-1)=-1, and H(1)!=0 because the endpoint order is exact. Choose a prime p>max(r,3), not dividing H(0)H(1), that divides some value H(v_*). This uses only Schur's elementary observation on nonconstant polynomial values: for a finite forbidden prime set let M be their product and put v=H(0) M t. Then H(v)/H(0) is an integer congruent to one mod M, unbounded in absolute value as t grows. One of its prime divisors avoids the whole set.

It follows that v_* is neither 0 nor 1 mod p, and x_*=2v_*-1 is a simple root of P(x)-1 modulo p: the explicit majority derivative is a unit away from ±1 for p>r. In particular this prime is **not in either named Pell factor v or v-1**. In the even case P(x)^r-1 has the same simple root there. In the odd case take F=epsilon P of positive leading coefficient, epsilon=±1, N=F^r. Then N-epsilon is the already marked neighbor at this simple root. No cancellations with the endpoint factor occur.

## Retain full parts and lift the extra prime independently

Choose the Pell unit after selecting p,x_* exactly as in the cited variable-seed construction: put Delta=x_*²-1, let d be the norm-one order mod p, choose X in a nonstationary lift mod p² (the derivative of U_(d-1) at x_* is d/Delta), impose X=1 mod 8 and X=0 at odd primes dividing d, and put D=X²-1. Restrict the index to j=1 mod d and j=0 at the odd radical of D. These compatible phases keep v(v-1) squarefull and keep the root of the chosen neighbor mod p. In the progression j=j_0+dR u, increasing u by b p^(ell-1) adds a nonzero residue times b p^ell to x_j mod p^(ell+1), as the scalar part of the Pell product. Therefore the simple root lifts uniquely at each step. Least representatives give j=O_r(p^ell) and log N=O_r(j), while the chosen neighbor is divisible by p^ell. For ell>=r this contributes at least c_r log N to B_r of that neighbor.

Finally, in the even construction v^a(v-1)^a is an r-full divisor of N-1; in the odd construction v^a and (v-1)^a are separate r-full divisors of the two neighbors. In both cases p is coprime to the entire product v(v-1). Thus the lifted p^ell multiplies, rather than merely overlaps, the old lower divisor. The endpoint polynomial degrees and the earlier size estimates are unchanged. This is the precise reason the extra site can be removed. It keeps the same marked seed and the same full-part clock throughout, rather than combining different windows.

Neither an upper bound on #367 nor the exact odd exponent is concluded. The odd endpoint-degree obstruction remains that both named squares must have multiplicity at least ceil(r/2); a logarithmic refinement does not pay the missing power.
