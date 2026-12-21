# The three-wall Smith staircase works at every prime, not just two

Let q=p^a, n+m≤q, and H[i,j]=binom(q,i+j+1), indexed from zero. The [dyadic staircase](https://github.com/eliottcassidy2000/math/blob/1efb8adb365729b234e687d3a865ca00949e4154/research/gilbreath-three-wall-dyadic-smith-staircase-all-widths.md) extends unchanged to each prime p, with p-adic Smith exponents in [1,a]. For v<a put D=q/p^v, n=Db+h, m=Db'+h'. Then the number of exponents ≤v is min(n,m) when b≠b', and Db+max(0,h+h'−D) otherwise.

The modular induction of the dyadic paper works with p in place of 2. Indeed the nonzero slots modulo p^(v+1) have coefficient index divisible by D, because v_p binom(p^a,k)=a−v_p(k) for 0<k<q. The product expression (−1)^(k−1) (q/k)∏_(1≤j<k)(1−q/j) reduces, on k=DK, to the smaller binomial binom(p^v,K), up to the separable sign (−1)^((D−1)K): factors with D not dividing j are 1 mod p^(v+1). The resulting residue-paired smaller rectangles have combined width ≤p^v; summing their ranks gives the same Ferrers count. As before, to conclude induction we need a bound on the highest valuation, not just the truncated counts.

**Prime-independent square closeout.** For a leading square of side r, the known determinant product is
```
|det H|=∏_(j=0)^(r−1) (q+j)! j! / [(r+j)!(q−r+j)!].
```
At d=p^b, b≤a, its Legendre contribution is
```
Σ_(j=0)^(r−1) [2 floor(j/d)−floor((r+j)/d)−floor((j−r)/d)].
```
For b>a it is zero: all nonnegative factorial arguments are below p q. Write r=dB+h, 0≤h<d. Each summand is periodic in j with period d and has zero sum over a full period, since the two shifted floors contribute net zero. On the remaining j=0,...,h−1, the first shifted floor contributes +1 exactly for j≥d−h, and the second contributes −1 for all j<h. Thus the sum is h−max(0,2h−d)=min(h,d−h).

This equals r−C(a−b) in the claimed cumulative law at D=d. Summing over b=1,...,a yields exactly the valuation already accounted for by truncating the predicted Smith exponents at a. There is no remaining valuation, so all exponents are ≤a. This proves the square induction; the leading square of maximal possible size gives the same upper bound and full rank for every rectangle. The new closeout uses periodic shifted floors rather than a binary digit identity.

Consequently the integral ambiguity price over Z/p^L is measured in base-p digits, with the same formula Σ min(e_i,L) in full column rank or with (m−min(n,m))L free digits added in general. This is a formal p-adic wall-lift theorem, not a claim that odd-characteristic residues alone determine the true Gilbreath tape. Square audits at p=3,5,7,11 through a=2 agreed with exact modular elimination.
