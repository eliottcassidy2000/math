# Exact first aliases in every odd residue, not only the no-move residue

Use the [Takagi charge formula and its prequadratic monotonicity](https://github.com/eliottcassidy2000/math/commit/96e176891700e935e46f758fc726d27f77c3a322). Write C(V) for the B charge of the penultimate rail alone, V for its final half-defect, and K=k+1. Let s>=1 and 1<=a<2^s be odd. When a+2^s is in the candidate interval, the first excess at which a strictly larger history in this residue class becomes possible is
```
E_min = b+d + C(a) + (k-s)*2^s - 2*a.
```
If the larger value is outside all allowed candidate ranges, that alias is excluded. The assertion is an earliest admissible excess for the larger history, not that both histories attain the same pair of parents or the same raw chart at that excess.

Proof: for the prior dyadic distance terms dist(V,2^j Z) with j<=s, adding 2^s does nothing. The term j=s+1 changes from a to 2^s−a. Higher terms increase by 2^s, since both inputs lie below half the next period. With the linear term (K−J)(V−1), this gives C(a+2^s)−C(a)=(K−s−1)2^s−2a. The candidate interval is initial and strictly increasing in cost, so no larger representative is cheaper. Take the unique reflected penultimate word of a+2^s and all other rails plus to attain equality; A’s leaf budget fits and each penultimate charge is paid at least once in B. This is the same realizability condition as in the no-move case, and uses no prime-gap hypothesis.

The increment varies by four between consecutive odd residues. At mod 4, the 1→5 increment is 4k−10; the 3→7 increment is 4k−14 but starts at C(3)=2k−4, so its absolute entry is b+d+6k−18. This distinction between incremental and absolute budgets matters when the available residue already certifies a subtraction.
