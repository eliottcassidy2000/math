# Exact independent Witt rail footprint modulo a prime square

This closes the [physical-length bracket](https://github.com/eliottcassidy2000/math/blob/748bece5ed2846b90341fb9da1e3388b85b34192/research/rh-witt-independent-rail-length-sharp-leading-budget.md) at the first nontrivial precision. Take M=p², J=p floor(D/p), q=floor((D+M)/(2M)). A tap is a positive multiple of p at most D, high if divisible by M. Modulo p² two taps conflict just when their sum is at most D and at least one is high. Minimize B, the sum of the largest degree on each nonempty rail.

Below D=M+p there are no conflicts, so B=J. From that cutoff on, let t be the largest low tap at or below D−qM. Compute t by rounding down to a multiple of p and, if divisible by M, subtracting p. Then
```
B = J + M q(q−1)/2 + t.
```

For the upper bound keep M,…,(q−1)M singleton, put low taps up to t on one rail, and put every remaining tap together. The last rail contains J and starts its high taps at qM. A low tap there exceeds D−qM, and the earliest pair of high taps would sum to (2q+1)M>D.

For the lower bound let C be the q-clique M,…,qM. The tap t conflicts with them all. If t≤qM, paying for J and all clique members except the one it might share with gives the claimed bound, since the largest member of C union {t} is qM. If t>qM then J=2qM+u and t=qM+u with 0<u<M. The extra high tap N=2qM and the named low remainder u conflict (sum J≤D). Also u conflicts with all of C.

If the J rail does not share with t, charge J and the clique C union {t}, saving at most qM. If it shares with t but not N, charge J plus C and N, saving at most qM; the extra cost N−qM=qM≥u supplies what is needed. If it shares with both t and N, charge J, C and u: these all use distinct rails. This exactly supplies the remainder u, and proves the formula even when the largest member of the first clique is not on its high side.

The same distinct-rail charges prove the minimum physical return length when each rail ending at j costs L(j−1), not Lj: from the cutoff on, the cost is L(B−q−1), attained by the same assignment. Below the cutoff use L max(J−1,0). Checked all D≤250 at primes 2,3,5,7,11 (1255 instances), with independent exhaustive set-partition minima through ten taps. This is an exact footprint of the named independent-tap model, not a statement about the global RH bound.
