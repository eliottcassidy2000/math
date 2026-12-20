# Odd ties have a simpler joint ledger than scalar words

Let q≥3 be any odd integer base. For an odd centered carry word, record the two sums X,Y over its odd and even letter positions, numbering the first position one. The pairs from trace-zero words are exactly

    {(X,Y) ∈ Z² : X+Y ∈ d_q Z},
    d_q=24 if q≡2 mod3, and d_q=8 otherwise.

Thus the [joint scalar lattice](https://github.com/eliottcassidy2000/math/blob/a72586f3fe9cbfa9534b044d4a6401cd9499ecec/research/pascal-carry-two-ledger-exact-smith-lattice.md) has index 64 or 192, while the joint odd-tie lattice has index just 8 or 24. Its only surviving constraint is on the total; there is no additional restriction on where the centered sum sits by position parity.

## A single antidiagonal template removes the extra constraints

Write J=K(0), K(2u)=[[2u,q],[1,0]]. Any integer s is a sum of legal digits of absolute value at most (q−1)/2. Using shear blocks (u,0), then (0,v), build the even word with normalized matrix

    M_s = U(2s) L(−2s/q) = [[1−4s²/q,2s], [−2s/q,1]].

Its two position ledgers are (s,−s). Append one zero. The resulting odd matrix, up to scalar, is M_s J; its trace is 2s+q(−2s/q)=0. Consequently every integral antidiagonal pair is realized by an explicit legal odd tie. Prepending an even scalar word preserves both the trace-zero test and the positional parity of every subsequent digit.

Now take any X,Y with X+Y in d_q Z. Choose s≡X mod8, so the differences X−s,Y+s are both multiples of 8. If 3|q, the joint scalar theorem realizes this difference pair with no further condition. Otherwise its required mod-3 condition is

    X−q⁻¹Y−(1+q⁻¹)s ≡ 0 (mod3).

If q≡1 mod3, the coefficient of s is a unit, so CRT chooses s satisfying both constraints. If q≡2 mod3 the coefficient vanishes and the condition is precisely X+Y≡0 mod3, already assumed. In all cases the difference pair lies in the scalar lattice and can be prepended. Conversely the [odd-tie total congruence](https://github.com/eliottcassidy2000/math/blob/cf3e56cd851fde29b88b48b14e34190bbdaf3c4d/research/euler-pascal-all-odd-tied-sums-mod-24.md) gives necessity.

This uses the already proved scalar lattice; it does not give the shortest odd word with a specified pair or make a prime adjacency claim.
