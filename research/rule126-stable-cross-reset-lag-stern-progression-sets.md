# Rule 126 stable crossing lags are three-term progressions in a Stern set

Start Rule 126 from a single live cell. For a positive column X+k, with X a power of two and X≥8(k+1), use the stabilized lag offset s=lag−X of the [exact column-resolved crossing law](https://github.com/eliottcassidy2000/abstract-structures/blob/3d97ecfc4434b551e60cce30ed9ef11282c1b393/abstract-concepts/rule126-cross-reset-lag-stabilization-and-stern-center.md). Define the finite set

    S_k = { z : 0≤z≤k and z & floor((k−z)/2)=0 }.

Then the count at signed offset s equals the number of z for which z−s, z, z+s all lie in S_k. Thus the central Stern number is the set cardinality, but the side of the histogram reads its arithmetic progressions.

Two adjacent k give especially different spectra. For every m≥1:

- At k=2^m−1 only s=0 is possible, with multiplicity m+1.
- At k=2^m the central multiplicity is m+2. The noncentral offsets are exactly ±1, ±2, …, ±2^(m−1), with only powers of two in this list, and each has multiplicity one.

## Exact reduction

In the crossing law set z=k−i. The three mask locations, after removing the high X bit of the middle offset, are z, j, e, with e=2z−j and s=z−j. The stable mask at each location y is y & floor((k−y)/2)=0. If y>k, put b=ceil((y−k)/2). An AND with −b vanishes only when the set bits of y belong to the complement of −b, namely the finite mask b−1. That would imply y≤b−1<y. Equivalently use a power-of-two modulus larger than 2k for the bits, as in the source. Hence all three locations lie in [0,k]; conversely any three in S_k satisfying the stated progression equation give a valid crossing by the stable formula.

## Two exact families of S_k

Split z into even 2b and odd 2b+1 to obtain

    S_(2a)   = 2S_a ∪ {2b+1 : b∈S_(a−1), b≡a−1 mod 2},
    S_(2a+1) = 2S_a ∪ {2b+1 : b∈S_a,     b≡a   mod 2},

taking S_(-1) empty. Inducting from S_0={0} and S_1={0,1} gives

    S_(2^m−1) = {2^m−2^j : 0≤j≤m},
    S_(2^m)   = S_(2^m−1) ∪ {2^m}.

Indeed the first displayed set has a unique odd element, its maximum; the odd branch in each recurrence supplies just the terminal element required. After reflection, the first set is just distinct powers of two and the second appends zero. Three distinct positive powers of two cannot form a progression: the sum of two distinct powers is not a single power. With zero adjoined the only ascending nontrivial progressions are (0,2^j,2^(j+1)). This proves the two spectra.

Compared the exact original stable-mask triples at X=1024 with the progression counts for every k=0,…,127: all 128 full histograms agreed. This is a fixed public Rule 126 orbit result. It does not restrict the prime-gap arrays of Gilbreath or the Rule 30 center.
