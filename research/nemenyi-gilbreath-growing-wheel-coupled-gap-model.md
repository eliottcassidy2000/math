# Gilbreath safety in one coherently coupled growing-wheel model

A [dependent geometric model on a fixed wheel](https://github.com/eliottcassidy2000/math/blob/4888db6095d9d76b88634ca073c2e101658fb8a0/research/nemenyi-gilbreath-fixed-wheel-dependent-random-model.md) preserves the named small-prime residue constraints. This extension allows the wheel to grow on **one infinite jointly defined tape**, rather than resampling an unrelated array at each size. Gap magnitudes are larger than in the Cramér model. No assertion about actual primes is made.

Let M_i≥3 be increasing odd squarefree moduli in the divisibility order. For each odd prime p and time i independently choose S_(i,p) uniformly among the nonzero mod-p residues. At step i pick the unique a_i^0 in [0,M_i−1] such that

    2(a_i^0+1) ≡ S_(i+1,p) − S_(i,p) (mod p), for every p|M_i.

Set a_i=a_i^0+M_i B_i with independent fair bits B_i. Thus every marked residue rail avoids zero throughout, and at every active prime consecutive steps use the *same* intermediate residue, not independently selected gap labels. These are coherent local residue labels; they do not claim a single actual prime starting position across all rails.

**Theorem.** The left diagonal of the absolute-difference array of a_i is almost surely eventually {0,1}-valued if
    M_n log(e n/M_n) log(2M_n) = o(n), with M_n≤n/2 eventually.
In particular M_n≤n/(log n)^(1+δ) for fixed δ>0 suffices. For a primorial wheel this allows a cutoff proportional to log n with any fixed proportionality constant smaller than one, by the prime number theorem.

## Two-sided innovation on the growing wheel

Given the entire hidden past through time i, the next state restricted to M_i is uniform on its φ(M_i) units. Hence a_i is uniform on two lifts of each of the φ(M_i) compatible gap classes. Given the entire hidden future from i+1 onward instead, the preceding hidden state is uniform on the same units, giving the same form of conditional law in the reverse direction. Conditioning just on past or future gaps is a mixture in either case. This argument uses the common state across all activated times; no independence of the gap labels is asserted.

Write r=ω(M_i) and J=∏_{p|M_i}(p−2). The compatible residue classes for a_i have exactly J oriented edges from one allowed class to the next around the mod-M_i circle: the state must be a unit and stay a unit when changed by 2, and CRT counts that pair. In the two lifted periods [0,2M_i−1] there are at least 2J−1 such adjacent pairs, losing at most the wrap at the top. The pairs form a disjoint union of paths. Choose a matching of at least (2J−1)/2 disjoint neighboring pairs; since J is integral, at least J pairs can in fact be matched. Every 2-separated set misses one of each. Thus its conditional probability is at most 1−J/(2φ(M_i)). If the distinct primes are ordered p_1<…<p_r, then p_j≥j+2, so
    J/φ(M_i)=∏_j (1−1/(p_j−1)) ≥ 1/(r+1) ≫ 1/log(2M_i).
The uniform escape bound therefore degrades at most logarithmically.

Now all first n labels are bounded by D=2M_n−1. The [two-sided tower estimate](https://github.com/eliottcassidy2000/math/blob/546f187ca6bf5abef094d5d178311d8295bf4e7a/research/nemenyi-gilbreath-dependent-mod-three-cramer-model.md), using the deterministic tower lemma of [Chase–Hunter–Tao](https://arxiv.org/html/2607.08712v1), gives a fault probability at most
    exp(O(M_n log(e n/M_n)) − c n/log(2M_n)).
It is summable under the displayed hypothesis, so Borel–Cantelli applies to the actual prefixes of this one tape. This handles growth of the joint residue restrictions, but not the logarithmic magnitude distribution of prime gaps or the exact first-successor condition from the prime-2 wall.
