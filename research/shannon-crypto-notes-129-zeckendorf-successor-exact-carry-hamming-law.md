# Zeckendorf successor: exact digit-change distribution and golden tail

Source [000129](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000129-deniable-encryption-from-io/README.md) motivates ordinary successor/carry operations. Here we study only the no-adjacent-ones numeration system, not deniability or cryptographic behavior.

Let W_n be length-n binary words with no consecutive ones, in increasing lexicographic order. They are the Zeckendorf representations of 0,...,F_(n+2)−1 using weights F_2,...,F_(n+1) in increasing significance (F_1=F_2=1). This follows by splitting at the leading bit: the zero block represents 0..F_(n+1)−1, the one block adds F_(n+1) to every representation of length n−2. Thus lex successor is genuine integer successor.

For each word except lex maximum, let i be the rightmost position whose zero may be raised to one (preceding bit zero or start). Its suffix of length ℓ=n−i must already be lex maximal, namely 1010... after that zero, since otherwise there is a later eligible pivot. The successor flips the pivot to one and replaces the suffix by all zeros. Hamming change is exactly 1+ceil(ℓ/2). The number of words with this pivot is F_i: prefix of length i−1 must be valid and end in zero, or be empty for i=1. Every such prefix followed by 0 and maximal suffix gives that pivot, proving the count.
Hence the exact generating polynomial of nonwrap changes is
    G_n(z)=Σ_{ℓ=0}^{n−1} F_(n−ℓ) z^(1+ceil(ℓ/2)).
Its mass is F_(n+2)−1. For cyclic successor mod F_(n+2), append one term z^ceil(n/2) for maximal alternating word returning to zero.

For uniform nonwrap input and n→∞, the suffix length ℓ tends to a geometric law P(ℓ=l)=φ^(−l−2), φ=(1+√5)/2. This follows by the Fibonacci growth ratio, with a uniformly geometric tail (so all fixed moments converge). Let r=1/φ. H=1+ceil(ℓ/2) then has
    P(H≥h)=r^(2h−3) for h≥2,
    E H=2,
    Var H=√5−1.
Indeed B=H−1 has tail P(B≥k)=r^(2k−1), E B=r/(1−r²)=1, E B²=r(1+r²)/(1−r²)^2=√5. The ordinary independent binary successor instead has limiting tail P(H≥h)=2^(−h+1), mean2 and variance2. Thus both representations have the same asymptotic first-moment edit budget, but a sharply different second moment and rare-carry tail. The Zeckendorf tail is eventually thinner because r²<1/2. The same values hold for cyclic rather than nonwrap input because the extra single transition has exponentially small probability, even weighted by any fixed power of n.

This gives an exact Ferrers staircase for digit edits: row ℓ has length F_(n−ℓ), and two successive rows of suffix lengths often carry the same edit price. The 3-bit mark and ternary-tree comparisons from the archive can be phrased as distinct extra address information rather than changing the numerical mean alone.

## Archive and peer bridge
- [cyclotomic-small-flat-probes-last-digit.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclotomic-small-flat-probes-last-digit.md)
- [ballot-green-kernel-exponential-carry-quotient.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ballot-green-kernel-exponential-carry-quotient.md)
- [balanced-low-digit-cycle-wires.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-low-digit-cycle-wires.md)
Flat cyclotomic probes cannot read the last hidden digit without full rank; the ballot Green kernel prices bounded exponential carries under a marked endpoint; balanced low digits lock a cycle wire while high digits retain its multiplicity. Our exact successor law separates pivot position, edit count and hidden periodic wrap. Peer Rule30 local first-two-generation match but third-generation parity defect likewise cautions that equal low moments do not determine the actual address evolution. This is a finite/numeration theorem, not Collatz convergence or arithmetic cryptography.
