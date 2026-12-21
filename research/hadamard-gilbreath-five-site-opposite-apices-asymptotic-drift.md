# Opposite five-site apices at one phase cost half the full-family exponent

This extends [Neményi's eleven exact finite minima](https://github.com/eliottcassidy2000/math/blob/4567dd82d5e9de39620bf0c0518c318f1c4a255b/research/nemenyi-gilbreath-five-site-collar-opposite-apex-minimum-drift.md) and [the whole-family primorial formula](https://github.com/eliottcassidy2000/math/blob/c3d9861463b6fb8eda0441300c39d06bfa6f9563/research/hadamard-gilbreath-five-site-apex-wheel-phase-and-forced-primes.md). For the adaptive five-site collar, let n be the padded width and let S(n) be the least drift at which **two opposite apex outputs share one starting wheel phase**. The outputs are in the unit affine model, with label 1 allowed at positions 2 mod 5 before the collar. For all n≥20 in this family, let Q0 be the odd primorial through floor(n/2), and QB through B=ceil(n/2)+10. Then

    Q0 ≤ S(n) ≤ (floor(n/2)+5) QB.

In particular S(n) is within a polynomial factor of the half-width primorial. By the prime number theorem, log S(n)=(1/2+o(1))n, versus (1+o(1))n when asking for the entire family. The same asymptotic therefore holds even if the two phases are allowed to differ.

## Proof

The lower bound is the compulsory-zero argument: at every active odd p≠5 not exceeding n/2, each residue has two sites a distance p apart, and at least one is not a middle site. Thus all p residues are banned. At an active 5, the first block's four compulsory zeros force the start phase and then all middles must be ones, so it cannot allow opposite apices. This forces Q0.

Choose one Lucas-visible selector j. Pick another selector i within distance 8 of (n−1)/2. This is possible because the five-spaced selector set has at least four sites at n≥20; a nearest site is at most 2.5 from the center (for the relevant widths) and its neighbor is at most 7.5 away. Choose the two label tapes with raised sets {i} and {i,j}. They differ precisely at j, so their literal apices are opposite.

Set s=QB t. Every odd p≤B sees at most two residue values. Suppose B<p≤n. If p divides s, the same argument applies. Otherwise choose half-phase h=−s i. The point i is in [n−p,p−1] by the distance choice, so it is the *unique* baseline index with its residue modulo p. It is raised in both tapes. The only way the union can refill this hole is if s(j−i)+1=0 modulo p. Since |j−i|<p, this bans exactly one t residue (QB is invertible at p). We can simply exclude that residue while choosing t.

For p=n+1 or n+2 if prime, preserve the baseline hole at index n by using h=−sn when active. The two raised sites can refill it only at s(i−n)+1=0 or s(j−n)+1=0; together these ban at most two t residues per prime. If p divides s, choose a different safe phase as usual. For all primes bigger than n+2, the union has at most n+2 offsets, so no obstruction. Parity is secured by an odd start.

It now suffices to choose t among 1,…,floor(n/2)+5: the interval has length smaller than any prime whose residue is being excluded, so each exclusion removes at most one t. There are at most floor(n/2)+4 exclusions (in fact at most the number of primes in (B,n] plus four). Some t survives. The local safe phases combine by CRT into one start phase for both tapes. Since B−floor(n/2)≤11, the primorial ratio QB/Q0 has at most six factors, each O(n); this gives the polynomial factor. No estimates on primes in short intervals are needed.

The simultaneous wheel gives a conditional prime construction via Dickson, with separate composite guards for the skipped sites of each desired window. It neither proves prime attainment at the asymptotic minimum nor bounds the prime-2 leading wall.
