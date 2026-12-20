# Greedy marks are stable under cubic mass slack

This complements [Euclid's cube-scale spacing for finite near-winners](https://github.com/eliottcassidy2000/abstract-structures/blob/03696dca0151820667cf0207a34104b89c839a85/abstract-concepts/gilbreath-crt-near-winners-cube-scale-exclusion.md). That result rules out pairs of marks; the following forces an individual named mark in every near-winner sharing a given cutoff prefix.

Fix a prefix of an exact maximizing bank through the roster cutoff Q or through any later stage on its greedy tail. Let S be the prefix mass and t its rational affine cap. If a finite winning bank agrees with the prefix and has mass greater than X*−t³/2048, it must contain the next greedy prime. Here X* is the exact supremum. The test is local to the named prefix: it does not select between different early prefixes. Starting inside one optimizing branch, apply it successively to lock all greedy marks up to the first cap t with t³≤2048δ, for a mass error δ.

## Proof

From [the cutoff entrance argument](https://github.com/eliottcassidy2000/math/blob/7ad54580b4fbc74096518fce51e1bb491226f129/research/gauss-gilbreath-crt-roster-no-entrance-branching.md), the first eligible weight a at the fixed prefix satisfies t−a≤3C t^(4/3) where C=8192. This continues to hold after any greedy step by the uncut two-prime cube bound. The one-slot upper cap after a, including the old mass, is B=S+a+r with r=(U−Va)/(V−Wa). The same two-slot completion supplies finite winners of mass arbitrarily close to at least B−10^16 t^(28/9). At the given Q this error is below t³/2048 (the constants are tiny relative to the explicit cutoff).

If a finite competitor omits a, let b be the largest eligible weight besides a, and use the relaxed slot limit b'=max(b,t/2). Distinct odd primes have shifted denominators separated by at least two, so when b≥t/2 we have a−b'≥2ab≥t²/2. When b<t/2 we instead have a−b'≥t/4≥t²/2. The maximum advantage of an omitted-a tail of mass M in [b',t] is bounded above by the score of the pair (b',M−b'): this is the usual pair transfer until a slot is saturated, using the negative pair coefficient. Since b'≥t/2, no third slot is needed. This argument does not assume the finite competitor itself has two marks near t.

At mass B−S the score of the relaxed a-first pair is zero. Moving to the b'-first pair at this same mass loses at least

    (a−b')(b'−r)/8 ≥ t³/64,

because r≤t−a≤t/4. The b'-pair score is affine in its second weight, with slope bounded in magnitude by 16. A winning competitor of total mass at least S+b' must therefore have mass at most B−t³/1024. If its total mass is below S+b', then B−(S+b')≥a−b'≥t²/2, so the same bound is automatic. Combining with the retaining-a lower estimate gives mass at most X*−t³/2048 for every omitted-a competitor.

When the next mark is forced, every intermediate unmarked position also agrees: any skipped prime before a and above the last fixed boundary has weight at least t, incompatible with positive exact score by the affine mass cap. The argument can therefore be repeated without separately reading the skipped sites.

The two resolution scales are distinct. Euclid's spacing exclusion uses a quadratic scale from replacing two selected weights; this prefix lock uses a cubic scale from the minimum gap between the first and second eligible weights. Neither implies prime adjacency.
