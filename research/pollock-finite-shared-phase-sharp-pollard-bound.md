# A finite safety threshold for a shared Pollock phase

The [Erdős #361 preprint, §2.2](https://arxiv.org/html/2612.28414v1) keeps a set and its reflection about the target, rather than just the size of its projection. Apply that idea to a finite analogue of the [shared Pollock torus](https://github.com/eliottcassidy2000/math/blob/f489f61aa84d0a6e22d33ea58791b13f7c438854/research/pollock-mixed-center-three-bank-sharp-measure-barrier.md). On a prime clock p>3, let B be the set of phases missed by every chart, with size b. The minimum possible number of ordered triples in B³ summing to zero is exactly
```
floor(max(0,3b−p)^2/4).
```
In particular a complement that avoids every bad triple has size at most floor((p+1)/3), and equality is possible among unconstrained subsets of the clock.

For the lower bound let f count ordered representations in B+B. [Pollard's theorem](https://doi.org/10.1112/jlms/s2-8.3.460) gives Σ min(f,t)≥t min(p,2b−t). Subtract the contribution outside −B, at most (p−b)t. When T=3b−p≥2, choose t=floor(T/2). Then t≤b and t≥2b−p (since b≤p), so the lower bound is t(T−t)=floor(T²/4). For T≤1 the claimed lower bound is zero.

For sharpness take B to be a translate of the interval of residues [0,b−1]. When T≤1 the integer triple-sum interval [0,3b−3] has length at most p−1, so some residue is absent, and translating B can make that residue zero since 3 is invertible. When T≥2 put h=floor((T−3)/2) and h'=ceil((T−3)/2). Choose the translation so that the ordinary triples are tested at integers h and h+p=3b−3−h'; no other representatives of the same residue lie in [0,3b−3]. Here −1≤h,h'≤b−1. The two endpoint counts are binom(h+2,2) and binom(h'+2,2), interpreting h=−1 as zero. Each comes from the three nonnegative parts of the distance from an endpoint, so these counts are exact. Their sum is floor(T²/4). For the empty set the formula is immediate.

The result prices a **prime-clock** certificate in the marked relation x+y+z=0. It does not replace the actual ternary root law by a uniform prime-clock model, and does not claim extremizing interval shapes are available to the physical Pollock charts.
