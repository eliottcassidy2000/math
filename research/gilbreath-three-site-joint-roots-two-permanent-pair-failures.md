# Three sites can hide exactly two bad pairs, and need three primes to do it

The [three-site two-prime example](https://github.com/eliottcassidy2000/math/blob/867238e9b18ff18316e651434f0f025205b2451e/research/gilbreath-three-site-joint-roots-permanent-pair-failure.md) hides one pair with a nonreal count polynomial behind a real-rooted joint count. On three sites the maximum is **two** hidden pairs, and **three** primes are necessary and sufficient at the marked cutoff. A literal chart attains this, with both pair obstructions and the joint factorization permanent under later clean primes beyond its span.

## Upper bounds

For single-site survivals x_i and joint pair survivals w_ij, a bad pair means 4w_ij>(x_i+x_j)² (negative discriminant for its count PGF). If all three pairs are bad, writing S=Σx_i and T=Σ_(i<j)w_ij gives 2T>(S²+Σx_i²)/2≥2S²/3. The joint variance is then above that of Binomial(3,S/3), impossible for a sum of three independent Bernoulli variables, even padded by zero parameters. This bound on the number of hidden pairs holds for any law, not just CRT.

For the two-prime lower bound, a bad pair must share a legal bucket at some prime: without sharing, each prime has joint survival at most the product of marginals, and the inequality survives products. A deterministic prime that clears a site leaves at most one potentially bad pair (a deterministic member cannot be in one). If it clears nothing, it can be replaced by an ineffective prime of two choices. Thus let the two primes have a,b≥2 choices.

If one prime has a triple bucket, clearing all three on its hit, the other prime must supply a pair bucket for a one-survivor term. Otherwise the count polynomial either has gaps in its positive-degree support with positive constant, or is impossible as a real-rooted polynomial on that support. More explicitly, when the second prime has no pair bucket the PGF has no z coefficient but positive constant and some higher coefficient. When the second prime has a pair bucket and optional third singleton v∈{0,1}, the coefficients of z,z²,z³ are respectively a−1, (a−1)v, (a−1)(b−1−v), up to the common normalization. If b−1−v>0 these violate the degree-three Newton inequality c₂²≥3c₁c₃. Otherwise b=2,v=1, and any pair across the two disjoint second-prime buckets has zero joint survival, leaving at most one bad pair.

If neither prime has a triple bucket, two bad pairs require two distinct pair buckets, one per prime, which necessarily share the middle site. Let u,v indicate the availability of the remaining singleton at each prime. The unnormalized count coefficients (constant through cubic) are
```
1, a+b−2+uv, u(b−1−v)+v(a−1−u), (a−1−u)(b−1−v).
```
If u=v=0 the middle coefficient vanishes. If u=1,v=0 and a≥3, the Newton inequality fails since b−1<3(a+b−2)(a−2); when a=2 the pair shared by the *other* prime has zero joint survival. The reflected case is symmetric. If u=v=1 with a,b≥3, put A=a−2 and B=b−2. The Newton inequality would require (A+B)²≥3(A+B+3)AB, impossible since AB≥A+B−1. With a=2 or b=2 the pair shared by the opposite prime again has zero joint survival. In each degenerate case, the third pair has no shared bucket and so cannot be bad. This exhausts two primes.

## Literal sharp chart and persistence

Take primes (5,7,11), site offsets (0,155,266), and protected offsets (4,19,109,159,174,249,314). The forbidden residues at each prime q are exactly 4 through q−1, so all three have four legal phases. The site bucket triples are (0,0,1), (0,1,0), (0,1,2), respectively. The integer survivor polynomial is
```
11 + 29z + 20z² + 4z³    (normalizer 64, discriminant 1264).
```
It has three distinct real roots. All three marginal survivals equal 27/64; the first site's two joint survivals are 12/64, and the other pair's is 8/64. The two bad pairs each have normalized survival ratio 4w/(x+y)²=256/243; the remaining pair has 512/729. In particular this example hides a two-edge path, not three pair failures.

Every prime q>314 is clean with a=q−7. The [clean-prime operator](https://github.com/eliottcassidy2000/math/blob/592417764730d9f68a13ad95f8375a0f3c44922b/research/gilbreath-collision-free-tail-exact-poisson-binomial-law.md) preserves full real-rootedness. On each pair the ratio is multiplied by 1−1/(q−8)². Even summing over *all* integers q≥315, the fractional loss is at most 1/307²+1/307, far too small to remove either ratio above one. The good ratio can only decrease. This is a literal CRT chart, not an actual consecutive-prime packet.
