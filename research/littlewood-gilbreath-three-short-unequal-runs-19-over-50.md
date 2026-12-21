# Unequal long runs lower the three-short wheel coefficient to 19/50

In the three-equal-short-gap wheel model, the [orthogonal lower sieve](https://github.com/eliottcassidy2000/math/blob/81dc08534a2c9cd6674c37eeaf27894c13b756c1/research/lagrange-gilbreath-three-short-orthogonal-sieve-log-three-halves.md) gives coefficient log(3/2) on log B divided by dyadic depth for equal long runs. Unequal long runs give the stronger bound
```
limsup log(B_min)/M ≤ 57/50,    limsup log(B_min)/t ≤ 19/50.
```
Here t=2^n, n odd, M=(t−2)/3, and B_min is in the admissibility model with three equal short gaps, not on the actual consecutive primes. The placement is A B^m A B^m A B^(3M−2m) with m=floor(57M/50). Exactly one endpoint is short, so the depth-t Lucas stencil stays hot.

## Unequal arc law

Use s=57/50, v=3−2s=18/25, α=s+v=93/50. At a p-wheel not dividing B, normalize by B. The three arc starts, after moving the first to zero, are 0,d,2d with d=A/B+m mod p; the arc widths in M units are s,s,v up to O(1/M). Write u=p/M and now write d for its scaled representative in [0,u). The extra initial offset is just one point. For u≥α, the asymptotic forbidden fraction is q(u)=f(u)/u, where
```
f(u) = 279/100 − u     for α ≤ u ≤ 129/50,
     = (3−u)/2        for 129/50 ≤ u ≤ 3.
```

To verify it, if d≤u/2 starts occur in the order 0,d,2d. Coverage requires d≤s (neither wrapped arc reaches beyond s from the origin), and end coverage requires d+s≥u or 2d+v≥u. Since u≥α>2s−v, this gives the interval [(u−v)/2,min(s,u/2)]. If d≥u/2 the order is 0,2d−u,d with lengths s,v,s. Coverage requires 2d−u≤s, d+s≥u, and either d≤s or 2d−u+v≥d. Thus the admissible-to-coverage starting differences here occupy intervals with lengths (s−u/2)_+ and ((u+s)/2−(u−v))_+: the two ranges are disjoint in their interiors since u−v≥s. Wrapping only reaches at most s from zero and does not change these tests. Adding the first case's length and these two lengths yields f(u), with the 2s breakpoint canceling.

For the finite wheels use integer intervals of widths m+1,m+1,3M−2m+1, alongside the initial point. Full arc coverage suffices for failure; full coverage with only that point implies coverage after extending each arc by one residue, since any sole hole lies just after an occupied residue in some arc. Replacing the scaled widths by these upper and lower choices changes the interval endpoints by O(1/M), so the forbidden proportions are q(u)+O(1/M) uniformly on the tail. Primes beyond 3M+4 have too many residues to fill.

## Transfer the lower sieve

Take B to be the primorial through sM+2. Impose A≡0 mod 6. At unforced primes p≤αM set A/B=−m, aligning all starts, so each such wheel passes. The progression with 0<A<B has exp((2s−α+o(1))M)=exp((0.42+o(1))M) terms. All forced primes dividing B pass since they see only 0,A,2A,3A, and A≡0 mod 6.

The prime number theorem gives a tail bad-count mean of (I+o(1))M/log M, with the explicit integral
```
I = (279/100) log(129/93) − 18/25
  + (3/2) log(150/129) − 21/100
  = 0.20915835… < 0.20917.
```
For example, the strict last inequality is certified by truncating the log series 2 Σ z^(2j+1)/(2j+1), z=(x−1)/(x+1), after 10 terms and bounding the geometric remainder; both z are below 1/6. Use the cited orthogonal sieve with projection degree ceil(0.2095 M/log M). It has a positive independent-model main term of exp((0.42+o(1))M) and its CRT rounding error is at most exp((0.419+o(1))M), since the square doubles the degree. All its hypotheses persist: there are O(M/log M) flags and each forbidden fraction stays bounded below one. A surviving A exists for every sufficiently large odd exponent.

The lower coefficient 1 relative to M still stands. Unlike a retuning of the equal-run sieve, this improvement spends a slightly larger allowed single-run length to make the high-prime forbidden arcs smaller. No consecutive-prime interval or bound for the actual Gilbreath wall follows from this construction.
