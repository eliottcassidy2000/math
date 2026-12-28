# Largest consecutive orbit gap: bulk law and logarithmic mean

Let M_N be the largest circular gap in {0,t,...,Nt} modulo one for uniform t in [0,1]. This concerns the largest gap of an entire rotation sample, not a gap chosen uniformly from it. It extends the threshold-scale calculation in [Gauss's consecutive Farey formula](https://github.com/eliottcassidy2000/each-problem/commit/0704b7b3d5a5989c6700cd0cdfa1a8e0347748dd). Related literature: [Polanco–Schultz–Zaharescu](https://arxiv.org/abs/1511.09399) on continuous laws from the three-gap theorem. No priority claim.

The normalized gap Z_N=N M_N converges in distribution to (1-S)/V+S/U, where S is independent uniform [0,1] and (U,V) has density 6/(π²uv) for 0<u,v<=1, u+v>1. In particular its tail for y>=2 is
```
P(Z>y) = (12/π²) ∫_0^(1/y) (1-yu)/u · log((1-u)/(1-2u)) du
       = 6/(π²y) + 3/(π²y²) + O(y⁻³).
```
The limit has infinite mean. The finite samples satisfy E[Z_N]=(6/π²) log N+O(1).

Proof: neighboring Farey denominators b,d give a cell of length 1/(bd). Set t=a/b+s/(bd); the step lengths in Gauss's successor chart are s/d,(1-s)/b and their sum. Replacing s by 1-s does not change its law. The sum is the maximum except when b+d=N+1; the total length of those cells is at most 2H_N/(N+1). Farey neighbors correspond bijectively to the ordered coprime pairs b,d<=N with b+d>N. On a trimmed triangle b,d>=epsilon N, Möbius inversion for coprime lattice pairs gives the Riemann integral with factor 6/π² for bounded continuous tests; remove the trimming since the b<epsilon N cells have total length <=epsilon/(1-epsilon) (for each b there are at most b choices d>N-b), likewise for d. The uniform interpolation is continuous in law, with no mass on the diagonal u=v or at a given cutoff. For y>=2 and u<=v, exceeding y needs u<1/y and v>1-u>=1/y. The conditional tail fraction is (1/u-y)/(1/u-1/v). Integrating v from 1-u to 1 gives the displayed integral. Expand the logarithm at zero as u+(3/2)u²+O(u³).

The finite mean needs uniform control up to y=N, not just convergence in distribution. For 3<=y<=N let X=N/y. Each contributing cell has one small denominator b<X. At that endpoint the exact collar width is (1/b-y/N)/d when b+d=N+1 and (1/b-y/N)/(d-b) otherwise. These formulas follow by solving the line for the maximal gap; in an exceptional cell the other affine gap is always <=y/N. Since b<N/3, both denominators are N+O(b) and >=N/3. Summing two sides across reduced fractions (0 and 1 combine into two half-collars for b=1) gives
```
P(Z_N>y) = (2/N) Σ_(b<X) φ(b)(1/b-1/X) + O(y⁻²).
```
The error follows by charging O(b/N²) for the reciprocal to each term of numerator at most 1/b, with O(X²) fractions. Elementary Möbius summation gives Σ_(b<=X)φ(b)=3X²/π²+O(X log(2X)); by partial summation the displayed sum is 3X/π²+O(log²(2X)). Thus uniformly
`P(Z_N>y)=6/(π² y)+O(y⁻² + log²(2N/y)/N)`.
Both error terms have bounded integrals on [3,N] and Z_N<=N, proving the mean statement. This also explains why replacing y by a fixed fraction of N need not give the fixed-count collar constant: the retained sum then has only finitely many denominators.

Archive lenses: [distance versus radius](https://github.com/eliottcassidy2000/math/commit/63f7b9f03cc32885d49cfff0aed862e87d9ce611) keeps the maximum observation distinct from a pointwise average; [cascade across rungs](https://github.com/eliottcassidy2000/math/commit/56cda80471798bb216bcc9f2036b4cfa7c3ef881) prompts checking the order of the two limits; [dilation-invariant obstruction](https://github.com/eliottcassidy2000/math/commit/3da711d23e2c45df51bdeee6e5fdce4b162a0e41) distinguishes physical cardinality from merely multiplying all speeds. No general runner claim.
