# Exact dyadic norm–product locus for inner Pollock fibers

Consider a²+b²+c²=N, abc=P over Z_2. This complements the [large-prime local classification](https://github.com/eliottcassidy2000/math/commit/96ca5ccd17dee8b0eb660d4006de9b42908cac79). The dyadic answer includes an infinite alternation of allowed and excluded depths on the all-odd singular disk, and a separate congruence test for an integral quartet.

## The complete raw Z₂ test

If P=0, the test is the sum-of-two-squares test: N=0 or the odd part of N is 1 mod 4. If N=P=0 only the zero solution occurs.

For P≠0, whenever 4|N all three entries would be even (count the odd squares mod 4). Require 8|P, divide (N,P) by (4,8), and repeat. If divisibility fails there is no solution. This terminates since P≠0. In the resulting primitive parameters use the following exhaustive cases:
* P odd: require v₂(N³−27P²) to be even and at least 6, or infinite.
* P even and exactly two odd entries (N≡2 mod 4): require N≡2+P² mod 8.
* P even and exactly one odd entry (N odd): put r=v₂(P). Require r≥2. For r=2 require N≡1 mod 8; for r=3 require N≡5 mod 8; for r≥4 either residue 1 or 5 mod 8 is allowed.

There are no other cases. For every soluble nonzero parameter pair there is a solution with genuinely distinct squares in Z_2 **except** on the all-odd normalized curve N³=27P², where all three squares agree. In particular distinct here does not mean distinct modulo 2.

## All-odd disk: an anisotropic binary quadratic at every scale

Every odd P has a unique odd cube root β∈Z_2 by Hensel. Divide every leg by β, leaving product one. Their squares x,y,z are in 1+8Z_2 and xyz=1. Conversely for any x,y∈1+8Z_2 one can take their odd square roots and define the third leg by reciprocal product. Write δ=N/β²−3. For any k≥3 put
```
x=1+2^k u, y=1+2^k v, z=(xy)^(-1).
```
Then (x+y+z−3)/2^(2k) is an integral analytic function with reduction
```
u²+uv+v²   (mod 2),
```
as follows by multiplying the two geometric inverse series. The same reduction controls its formal partial derivatives. If x,y are not both 1, take k=min(v₂(x−1),v₂(y−1)); at least one of u,v is odd. The displayed quadratic is nonzero on every nonzero vector over F₂, so v₂(δ)=2k. For the converse at any even valuation 2k≥6, choose u≡1, v≡0 mod 2; the v derivative is odd. Match any odd target δ/2^(2k) by Hensel, with u varying freely in the same residue class. If δ=0, the valuation argument forces x=y=z=1. Finally when P is odd, an even positive valuation of N³−27P² forces N odd, and on odd N
```
N³−27P²=P² δ(27+9δ+δ²)
```
has the same valuation as δ. This proves the intrinsic discriminant criterion including its degenerate boundary.

## Mixed parity and zero product

Fix the valuations s,t≥0 of the two legs other than an odd leg a. They sum to r=v₂(P). Choose b=2^s times any odd unit, and set c=P/(ab). As x=a² varies in 1+8Z_2 the norm is
```
x+b²+(P/b)²/x.
```
Always choose c even (t≥1), possible in the mixed cases. The derivative in x is odd; more explicitly, the difference at x=1+8u, divided by 8, has reduction u modulo 2. Thus any specified N in its residue class mod 8 is achieved by Hensel. Necessity follows by reading each even square modulo 8: it contributes 4 exactly at valuation 1, otherwise 0. For two odd legs this gives the listed residue; for one odd leg use s,t≥1. The possibility of varying a unit b gives infinitely many solutions in every successful mixed-parity case. In the nonzero all-odd deformation there is likewise a free parameter u. Repeated squares at fixed N,P≠0 are a finite set because a repeated square X satisfies X²(N−2X)=P² and the third square is then fixed. Thus actual distinctness can be imposed in all these nondegenerate cases.

For P=0 one leg is zero. In a sum of two squares, dividing out common powers of 2 reduces to either one odd (norm odd and 1 mod 4) or two odd (norm twice a unit 1 mod 4). Conversely for odd N≡1 mod4 take the even leg 0 or 2 according to N mod8 so the remaining square is 1 mod8; multiplying the norm by 2 is implemented by (a,b)↦(a+b,a−b). This proves the criterion. The nonzero conic admits infinitely many points from any one by rational rotations with small Z₂ parameter, so axes and equal-square points can be avoided. For N=0 anisotropy follows by the same primitive check.

## Add the actual quartet congruence

If the distinguished outlier is M, the four integrally reconstructed roots have the form
```
(−M ± a ± b ± c)/4,      with even sign parity.
```
All four are integral exactly if a,b,c have the same parity and a+b+c≡M mod4, by subtracting pairs of numerator expressions. Thus for M odd the raw all-odd test must be supplemented by P≡−M mod4: for three odd legs their sum is −abc modulo 4. For M even one must solve the raw problem with (N/4,P/8) after factoring 2 out of all three legs, and require N/4≡M/2 mod2 (sum equals sum of squares modulo 2). If the indicated division is not integral there is no integer quartet. These are conditions for a marked quartet in Z₂, not a global collision theorem.

## Exact all-odd torus replay

```python
q=1024
U=range(1,q,8)
D={(x+y+pow((x*y)%q,-1,q)-3)%q for x in U for y in U}
assert D=={0}|{d for d in range(1,q) if (d&-d) in (64,256)}
```
