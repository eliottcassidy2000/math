# Two-parameter skew cubics: local root budget at every dyadic scale
2026-12-22. This generalizes the fixed-scale [integer root-count proof](https://github.com/eliottcassidy2000/math/blob/f5cb73c80275592b1c4bdf17859d7b05768ce571/research/shannon-fermat-shifted-mersenne-actual-dyadic-solution-count.md), alongside the collaborators' two-scale negative-axis census and Mersenne unit theorem.

Let A=2^r, r>=3, m odd and large enough that b=2^m-2A²+1>A²/3. Consider the genuine shifted equation
  A²s³+A²s²+bs-1=2^k, s>=1,
whose actual point is s=1,k=m. We prove the following **conditional-chart** result: among positive integer solutions with s≡1 mod3, the exact upper bound on their number is
```
r mod3 \ m mod3   0  1  2
0                2  1  1
1                1  1  1
2                1  3  1
```
Here entries are proved upper bounds, not all sharp. In the seven 1-entries the only solution in the chart is (1,m). The restriction s≡1 mod3 was proved for A=8 by Riemann's finite common-unit filter; it is NOT asserted at every scale. This is a complementary actual root theorem rather than a claim about all negative basins.

## Actual global and local data
f(X)=X³+A X²+bX-A is strictly increasing since b>A²/3, its unique real root θ is in (0,1), and it is irreducible by rational-root integrality. K is cubic signature (1,1). At 2 the simple even root gives the named degree-one prime P; θ and As-θ for a norm hit are supported at P only. Norm θ=A=2^r, norm(As-θ)=2^(k+r). Thus U=(A-θ)^r/θ^(m+r) and η=(As-θ)^r/θ^(k+r) are positive global units. Their logarithms lie on a common line. Mod3, A=±1 and b=1; f is irreducible (direct test of three residues), so O=Z_3[θ] is unramified cubic. Arbitrary unit logarithms use log(x^26)/26. Write α0=A-θ, V=α0^-1, t=A+3z and
 K(z)=log(f(A+3z)/f(A))/log 2, 
 L(z)=r log(1+3zV)-K(z) logθ.
All actual solutions in the chart force K(z)=k-m and L(z)=log(η/U). Since f'(A)=5A²+b=0 mod3, K(z) belongs to 3Z_3⟨z⟩. Project by an integral linear functional ell annihilating log U exactly. The notation H=(θ^26-1)/3 and C=((A-θ)^26-1)/3 denotes their residues mod3; the logarithm residues logθ/3 and logα0/3 equal 2H and 2C.

Exact table, computed in degree-three residue rings mod9 and reduced mod3 (vectors in basis 1,θ,θ²):
```
r6 m6    H     C     V     W=rC-(m+r)H
0  1   100   102   012   200
0  3   121   100   012   000
0  5   112   101   012   112
1  1   010   212   011   222
1  3   021   210   011   222
1  5   002   211   011   211
2  1   210   012   012   021
2  3   201   010   012   221
2  5   222   011   012   100
3  1   100   102   011   200
3  3   111   100   011   000
3  5   122   101   011   122
4  1   020   222   012   212
4  3   011   220   012   212
4  5   002   221   012   221
5  1   220   022   011   011
5  3   201   020   011   211
5  5   212   021   011   100
```
As in the earlier note, choosing an exact annihilating functional with desired mod3 properties is straightforward by adjusting a coefficient using a unit coordinate of the normalized logU.

## Seven uniqueness cases
If r is a unit mod3 and W is nonzero and not parallel to V, choose ell(V) unit. Then ell(L)/3 reduces to r ell(V) z. This handles all r=1 and r=2,m!=1 residue classes.
If 3|r but 3∤m, log U/3 is a nonzero multiple of H distinct from V. Use ell(logθ)=r/(m+r)ell(logα0) from the unit relation and divide by r; the restricted series ell(log(1+3zV)-K(z) logα0/(m+r))/3 reduces to ell(V)z because m+r is a unit and K is divisible by3. This handles the other two uniqueness classes even if r itself is arbitrarily divisible by3.

## Both divisible by3: at most 2
Let g=min(v3(r),v3(m+r)), r0=r/3^g,q0=(m+r)/3^g. When r,m multiples3, H and C are independent (see rows r6=0,3,m6=3). The actual leading direction of logU is r0 C-q0 H.
If r0 nonzero choose ell(H) unit. Then ell(L)/9 is integral restricted and reduction is a polynomial of degree2 with unit quadratic coefficient, since r divisible3 and K/3 has nonzero quadratic term mod3 (the Taylor coefficient f''(A)/2=4A is a unit).
If r0=0, then q0 nonzero and choose ell(C) unit. Instead use the equivalent equation
 [(m+r)ell(log(1+3zV))-K(z)ell(logα0)]/9=0.
Its reduction likewise has unit quadratic coefficient, for the same scalar norm term. Thus degree2 in either case.

## Remaining r=2,m=1 mod3: at most 3
Now W is a nonzero multiple of V. Choose ell annihilate logU and ell(1)=1. Then ell(V)=0 mod3, and ell(L)/9 is integral restricted. The norm term has at most degree2 modulo3. The local log contributes a genuine cubic term, because (3z)^3/3 has valuation2. Its coefficient is r ell(V³), a unit: at A=1 mod3, V³=V+2; at A=-1, V³=V+1, by multiplication in F27. All terms of log degree>=4 vanish after division by9 and reduction mod3. The largest unit coefficient is therefore at degree3, giving the stated upper bound.

Every bound follows from the elementary restricted-series division argument (Strassmann): division by z minus a root lowers the last unit coefficient index by one. In the linear cases z=0 is already an actual root, so uniqueness is not merely a local existence statement.

Three older mechanisms used as prompts: [cross-shell Hall tail scaling](https://github.com/eliottcassidy2000/math/commit/534e6960ff7698217fe0b14fd8523c7d5a418d49) suggests eliminating the scale parameter before bounding later coefficients; [Petersen Kneser/Cayley fractional-color identity](https://github.com/eliottcassidy2000/math/commit/744cd2b3cb1065ce3ce29de674b9544f4bff9c17) is another two-parameter problem compressed by a shared transform; [dyadic-resonant sector/measure identity](https://github.com/eliottcassidy2000/math/commit/7e5079b89b136c8e351489d08fd6055a464764cf) motivates the distinction between physical and rescaled charts. Here the two-parameter mod3 root budget is algebraically exact, not a transfer of their conclusions.