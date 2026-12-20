# Reversing the Gilbreath slice gives a harmonic multiplicity law

For the fixed ancestry through 80,420,113, let F(u,v) be the even apex after appending two positive synthetic half-gaps. [Euclid's slice theorem](https://github.com/eliottcassidy2000/math/blob/3dcb83146b83aa9ba06a2467dd6b73eed45c9108/research/euclid-gilbreath-higher-apex-fiber-two-tick-window.md) counts final gaps v for each u and realizes each permissible height. Reverse the quantifiers and fix a height h≥2. For all sufficiently large v, the number of positive u with F(u,v)=h is exactly periodic. Its mean over all final half-gaps is the harmonic sum H_m, with m=2,346,260; on the compatible parity alone its mean is 2H_m. The incompatible parity contributes zero. This is a multiplicity law, not just existence at each height.

Let P_j be the prefix sums of the old right-ending diagonal B_j, and for j=1,…,m put A_j=sum_{i=0}^{2j-1}P_i and R_j=h+sum_{i≥2j, i even}B_i (sums stop at the final old charge). For u≥S+h+2, where S=2,345,738, [Littlewood's higher-height formula](https://github.com/eliottcassidy2000/math/blob/e084027cd6931aa776aea6393c8a4b989f651d3c/research/littlewood-gilbreath-even-apex-zero-bands-sharp-threshold.md#every-higher-apex-height-has-the-same-finite-multiplicity) gives, at each moving band, exactly the two endpoints
```
v = 2j u - A_j - R_j, or v = 2j u - A_j + R_j.
```
The one stationary endpoint is fixed and can be ignored for sufficiently large v. Every u below the regime threshold has a bounded fiber at fixed h, so those u likewise disappear for sufficiently large v. Taking v large also ensures that every integral solution of an endpoint equation lies in the sparse regime. Therefore the exact eventual number is
```
sum over j=1..m of
 (1[v ≡ -A_j-R_j (mod 2j)] + 1[v ≡ -A_j+R_j (mod 2j)]).
```
If two endpoint equations have the same congruence class they still produce different u, since their radii are positive. Distinct bands cannot give the same u at the same v, by the disjoint-band theorem. This justifies the sum with multiplicity. It is periodic with period dividing lcm(2,4,…,2m), and period averaging contributes 2/(2j)=1/j from the j-th band. The first band alone contributes exactly two witnesses for every sufficiently large v of the right parity. This proves that the harmonic factor reflects accumulating possible integer witnesses, not an ambiguity in the phase description. No primality or variable earlier ancestry is assumed.
