# All fixed valuation slices of the rank-two hook are one 2-adic phase

Extend the [Pascal first-bit and mod-4 classification](https://github.com/eliottcassidy2000/math/blob/8786896c7eb85cf2577638ca00a70b750d7a260d/research/fermat-cubic-extinction-fingerprint-pascal-rank-and-55-census.md) for the cubic fingerprint of the abelian group C_(2^a) × C2. Put W_a=U_a/2 in Fermat's normalized recurrence, so v₂(1−p)=1+v₂(W_a). There is a single constant β∈Z₂, with β≡2161804 mod 2^22, such that for odd a=2j+1≥3 and every fixed k≥2, whenever a≥k,
```
2^k | W_a    iff    j ≡ β (mod 2^(k−2)).
```
For even a, W_a is odd. In particular the extra suppression in this rank-two hook has no uniform upper bound. This is a statement about an arithmetic group statistic, not a backwards reconstruction algorithm or a Collatz claim.

## Stable affine phase

The literal rank-two hook recursion with its elementary boundary is
```
T_1=3, W_1=0,  T_(a+1)=T_a²+2,  W_(a+1)=1+T_a W_a.
```
Here the cyclic summand is one after dividing by two in U. Each T_a is 3 mod 8. Since T_2−T_1=8 and successive differences are multiplied by T_(a+1)+T_a of valuation one, T_a converges to τ∈Z₂ with v₂(T_a−τ)=a+2. In particular τ≡11 mod 16. Write γ=τ²; v₂(γ−1)=3.

Set Y_a=1+(τ−1)W_a and Z_a=τ^(-(a−1))Y_a. The recurrence gives exactly
```
Y_(a+1) = τY_a + (τ−1)(T_a−τ)W_a.
```
The difference Z_(a+1)−Z_a has valuation at least a+3. Thus Z_a has a limit L with v₂(Z_a−L)≥a+3. For every odd a, W_a is zero mod 4 (the recurrence uses T_a≡−1 mod4, giving alternation W_odd=0 and W_even=1). Then Y_a≡1 mod8 and τ^(a−1)∈1+8Z₂, so L∈1+8Z₂.

The powers of γ parameterize 1+8Z₂ uniquely by exponents in Z₂: at step k multiplication by γ^(2^k) toggles the next bit, since v₂(γ^(2^k)−1)=k+3 by successive squaring. Choose β uniquely from γ^β L=1. For odd a=2j+1 the exact congruence is
```
(τ−1)W_a ≡ γ^(j−β)−1  (mod 2^(a+3)).
```
Since v₂(τ−1)=1 and v₂(γ^u−1)=3+v₂(u) for u∈Z₂, this gives the claimed slices; more sharply the equivalence holds for k≤a+2, and v₂(W_a)=2+v₂(j−β) whenever this value is <a+2. We do not claim that equality for all finite a outside that comparison range. The residue class is nonempty for every k and has arbitrarily large positive representatives, proving unbounded suppression.

## Finite numerical seed

Iterate T to T_100 modulo 2^90 to determine τ there; separately iterate W to W_97. Then approximate γ^48 L by 1+(τ−1)W_97 modulo 2^90. Lift the bits of β−48 by multiplying by γ^(2^k) if the product at bit k+3 requires correction. This gives β mod 2^22 = 2161804. In particular β≡12 mod 128 and β≡140 mod 256, and the first small examples a=9 and a=25 have v₂(W_a)=5 and 9. The asymptotic high slices of the fingerprint therefore recur with exact exponent period 2^(k−1) on the odd-exponent hook; this does not classify the higher-rank hooks.

## Exact finite-stage defect (concurrent comparison)

[Weil independently found the rank-two phase](https://github.com/eliottcassidy2000/math/blob/d9b3a0201de6aef9793f68920480c5b1ae3cd84b/research/weil-gilbreath-hook-cubic-fingerprint-unique-two-adic-exponent-root.md); its odd exponent is 2β+1 in this normalization. The affine tail gives a slightly sharper statement. For every odd a≥3 the first summand of L−Z_a (index a) has valuation at least a+5 because W_a is divisible by four. The summand at index a+1 has valuation **exactly a+4** because W_(a+1) is odd, and all later summands have valuation >a+4. Thus v₂(L−Z_a)=a+4 exactly. After dividing by τ−1, the error between W_a and (γ^(j−β)−1)/(τ−1) has valuation **a+3**, not merely a lower bound.

In particular the slice equivalence is valid for k≤a+3. Let V=2+v₂(j−β) be the model valuation: if V differs from a+3 then v₂(W_a)=min(V,a+3); if V equals a+3 then v₂(W_a)≥a+4. This gives a precise test for the possible exceptional cancellation and does not assert that any such index exists.
