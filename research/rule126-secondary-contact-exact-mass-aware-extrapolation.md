# The secondary Rule 126 contacts have an exact exponential-rational law

The [three-depth extrapolation](https://github.com/eliottcassidy2000/math/blob/45115a92ea3dcadc471176069b601376b47c581c/research/euler-rule126-three-depth-contact-extrapolation.md) bounds a residual error by an independent envelope. At the two secondary contacts the actual residual is more structured. For each fixed mantissa, either raw contact ratio has the exact form
```
y(n) = [A(n) + λ^n B(n)] / [C(n) + λ^n D(n)],
λ = 1/ρ,  deg A, deg C ≤ 1,  deg B, deg D ≤ 2,
```
once the marked cylinders apply. In particular **12 exact ratio reads at distinct sufficiently deep depths recover the limit exactly**, without a mass read or knowing the mantissa. With e arbitrary corrupted reads, 12+2e suffice. This is an exact-arithmetic sufficiency result, not a sharp read budget or a numerical conditioning claim.

## The dropped denominators are not arbitrary errors

Use the notation and cylinder table of the [denominator-free contact proof](https://github.com/eliottcassidy2000/math/blob/8e1636a2acf53f58a87b41cc3467914d0a5a63f6/research/rule126-secondary-contact-ratios-strict-dyadic-monotonicity.md). For a fixed outward mantissa the signed departure on either side is ρ^(−n) times an affine function of n, with an n-independent scale accounting for prefix length. The denominator of each departure is the cumulative mass Z at its actual argument. The mass at that argument is the mass at the contact plus or minus the local cylinder tail. The two reflected left and two right mass terminals obey an exact drift: after their marked initial word and the required left reflection, applying T₀ adds 32Z, 56Z, Z, 3Z respectively. T₀Z=Z, so the local mass tail is likewise exactly ρ^(−n) times an affine function of n. The marked maximum compares h on the right to 2h on the left, multiplying one local mass scale by a fixed ρ, not changing its n-dependence.

Taking the ratio of the two departures cancels their common ρ^(−n). Each side has an affine signed profile divided by a constant plus ρ^(−n) times an affine mass profile. Multiplying across gives the asserted degree bounds. If one also observes the two exact cumulative masses, canceling their ratio first makes three depths determinant-free and exactly sufficient via the original fractional-linear formula (then restore the fixed normalization at the contact, including the factor ρ at the phase seam).

## Exact recovery without the mass reads

Consider all numerator and denominator pairs from the stated 5-dimensional linear space, not just the factorized profiles. Cross multiplication of any two pairs gives
```
P₀(n) + λ^n P₁(n) + λ^(2n) P₂(n),   deg P_j ≤ 2+j.
```
Unless identically zero this has at most 11 distinct real zeros. The elementary zero bound for real exponential polynomials follows by multiplying by the inverse of one exponential and differentiating enough times to kill its polynomial block. Each derivative costs at most one zero by Rolle, and leaves each other exponential block at its previous degree; then induct. Here the three blocks have dimensions 3, 4, 5.

Given the ratios, impose the homogeneous linear equations num(n)=y(n) den(n). For corrupted data try each support of size m−e and look for a nonzero denominator solution. At least one exists. Any two accepted explanations share at least 12 samples and their cross-product is therefore identically zero. The argument even allows a fitted numerator and denominator simultaneously to vanish at a sample. The recovered rational-exponential function is unique after cancellation. Its limit is read directly from its surviving leading exponential blocks and polynomial degrees at infinity. The exact class does not promise good behavior under dense floating-point errors; the independent-envelope results remain relevant in that setting.

## Exact check of the mass drift

Append the following to the [17-state transfer replay](https://github.com/eliottcassidy2000/math/blob/8db407e0181bb320db801e5160e7ad45837aa19a/research/rule126-bottleneck-column-transport-certified-limit.md) just before `let U=[cross]`.

```js
const pp=[0,5,6,7,8,1,2,3,4,15,16,13,14,11,12,9,10];
const Z=pp.map(i=>[0,1,4,5,13,14].includes(i)?1n:0n);
if(T(Z,0).some((x,i)=>x!==Z[i]))throw Error("fixed mass");
for(const [word,flip,slope] of [
 ["1010011",true,32n],["1010100",false,56n],
 ["1111",true,1n],["10000",false,3n]
]){
 let v=[...word].reduce((v,b)=>T(v,+b),Z);
 if(flip)v=pp.map(i=>v[i]);
 if(T(v,0).some((x,i)=>x-v[i]!==slope*Z[i]))throw Error(word);
}
```

This is for the two secondary contact ratios of the public singleton Rule 126 profile. It does not establish a result for the Rule 30 center or Gilbreath's prime differences.
