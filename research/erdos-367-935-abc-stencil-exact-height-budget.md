# Sharpening the linked ABC reduction, without promoting it to an unconditional proof

In the linked Foundation-0 study the actual [#367 upper theorem](https://github.com/Foundation-0/math0/blob/feat/abc-erdos-closures-and-sharpened-bound/studies/abc-erdos-closures/lean/Erdos367FromAbc.lean) and the [#935(i),(iii) upper theorems](https://github.com/Foundation-0/math0/blob/feat/abc-erdos-closures-and-sharpened-bound/studies/abc-erdos-closures/lean/Erdos935FromAbc.lean) take the explicit assumption `habc : FCAbc`. The Pell lower argument in #935(ii) does not. Here is a smaller exact height cost inside their [logarithmic finite-difference reduction](https://github.com/Foundation-0/math0/blob/feat/abc-erdos-closures-and-sharpened-bound/studies/abc-erdos-closures/lean/Wave4Block.lean). This is a conditional sharpening, not a replay or independent validation of an imported abc proof.

Fix ℓ≥1, put N=∏_(i=0)^ℓ(n+i), R=rad(N), and let W=2^(ℓ−1). For any η>0 with usual rational abc constant K_η (the bound C≤K_η rad(ABC)^(1+η) for coprime positive A+B=C), set γ=η/(1+η). Then
```
R ≥ n^ℓ / [ K_η^(1/(1+η)) (ℓ−1)! (n+ℓ)^(W γ) ].
```
Consequently for r≥2,
```
B_r(N) ≤ [ K_η^(1/(1+η)) (ℓ−1)! · (n+ℓ)^(ℓ+1+Wγ)/n^ℓ ]^(r/(r−1)).
```
The same bound holds for the product of the individual B_r terms. Thus these conditions deliver the usual fixed-length exponent r/(r−1)+o(1) with a height exponent W, instead of the linked block bound's coarse witness exponent 2(ℓ+1)2^ℓ. The quoted comparison is only about the witness height, not a claim to sharpen the underlying abc constant.

## Exact positive integral window

The ℓth difference of log x is a signed sum with coefficients (−1)^i binom(ℓ,i) up to global sign. Split the positive and negative exponents, obtaining integers A,C with C>A and
```
0< log(C/A) ≤ (ℓ−1)! n^(−ℓ),
A,C ≤ (n+ℓ)^W,       rad(AC)=R.
```
The first inequality follows from signed ℓth derivative integration over the unit ℓ-cube, since the derivative has magnitude (ℓ−1)!/x^ℓ and constant sign. The second follows because each side's signed binomial weight is exactly 2^(ℓ−1), not the weight of both sides combined. Set g=gcd(A,C), A'=A/g, C'=C/g, B'=C'−A'. Then B'/C'≤log(C/A). The abc inequality and rad(A'B'C')≤R B' give
```
C' ≤ K_η (R B')^(1+η)
   ≤ K_η [R C' (ℓ−1)! n^(−ℓ)]^(1+η).
```
Rearrange and bound C'≤C. Finally the primewise inequality B_r(N)^(r−1) R^r≤N^r gives the full-part estimate. No unconditional radical inequality has been inferred.

## Optimality within this exact stencil class

Suppose one keeps a nonzero constant integer exponent vector e=(e_0,…,e_ℓ) on exactly these ℓ+1 offsets and demands that Σ e_i log(n+i) have order O(n^(-ℓ)) as n→∞. Expanding at infinity forces Σ e_i i^j=0 for j=0,…,ℓ−1, where j=0 eliminates the log n term. The ℓ by ℓ+1 Vandermonde matrix has rank ℓ. Its only primitive integral kernel, up to sign, is the alternating binomial vector. Thus W=2^(ℓ−1) is the least total positive weight in this architecture, and the leading n^(−ℓ) coefficient cannot be made zero on those same ℓ+1 offsets. An improvement of the effective width dependence beyond that witness must change the stencil, share an extra ingredient across windows, or change the radical method; merely choosing smaller integer weights is impossible.

The [Gilbreath boundary difference archive](https://github.com/eliottcassidy2000/math/blob/31b5a3f165f45967cc8101fc1e3b2c15cf52318b/research/gilbreath-cap-two-geometric-phase-mean-euler-product.md) suggests keeping the signed stencil rather than just its support; the [two comparison lattices](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) motivate counting the height on the same marked side; the [exact #367/#935 seam](https://github.com/eliottcassidy2000/math/blob/83e8ea6cd43f5b51d1742c5c8937a79b180cb039/research/erdos-367-935-exact-prime-seam-and-density-bound.md) keeps local repeated-prime loss separate from the global inequality. The separation makes clear what the linked proof inputs and which quantity the stencil actually controls.
