# Integral radical depth and coefficient precision are one finite window read

The [binary circuit radical comparison](https://github.com/eliottcassidy2000/math/blob/12f463f27738c9c2ba7ae2e21d51b00f0f8b270a/research/grassmann_binary_circuit_radical_depth_alternation_20261214.md) varies radical depth over F₂. The [full norm comparison](https://github.com/eliottcassidy2000/math/blob/1905576abbcf741257e342fced11d5c75427d843/research/ramanujan_grassmann_binary_circuit_unbounded_precision_reversals_20261214.md) varies precision on one different operator. For the **integral augmentation ideal** one can vary both at once. The exact log-image count is a finite window of modular radical ranks. On a binary circuit of even length m, holding depth j=m−1 fixed gives at least floor((m−2)/3)−1 reversals as precision rises (when this bound is positive), while at sufficiently high precision the two-plane side loses at **every** depth j≥2.

## Orbit calculation for every prime

Let E be an elementary abelian p-group and J its augmentation ideal over Z_p. On one orbit E/H of size p^r, identify the permutation lattice with the group algebra of E/H. The ideal J maps onto its augmentation ideal. For cyclic generators choose y_i=g_i−1; the products y^β with 0≤β_i≤p−1 form an integral basis by a unitriangular basis change from the group elements. For j≥1, the submodule J^j on this orbit is exactly the lattice spanned by
$$
 p^{\max(0,\lceil(j-|\beta|)/(p-1)\rceil)}y^\beta,
 \qquad \beta\ne0.
$$
For containment, assign weight 1 to each y_i and p−1 to p. The relation y_i^p=−Σ_(h=1)^(p−1) binom(p,h)y_i^h never lowers weight on reducing to the basis. No constant is generated. For the converse, write the relation as y_i^(p−1) y_i=−p U(y_i)y_i, with U integral and U(0)=1. The factor U is a unit: mod p, the cyclic group algebra is F_p[y_i]/(y_i^p), and inversion lifts in the finite free complete Z_p-algebra. On any monomial containing y_i this allows one factor of p to be replaced by p−1 powers of y_i times a unit, as many times as needed. This proves the exact lattice, not just a bound on generators.

If R_h is the rank of J^h modulo p on the full permutation module, the base-p log of the size of the image of J^j modulo p^a is therefore
$$
 I(j,a)=\sum_{b=0}^{a-1} R_{\max(1,j-b(p-1))},\qquad j\ge1.
$$
Each nonconstant orbit-basis monomial contributes once for every b for which it is present at the corresponding depth. The clamp at 1 is necessary: constants never enter J^j for j≥1. Modulo p^a the image is the reduction of the integral lattice, so there is no ambiguity about taking an ideal power before or after reduction. At j=0 the separate formula is a times the module dimension.

## Exact binary circuit window and the late sign

Use original two-plane minus complementary chart throughout. Let D=m−2, C=2^(m−1), B_t=binom(D,t), and T_t=Σ_(i=0)^t B_i. The cited modular radical formula has ΔR₁=ΔR_m=0, and direct summation of that formula gives
$$
 S_t=\sum_{r=0}^t\Delta R_{r+1}
 =\begin{cases}
 -C T_{t-1},&t\text{ even},\\
 -C B_t-(C-2)T_t,&t\text{ odd},
 \end{cases}
 \qquad 0\le t\le D,
$$
with T_−1=0. For clarity, in the alternating partial-sum term of the source formula, exchanging the order of summation keeps precisely the binomial terms of parity t from row m−1; their sum equals T_t by Pascal. The alternating partial sum of the unintegrated binomial row is (−1)^t B_t. These are the two identities needed for the expression above.

Extend S_t constantly for t>D and by zero for t<0. Then the exact joint difference is S_(j−1)−S_(j−a−1). In particular a≥j−1 leaves S_(j−1), which is strictly negative for every j≥2. This statement also applies to j>m: its modular image is initially zero, but integral powers survive as p-power multiples at high precision.

## Unbounded reversals with one fixed radical depth

Take even m and fix j=m−1, so t=j−1=D is even. For 1≤a≤floor(D/3), put u=D−a. When a is even, u is even, so the difference of prefixes is negative by the strict increase of T. When a is odd, u is odd and
$$
 S_D-S_u=C\left(B_u-\sum_{i=u+1}^{D-1}B_i\right)-2T_u.
$$
Here u≥2D/3. The successive ratios B_(i+1)/B_i then start strictly below 1/2 and decrease, so the integer in parentheses is at least one. Since 2T_u<C, the difference is strictly positive. Thus the signs alternate through this whole precision interval without changing either the marked bank or the ideal power. At m=14,j=13 the first four gaps are +90,114, −638,976, +1,155,230, −6,496,256 bits. This gives a second source of arbitrarily many precision reversals, now for a fixed integral radical power rather than for the full norm.

## Sources and scope

The [marked Fano seam](https://github.com/eliottcassidy2000/abstract-structures/blob/1985e0d265d76152cd74143af5499206c259ccdf/abstract-concepts/fano-modular-joint-return-rank-and-shared-seam.md) is an earlier modular read. The [prime-power norm comparison](https://github.com/eliottcassidy2000/math/blob/33792c5c47bfca2ea58bad9ce011a29cafde379d/research/grassmann_common_image_norm_prime_power_reversal_20261214.md) instead has one nonzero Smith block per orbit, depending on the stabilizer. Here a whole basis survives, with valuations tied to monomial degree. These are distinct observables, not competing descriptions of a single rank. Everything here is a marked finite permutation-module comparison, not a gluing construction for an absolute shtuka.

The arithmetic replay evaluates 181,496 depth/precision reads across 4,949 circuit/depth cases through m=100.

```javascript
function audit(){
 let amount=0, cases=0, ex=[];
 for(let m=3;m<=100;m++){
  const D=m-2,C=2n**BigInt(m-1), B=[1n];
  for(let j=1;j<=D;j++)B.push(B[j-1]*BigInt(D-j+1)/BigInt(j));
  const S=[0n];let T=1n;
  for(let j=1;j<=D;j++){T+=B[j];S.push(j%2?-C*B[j]-(C-2n)*T:-C*(T-B[j]));}
  const R=i=>i>=2&&i<=m-1?S[i-1]-S[i-2]:0n;
  for(let j=2;j<=m;j++){
   let acc=0n;
   for(let a=1;a<=j+2;a++){
    acc+=R(Math.max(1,j-a+1));
    const t=Math.min(j-1,D),u=Math.min(D,j-a-1);
    const x=S[t]-(u>=0?S[u]:0n);
    if(x!==acc)throw Error("prefix sum");
    if(a>=j-1&&acc>=0n)throw Error("high precision sign");
    if(m%2===0&&j===m-1&&a<=Math.floor(D/3)&&((a%2?acc:-acc)<=0n))throw Error("alternation");
    if(m===14&&j===13)ex.push(String(acc));
    amount++;
   }
   cases++;
  }
 }
 return {amount,cases,ex};
}
console.log(audit());
```
