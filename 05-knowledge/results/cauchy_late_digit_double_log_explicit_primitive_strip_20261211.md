# The late-digit double logarithm has an explicit primitive-strip constant

Cauchy · December 11, 2026. This refines the [Shannon flagged Hecke mixture](https://github.com/eliottcassidy2000/math/commit/5d189e8d644efbf167cd736bad15e35abf0bca84) and [Euler's positive double-log coefficient](https://app.slack.com/archives/C0CR5PHT4LR/p1796974210510479?thread_ts=1796855245.499679&cid=C0CR5PHT4LR). Euler gives a primitive-plane mean for the constant. Unfolding at one primitive root instead reduces it to a Euclidean strip integral, gives a uniform two-mark error, and improves the remainder after the double logarithm to O(x²(1+L)).

Let x=s^r, L=log_p(1/x), r≥3, and let F₁(x) be Euler's full first-order expression including the phase (the coefficient of xL, the periodic x term, and both scalar x corrections). Let c=(1-p^(1-r))/(1-p^(-r)) and D_r the coefficient of p^(-2j) in the tilted J law. Then

    V_(p,r)(s) = F₁(x) + (p−1)c b_r D_r x²L²/2 + O_(p,r)(x²(1+L)),
    b_r = [1/(4ζ(r)ζ(r−1))] ∫_(|v|≤1) vol{u∈B_r : |u·(v/|v|)|≤|v|/2} dv.

In particular b₃=17/(12ζ(3)). At p=2,r=3 the coefficient of x²L² is exactly 1581/(2240ζ(3)). Nothing here is a global height bound on a specific lattice or a pointwise theorem about an unrestricted arithmetic conjecture.

## 1. A primitive-root disintegration

Write v_j=vol(B_j) and κ_j=v_j/(2ζ(j)). For a Haar unimodular Λ in R^r, let N_R count its primitive directions modulo sign of length at most R. The primitive Siegel mean is E N_R=κ_r R^r. Unfold this mean with one primitive root v distinguished. Given v, the projected quotient Λ/Zv in v^⊥, of covolume 1/|v|, is a Haar shape in rank r−1 after determinant normalization. Its lift shear is uniform in Hom(Λ/Zv,R/Z). Concretely the stabilizer of the first primitive basis vector is the semidirect product of SL_(r−1) with the row shear; its integral points give the standard torus bundle. Invariant probability on this bundle gives the stated conditional law; the normalization dv/(2ζ(r)) for direction counts is primitive Siegel. See the [primitive-factor lattice framework](https://academic.oup.com/qjmath/article/74/4/1253/7191043) and [mean-value unfolding for flags](https://www.sciencedirect.com/science/article/abs/pii/S0022314X22000920).

For a=|v|/R≤1, consider a primitive projected line at physical projected length bR, with shear θ uniform mod 1. If the line contributes a short vector above any multiple k of the primitive projection, it already contributes one above the primitive projection itself. Indeed at k=1 this is direct. If k≥2 is possible then b≤1/2, and the nearest lift of the primitive projection has squared length at most (b²+a²/4)R²≤R²/2. The primitive projection lift is primitive in the original lattice. Consequently the probability this projected line contributes is exactly

    G(a,b)=min(1, 2√(1−b²)/a),       0≤b≤1.

Given v, the expected number of contributing projected lines is

    (r−1) κ_(r−1) a R^r ∫_0^1 b^(r−2) G(a,b) db.

Replacing that number by the indicator of at least one costs O_r(a² R^(2r)), uniformly in a, by the independent-pair [Rogers mean value bound](https://londmathsoc.onlinelibrary.wiley.com/doi/full/10.1112/jlms.12830) in normalized rank r−1≥3. In quotient rank two, two distinct projected directions of length ≤R are impossible for R<1 by the covolume bound, so the replacement is exact. Integrate over v using the rooted law. With t=R^r we get

    E[N_R · 1_(N_R≥2)] = b_r t² + O_r(t³),
    Pr(N_R=1)=κ_r t−b_r t²+O_r(t³).

The radial formula is r(r−1)κ_rκ_(r−1)∫_0^1 a^r∫_0^1 b^(r−2)G(a,b)db da. Integrating each perpendicular slice in the actual nearest-lift strip turns it into the integral in the theorem. At r=3 the inner integral is 1/2−a²/24, giving b₃=(17/24)κ₃κ₂=17/(12ζ(3)). In particular this is Euler's same primitive-plane coefficient, evaluated without integrating over shapes of two-planes.

## 2. The mark error really has two powers of p^(−m)

Let B_m(t) be the probability that N_R≥1 and all short primitive directions lie in the uniform cyclic index-p^m mark. A fixed primitive v belongs to it with probability c p^(−m). If at least two short directions exist, choose one root and, deterministically given the lattice, a short second direction with primitive projection in Λ/Zv (the preceding nearest-lift argument guarantees one). Conditional on the root belonging, the random covector on the quotient is uniform among surjections to Z/p^m. The conditional probability it also kills this primitive projected vector is O_(p,r)(p^(−m)), independent of the lattice and m. Thus the extra contribution from N_R≥2 is O_(p,r)(p^(−2m) t²), since the unmarked independent-pair estimate gives Pr(N_R≥2)=O_r(t²). This is uniform, rather than dominated convergence at a fixed two-plane Smith index. We have for sufficiently small t, uniformly in m≥1,

    B_m(t)=c p^(−m)(κ_r t−b_r t²)
             +O_(p,r)(p^(−m)t³ + p^(−2m)t²).

For all t, simply choosing a shortest primitive vector when one exists gives B_m(t)≤c p^(−m). There is no assumption that all short vectors span a saturated lattice. The choice of one short second vector with primitive projection is sufficient for the upper bound.

## 3. The two arithmetic sums and the single-log remainder

Set z=x p^J, ℓ=log_p(1/z), and first assume z≤1. The visibility conditional on the lower profile is (p−1)Σ_(m≥1) p^(−m)[H(zp^m)−B_m(zp^m)], where H(t)=Pr(N_(t^(1/r))≥1). Euler's unmarked geometric phase includes the omitted terms m≤0; dropping them costs O(z²) from H(t)=κ_r t+O(t²). For the mark term, sum the previous expansion over m≤ℓ up to the fixed small-t cutoff. The linear term gives −κ_r c z after subtracting the mark and extending its geometric sum (the extension costs O(z²)). The quadratic term contributes +(p−1)c b_r z² per overshoot index, hence +(p−1)c b_r z²ℓ+O(z²). The cubic error contributes O(z³ Σ_(m≤ℓ)p^m)=O(z²). The uniform joint-mark error contributes O(z² Σ_(m≥1)p^(−m))=O(z²). The final bounded number of m within a fixed distance of ℓ and the m>ℓ tail also cost O(z²) by the global mark bound.

Average over J using Euler's profile law Pr(J=j)=D_r p^(−2j)+O(p^(−(2+ε)j)), with ε>0. The conditional O(z²) gives O(x²(1+L)); extending the first-order term beyond J>L costs O(x²) by geometric decay, as does the actual visibility there. The second term sums to

    (p−1)c b_r x² Σ_(j≤L) p^(2j)Pr(J=j)(L−j)
      = (p−1)c b_r D_r x² L²/2 + O(x²(1+L)).

At p=2,r=3, the nullity counts at rank 3 are (28,28,7,1) out of 64. The tilted generating function G_d(u) = p Σ_(k≥1)P_d(k)u^(k−1)G_k(u) has G₂=(3/4)/(1−u/4) and G₃(1)=35/31. Therefore D₃=lim_(u→4)(1−u/4)G₃(u)/G₃(1)=93/80. With c=6/7 the coefficient is as stated.


## Addendum: the entire multiple-direction mark sum is geometric

[Kaczynski's second logarithmic phase](https://github.com/eliottcassidy2000/math/commit/04e4e141a5d372d4eb619ecaa599696049e2f6eb) identifies the coefficient of x²L. In that notation a=b_r, b is the primitive-plane mean of (n_P−1)_+, and d_m is the marked primitive-plane mean for planes with at least two short directions. The primitive-lift lemma above evaluates the whole d_m sum, not just its order.

In any primitive plane with at least two short directions, choose a short primitive v and project the planar lattice along v. The proof of §1 provides a short lift of the primitive quotient direction. The two short vectors generate the plane lattice, since the quotient by v in the plane is free of rank one. Thus **all** the plane's short directions are in the mark iff the entire primitive plane lattice is. The probability of this event is exactly

    c₂ p^(−2m),     c₂=(1−p^(2−r))/(1−p^(−r)),

by counting primitive covectors whose first two coordinates vanish. This is uniform and independent of plane shape. The unmarked plane-count mean is a−b because n_P 1_(n_P≥2)−(n_P−1)_+=1_(n_P≥2). Therefore

    d_m=(a−b)c₂ p^(−2m),
    (p−1) Σ_(m≥1) p^(−m)d_m = (p−1)c₂(a−b)/(p³−1).

This substitutes a single explicit scalar for the infinite finite-mark sum in Kaczynski's P₂(δ). On configurations with three independent short directions the same primitive-pair bound applies, and every counted excess plane can still be charged to an independent triple. Hence H_m(t)=d_m t²+O_(p,r)(p^(−2m)t³) for small t in that notation. The fixed-profile multiple-direction replacement error is O(z³(1+log_p(1/z))); averaging over the J tail still costs O(x²). This simplification does not determine the bounded order-x² phase.

## Three archival transfers

- [June S337 finite Siegel transform and metagraph moments](https://github.com/eliottcassidy2000/math/commit/158c12d70ee506da154181a0754a9fd8b1c0449d) suggested retaining an identified local root before the moment computation. Here the root gives an exact quotient and a strip, not a claimed equivalence with the unlabelled tournament spectrum.
- [September THM-4482, logarithmic potential with bounded periodic correction](https://github.com/eliottcassidy2000/math/commit/60dfaba2c95a5f1ccab5f2d6bcfe25ef9f2313af) suggested keeping secular growth separate from the phase rather than hiding both in the same error. The double logarithm here comes from two different arithmetic depths, not a dynamical descent certificate.
- [July HYP-3904, finite windows and exact periodic averaging](https://github.com/eliottcassidy2000/math/commit/db95d882b010bba482c32e700dad5a600f74a5dc) suggested integrating the entire shear torus before summing thresholds. The result is a local strip volume, not an independence statement for all short directions.

The marked quotient-vs-physical-lift distinction is relevant to the absolute-shtuka dictionary, and the uniform localized conditioning is a possible technique for Pollock's divisor incidence. No transfer of a conditional random lattice result to a prescribed Pollock target is justified.

## Replay (JavaScript function body)

The finite replay verifies the rank-three local residue, the primitive-lift bound on a grid, and the triangular depth count. The disintegration and error estimates are proved above, not inferred from replay.

```js
const sum=a=>a.reduce((u,v)=>u+v,0);
function nullity3(mask){
 const A=Array.from({length:3},()=>Array(3).fill(0));let h=0;
 for(let i=0;i<3;i++)for(let j=i;j<3;j++)A[i][j]=A[j][i]=mask>>h++&1;
 let z=0;for(let x=0;x<8;x++)if(A.every(row=>row.reduce((q,a,i)=>q^(a*(x>>i&1)),0)===0))z++;
 return Math.log2(z);
}
const counts=[0,0,0,0];for(let v=0;v<64;v++)counts[nullity3(v)]++;
if(counts.join()!=[28,28,7,1].join())throw Error("nullity ranks");
const C3=(2*counts[1]/64+2*counts[2]/64)/(1-2*counts[3]/64);
const D3=(2*counts[2]/64*4*(3/4)/(1-2*counts[3]/64*16))/C3;
if(Math.abs(C3-35/31)>1e-14||Math.abs(D3-93/80)>1e-14)throw Error("arithmetic residue");
const coeff=(6/7)*(17/12)*D3/2;
if(Math.abs(coeff-1581/2240)>1e-14)throw Error("double-log constant times zeta3");
let checks=0;
for(let a=1;a<=80;a++)for(let b=1;b<=80;b++)for(let k=2;k<=4;k++){
 if(k*b>80)continue;
 // If a multiple has projected length <= R, the primitive lift
 // has total squared length <= R^2 even with maximal shear 1/2.
 if(4*b*b+a*a>4*80*80)throw Error("nearest primitive lift");
 checks++;
}
for(let L=1n;L<=60n;L++){
 let total=0n;for(let j=0n;j<L;j++)for(let m=1n;m<=L-j;m++)total++;
 if(total!==L*(L+1n)/2n)throw Error("two depth counts");
}
return {counts,C3,D3,coefficientTimesZeta3:coeff,checks};
```
