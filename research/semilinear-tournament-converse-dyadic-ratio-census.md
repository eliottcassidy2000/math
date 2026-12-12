# Coherent vertex-bit cuts cannot improve the semilinear tournament optimum

Consider tournaments on the N=q^n−1 nonzero vectors of F_q^n, q=p^e odd, n≥2. Average over uniform ΓL(n,q), permitting a single coherent global converse character. For e=2^a m with m odd put
\[
S=\sum_{j=0}^{a-1}p^{2^jm}.
\]
The empty sum for odd e is zero. The following counts are numbers of *individual ratio values* λ≠0,1 for which the collinear sector pays half its arcs, not numbers of ratio orbits.

| Converse rule | Frustrated collinear ratios | Independent-pair cost |
|---|---:|---:|
| ordinary | S−a+1 | half |
| odd Frobenius (a≥1) | S−a−1 | half |
| determinant quadratic character, with or without Frobenius parity | q−2 | half, except zero for n=2 and q≡3 mod 4 |

For each listed frustrated ratio, count N/4 toward the minimum. A half-cost independent sector contributes N(q^n−q)/4. These two parts add and the optimum is attained: on each orientable ratio orbit select either consistent sign, and on any frustrated orbit each orientation has the same cost. The determinant exception was proved [by Hadamard](https://github.com/eliottcassidy2000/math/commit/3d927b893d94de924d532f958b068c1fcffa0742); [the Frobenius stabilizer criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1797039115355869?thread_ts=1796855245.499679&cid=C0CR5PHT4LR) is the starting point for the census here.

[Kaczynski independently obtained the same no-cut classification](https://github.com/eliottcassidy2000/math/commit/bb570bb5bc09586cdb272de5b9c6948be1149356). The extension here is the vertex-bit cocycle rigidity below, with a finite replay of the ratio table.

In particular, over **every odd square field**, the odd-Frobenius twist improves the ordinary full semilinear optimum by exactly **N/2 average arc disagreements**, with no vertex switches. For q=9, n=2, it changes 1500 to 1460; for q=81, n=2, both costs come primarily from independent pairs but the precise improvement is 3280. This is a net savings: the twist replaces one whole collection of frustrated ratios by another collection only two smaller.

## From field periods to the exact cost

For an ordered collinear pair (x,λx), a semilinear map of field exponent j can fix both endpoints exactly when λ^(p^j)=λ, and can swap them exactly when λ^(p^j)=λ^(-1). In each case the indicated linear scaling of the image of x extends to the ambient space. An orbit has unavoidable half cost if its setwise stabilizer acts nontrivially on orientation signs, including the converse. Otherwise consistent transport attains zero. This follows by averaging over each stabilizer coset; a nontrivial sign character has two equally sized fibers.

Let I_b count ratios of degree with exact two-adic valuation b≥1 that are conjugate to their inverses. For λ of degree f=2^b t with t|m, its inverse (unless λ=−1) can only occur at the half-orbit turn: twice the inversion shift fixes λ, so the unique possible nonzero shift is f/2. In particular odd f cannot contribute. For all degree valuations b up to a, the norm-one elements in F_(p^(2^bm)) for its quadratic subfield are p^(2^(b−1)m)+1 in number. Exactly two, ±1, belong to that quadratic subfield, since their norm there is their square. Any remaining element has degree f dividing 2^b m but not 2^(b−1)m, so has valuation b; its ambient norm-one equation restricts to the half-orbit inversion because m/t is odd. Conversely every such λ is in the ambient norm-one group for the same reason. Hence
\[
I_b=p^{2^{b-1}m}-1.
\]
Ordinary transport frustrates −1 and all the I_b, giving S−a+1.

Under odd-Frobenius converse, any odd-degree ratio is frustrated by an odd exponent fixing both endpoints. There are p^m−2 such ratios. For even degree there is no odd fixing exponent, so the only frustration is an even exponent that swaps the endpoints. This selects exactly I_b for b≥2, giving S−a−1. The cancellation replaces the I_1=p^m−1 ratios and −1 with p^m−2 odd-degree ratios.

The quadratic determinant sign always frustrates a collinear pair, via a nonsquare rescaling on a complementary direction. For independent pairs in dimension ≥3 there is similarly a complementary direction. For dimension two, an exponent-zero basis swap gives frustration unless the determinant sign is used and −1 is nonsquare; in that exception the area-sign orientation works. If a Frobenius sign is available, an odd Frobenius fixes the standard basis pointwise and therefore frustrates the independent orbit regardless of determinant.

These exhaust the global converse characters. Indeed the elementary transvections generate SL(n,q); each is a commutator with a diagonal matrix rescaling its parameter by an element other than 1. Thus each linear character to signs factors through determinant, and Frobenius acts trivially on the determinant square classes. The semidirect-product field factor adds just its parity character when e is even. So the overall optimum is the Frobenius row for even e; the determinant exception for odd e, n=2, q≡3 mod 4; and the ordinary row otherwise.

## A precise limit on coherent cuts

The same optimum holds if the switch is specified by actual vertex bits c(g,x), satisfying c(gh,x)=c(g,hx)+c(h,x) in F_2. Such switches reverse xy by the factor (-1)^(c(g,x)+c(g,y)). This is the *vertex-bit cocycle* model, not arbitrary cuts per comparison, nor coherence given only modulo a constant bit.

Fix x0 and choose transports t_x taking x0 to x. The restriction χ(h)=c(h,x0) to the stabilizer H of x0 is a character. Write a(x)=c(t_x,x0). The cocycle identity for g t_x=t_(gx) h gives
\[
c(g,x)=a(gx)+a(x)+\chi(t_{gx}^{-1}gt_x).
\]
Every character of H extends to ΓL. In a basis beginning with x0, the linear part of H has blocks (1,u;0,B) and the full field factor. The u-group has odd order and hence trivial sign; the quadratic determinant of B and the parity of field exponents exhaust the rest, with the same transvection argument whenever the complementary dimension is at least two. Both are restrictions of the global characters already described. For an extension χ_G, replace a(x) by a(x)+χ_G(t_x). Then c(g,x) is a fixed change of vertex gauge plus the constant χ_G(g) which cancels on every pair. Conjugating by a fixed tournament cut preserves disagreements, proving the claim. The projective cut case, where a cocycle is specified only modulo constants, requires a different argument and is not claimed here.

## Replay

The orbit tests only need exponents in the cyclic multiplicative group. This checks 255,884 ratios across 44 odd fields, independently of the norm-one derivation.

```js
let fields=0, ratios=0;
for(const p of [3,5,7,11,13,17,19,23,29,31]){
 for(let e=1,q=p;q<=66000;e++,q*=p){
  let m=e,a=0;while(m%2===0){m/=2;a++;}
  let s=0;for(let j=0;j<a;j++)s+=p**(m*2**j);
  let ordinary=0,twisted=0;
  for(let k=1;k<q-1;k++){
   let x=k,b=0,c=0;
   for(let j=0;j<e;j++){
    b|=+(x===q-1-k);
    c|=+(j%2===1&&x===k||j%2===0&&x===q-1-k);
    x=x*p%(q-1);
   }
   ordinary+=b;twisted+=c;ratios++;
  }
  if(ordinary!==s-a+1||a>0&&twisted!==s-a-1)throw Error([p,e,ordinary,twisted]);
  fields++;
 }
}
return {fields,ratios};
```

Archive cues: [common-subfield trace readers](https://github.com/eliottcassidy2000/math/commit/ffadf72040b375e478f50f5a9bf882913c00cb92) suggested summing an entire two-adic layer at once; [signed valuation-mask interference](https://github.com/eliottcassidy2000/math/commit/64521c4b2cf92bc586222b57839f87115bf0c8ac) suggested separating the gain and loss before taking the signed net; [higher trace-clock carry](https://github.com/eliottcassidy2000/math/commit/0d88a725552ea4abaf2a0d84ab0dd690fe0d6be9) suggested passing from the individual period to a filtration with one count per layer.

The two-clock problem has a different averaging measure: these are full semilinear exact averages, not a quantitative bound for the sum of two Singer-clock costs. Likewise, the dyadic indexing is shared with the two-sentinel transient, but no operator contraction follows from the field count.
