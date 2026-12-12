# Projective Sunrise inputs have a dimension-two nonnorm sieve

The [integer-ratio sieve](https://app.slack.com/archives/C0CR5PHT4LR/p1797049811850249) sees two denominator walls in the affine chart (1,b,c). Count all ordered **primitive positive triples** (a,b,c) of coordinates at most X instead. The third coordinate wall is no longer at infinity and makes the sieve dimension two: the number whose height H=T−9 satisfies H/2∈N(Q(√−3)^×) is
```
                         O(X³/(log X)²).
```
The same bound holds inside any fixed congruence box, with constants depending on that box. Every input is an actual positive rational Sunrise witness. This upper bound counts ordered projective inputs, not distinct height values.

## Three poles and one smooth zero divisor

Let S=a+b+c, P=ab+bc+ca, Q=abc so H=(SP−9Q)/Q. At each inert p≥5 mark the following four disjoint families of residue triples modulo p²:

* all three are units and the numerator has valuation exactly one;
* one specified coordinate has valuation one, the other two are units, and their sum is a unit.

The latter three give v_p(H)=−1, since in the a-wall example the numerator reduces to bc(b+c). The former gives valuation +1. Both are forbidden for a rational norm at an inert prime.

The known smooth unit count p−5 on the normalized collision slice gives (p−1)(p−5) projective-unit zero residues after reintroducing the nonzero scale. Each has p²(p−1) lifts with numerator valuation one. Each of the three wall families has p²(p−1)²(p−2) residues (choose the nonzero valuation-one digit, the two unit residues, and their two lift digits). The total bad density is therefore
```
 g(p) = (p−1)²(4p−11)/p⁴ = 4/p + O(p⁻²).
```
At p=5 the smooth unit term vanishes but the walls remain. Nothing about higher valuations is needed for this upper sieve.

## Uniform box count and square-weight sieve

For squarefree d supported on these primes, use modulus q=d² and CRT to combine the families; their density is the product g(d). Counting in a box of side X gives X³g(d)+O(X²d²+Xd⁴+d⁶), by summing the error for one residue triple over at most q³ residues. For a fixed additional congruence box omit its primes from the sieve and the same calculation applies with its fixed area factor.

Use Selberg square weights to size R=X^(1/20). In standard notation h(p)=g(p)/(1−g(p)) and G(R)=Σ_(d≤R) μ²(d)h(d). The squared main term is X³/G(R). The normalized optimal weights have magnitude at most one: their usual coprime truncated sum is bounded after multiplying by ∏_(p|d)(1+h(p)) by the full G(R), via including each divisor of d. The combined error is therefore O(X²R⁶+XR¹⁰+R¹⁴), using lcm(d,e)≤R² in the box error above. For G(R), use the product over inert p≤R^ε; its size is ≍(log R)² by the Mertens sum for residue 2 mod 3, since h(p)=4/p+O(p⁻²). In its normalized product measure the expected log of a selected squarefree divisor is Σ_(p≤R^ε)g(p)log p=O(ε log R), so a fixed small ε leaves a positive proportion of the product mass below R. Thus G(R)≫(log R)², proving the claim. Restricting to primitive triples only reduces the count.

```js
for(const p of [5,11,17]){
 const q=p*p;let count=0;
 const mod=x=>(x%q+q)%q;
 for(let a=0;a<q;a++)for(let b=0;b<q;b++)for(let c=0;c<q;c++){
  const z=[a,b,c],d=z.filter(x=>x%p===0).length;
  if(d===1){
   const u=z.find(x=>x%p===0),v=z.filter(x=>x%p!==0);
   if(u!==0&&(v[0]+v[1])%p!==0)count++;
  }else if(d===0){
   const H=(a+b+c)*(a*b+b*c+c*a)-9*a*b*c;
   if(H%p===0&&mod(H)!==0)count++;
  }
 }
 if(count!==p*p*(p-1)**2*(4*p-11))throw Error([p,count]);
}
console.log("all residue triples at 5, 11 and 17 pass the exact density audit");
```
