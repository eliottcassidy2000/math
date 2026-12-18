# Exact critical fibers of the two-octahedron selector

The [one-slot support formula](https://github.com/eliottcassidy2000/abstract-structures/blob/a4abb5af6ce93cf1c6d84fe1847a2b1763cb3ee5/abstract-concepts/octahedral-selector-support-and-prime-gap-named-read-budget.md) distinguishes missing residues from inadequate index height. Two slots have full support, but the counts of *ordered* index pairs are not uniform. This note gives the exact prime-power counts for every p≥5, including a sharp maximal fiber once k≥4 at split primes.

## Master count

Put O(x)=(2x³+x)/3. At level p let r_p(n) count the pairs solving O(x)+O(y)=n with at least one of 6x²+1 and 6y²+1 nonzero modulo p. In computing r_p one can enumerate just the value histogram of O and subtract the critical pairs. The regular contribution at level p^k is exactly p^(k−1)r_p(n), by solving one unit-derivative coordinate at each lift.

Let c,d range over the p-adic roots of 6c²+1=0, with zero or two such roots. At k=1 simply add one for each ordered pair (c,d) whose critical value O(c)+O(d) equals n mod p. At k≥2 write T=n−O(c)−O(d) modulo p^k. The contribution of this joint residue ball is zero unless p² divides T. If it does, its contribution is
```
p² · B_(k−2)(T/p²),
```
where B_m is the binary form count below. The form is **split** if c≠d or p≡1 mod4, and **anisotropic** otherwise. There are no other exceptions. For an arbitrary tame composite modulus these exact ordered-pair counts multiply by CRT.

To prove the rule, expand O(c+u)=O(c)+2cu²(1+u/(3c)). For u∈pZ_p the unit inside parentheses has a unique square root congruent to 1 mod p. The map u→u√(1+u/(3c)) bijects this ball at each precision: the difference of its values at u and v is (u−v) times a unit congruent to 1 mod p, by subtracting the two root squares. This makes the paired readout exactly 2cU²+2dV². Opposite roots turn it into a product by the invertible sum/difference change; equal roots reduce to a unit times U²+V². Factor p out of U,V; the remaining one free top digit in each coordinate gives the factor p².

## Binary-form counts

For m=0, B_0=1. For m≥1, write v=v_p(a) when a≠0 mod p^m. Unit multipliers on the target do not affect these formulas:
```
                         a ≠ 0                              a = 0
split        (v+1)(p−1)p^(m−1)                  p^m+m(p−1)p^(m−1)
anisotropic  (p+1)p^(m−1) if v even, else 0     p^(2 floor(m/2)).
```
For the split product, sort the first coordinate by valuation. For the anisotropic norm, valuation is twice the minimum coordinate valuation. A unit target has p+1 solutions over the residue field and each solution has a unit partial derivative, giving p lifts per level. Removing the common valuation adds the free top digits and yields the displayed formula.

## Zero fiber and its exact maximum

Let χ be the quadratic character. At n=0 the base equation is the line s=0 together with the conic s²+3t²=−2, where s=x+y, t=x−y. The conic has p−χ(−3) points and meets the line in 1+χ(−6) points. If χ(−6)=−1 there are no critical balls, and the zero count at level k is p^(k−1)(2p−χ(−3)). If χ(−6)=1 there are two intersecting-branch balls, corresponding to opposite roots; they are split. In that case the exact zero count, for every k≥1, is
```
p^(k−1) [ 2k(p−1) − χ(−3) ].
```
For k≥2, every nonzero target in the same base residue has a strictly smaller count because each split product contributes strictly less for nonzero T. All other base residues have at most one critical ball, since the other critical values are the distinct nonzero ±4c/9. For k≥4 any such target contributes at most p^(k−1)[3p+p+(k−2)(p−1)], using at most three y per x for the regular count and the maximum of either binary form. This is strictly below the zero count for p≥5. Thus **zero is the unique maximal fiber for k≥4** whenever χ(−6)=1. Full support is a separate question from this logarithmic-in-modulus thickening at the maximum. It imposes no bound on the index needed to represent a prescribed integer as a sum of octahedral numbers.

## Exact replay

```js
const check=()=>{
 const mod=(x,q)=>((x%q)+q)%q,O=x=>x*(2*x*x+1)/3;
 function norm(p,m,a,split){if(!m)return 1;const q=p**m;a=mod(a,q);if(!a)return split?q+m*(p-1)*p**(m-1):p**(2*Math.floor(m/2));let v=0;while(a%p===0){a/=p;v++;}return split?(v+1)*(p-1)*p**(m-1):v%2?0:(p+1)*p**(m-1);}
 let checks=0;const ranges=[];
 for(const p of [5,7,11,13,17,19,23,29,31,37,41,43])for(let k=1;k<=(p<=19?3:2);k++){
  const q=p**k,bas=Array(q).fill(0),reg=Array(p).fill(0),ys=Array.from({length:q},(_,i)=>mod(O(i),q)),cs=[];
  for(let x=0;x<q;x++)for(let y=0;y<q;y++)bas[(ys[x]+ys[y])%q]++;
  for(let x=0;x<p;x++)for(let y=0;y<p;y++)if((6*x*x+1)%p||(6*y*y+1)%p)reg[(ys[x]+ys[y])%p]++;
  for(let x=0;x<q;x++)if((6*x*x+1)%q===0)cs.push(x);
  for(let n=0;n<q;n++){
   let got=reg[n%p]*p**(k-1);
   for(const c of cs)for(const d of cs) {
    const T=mod(n-ys[c]-ys[d],q);
    if(k===1){got+=Number(!T);continue;}
    if(T%(p*p))continue;
    // A unit multiplier does not change the valuation, hence may be omitted.
    got+=p*p*norm(p,k-2,T/(p*p),c!==d||p%4===1);
   }
   if(got!==bas[n])throw Error([p,k,n,got,bas[n]]);checks++;
  } if(k===3)ranges.push([p,bas[0]]);
 }
 return {checks,ranges};
};
console.log(check()); // 24288 residue checks
```
