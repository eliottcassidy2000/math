# All first many-way collisions after rational coatom trace erasure

Let rational Frobenius have order dividing m. Retain the rank and all divisor traces except m/p for p in the marked set S={p_1<…<p_k}. Continue the [pair threshold](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a3d78a57b3664f5a446680b12d6afa12090bf66e/sources/artin-rational-trace-erasure-rectangles-and-coatoms.md) and [triple threshold](https://github.com/eliottcassidy2000/absolute-shtuka/blob/445f1b5aa432beb1fbb970057c6e5d8b0cacc96f/sources/artin-rational-coatom-first-pair-and-triple-ranks.md). In the same **rational** sector, for every 2≤r≤k+1 the first rank allowing r distinct local factors in one fiber is
```
N_r = m (1 − 1/(p_1 p_2 … p_(r−1))).
```
No fiber below rank m contains more than k+1 factors. At N_r there is exactly one r-way fiber if r=2 or 2∉S, and exactly two if r≥3 and 2∈S. For m=30 and all three coatoms erased, the pair, triple and quadruple thresholds are **15, 25, 29**. This is not the exact-order promise nor a global Artin result.

## Trace fibers as integral points

In the signed permutation basis, only virtual coefficients at m/p_i and at m can be nonzero. Write the former c_i. The rank constraint gives c_m=−Σ_i c_i/p_i, so each p_i divides c_i by reducing the equation modulo p_i after clearing the denominators. Conversely these are all integral trades. Write c_i=p_i t_i.

Pass to the rational irreducibles V_e. A p_i trade has coefficient X_i(e)=p_i·1_{e|m/p_i}−1 in V_e. Weight each e|m by phi(e)/m. Then X_i are independent, have mean zero, and take values p_i−1 and −1 with probabilities 1/p_i and 1−1/p_i respectively.

For a finite set B of distinct trade vectors in Z^k, its minimal common rank is
```
m E max_{t in B} Σ_i t_i X_i .
```
Indeed the least common nonnegative envelope of the rival multiplicity vectors is the coordinatewise maximum of their negative deficits. Reflecting all trade vectors lets us write the maximum above; translating them does not affect the rank because the variables have mean zero. The minimum is attained by that integer envelope. For a pair this is m/2 times the expected absolute difference. Discarding any coordinates for a lower bound is justified by conditioning and convexity.

## Below rank m, every fiber is contained in one Hamming star

Any difference of magnitude at least two in a single axis already pays at least 2m(1−1/p_i)≥m by conditioning. After translation, the fiber lies on vertices of a binary cube. No pair can differ in three axes: condition on any three marked primes; each centered variable X_p increases in convex order with p, as is immediate from the secant slope of a convex function from −1 to p−1. This stays true after a sign change. The three smallest possible primes 2,3,5 already have
```
(1/2) E |±X_2 ±X_3 ±X_5| = 16/15
```
for all signs, by summing eight outcomes.

Translate one vertex to zero. Every other support has size one or two; two-element supports must intersect, and any singleton must belong to every two-element support. If the pairs share a common coordinate, flipping that coordinate places the family in a Hamming star, except for the full two-dimensional square when only one pair and both its singletons occur. If the pairs have no common coordinate, they are the three edges of a triangle, and the family is the four parity corners on those axes. The full square costs m(2−1/p−1/q)>m, since its envelope separates into the two axis envelopes. For the four parity corners, use the two odd prime axes. Among the pairs of corners are both a sum and a difference on those two axes, up to individual signs. One of these pairs therefore has same-sign differences, costing at least 2m(1−1/3)(1−1/5)>m. Neither exceptional family is possible below m.

## Price the star

If the center belongs to an r-point star, there are r−1 leaf axes. If it does not, discard one leaf axis by conditioning; its projected vertex becomes the center. The r−1 remaining axes give a lower bound. For a star including its center, the envelope is the maximum of zero and the signed individual X_i. Making each sign negative cannot increase the expectation: for each fixed y≥0, E max(y,X_p)≥E max(y,−X_p), checked on y≤1 and y≥1. With all signs negative the envelope is the indicator that at least one selected exponent is at the top, of expected value 1−1/product of the selected primes. The r−1 smallest primes give the minimum and the star supplies the witness.

For r≥3, if one selected odd prime had positive sign, make it the last to be flipped. The other axes' nonnegative envelope equals one with positive probability; the comparison is then strict. At p=2 either sign gives the same expectation. The primes are strictly ordered, so using a different axis set cannot attain the first rank. A star without its center is strictly more expensive: discard its *smallest* leaf prime, making the remaining product larger than the product of the r−1 smallest erased primes. Thus the minimizers have only the stated sign choices and no excess common padding. For a pair the two sign choices are the same translated two-point set. For r≥3 the star center is unique, so the two sign patterns at p=2 have distinct translate classes. They give separate fibers because a fiber of size at least r+1 cannot occur at N_r. The argument with r=k+2 gives the star-size obstruction below rank m.

## Exact direct replay

```js
const census=function census(m,E){
 const gcd=(a,b)=>b?gcd(b,a%b):a, phi=n=>Array.from({length:n},(_,i)=>i).filter(x=>gcd(x,n)===1).length;
 const mob=n=>{let k=1;for(let p=2;p<=n;p++)if(n%p===0){n/=p;k=-k;if(n%p===0)return 0;}return k;};
 const ds=Array.from({length:m},(_,i)=>i+1).filter(d=>m%d===0), v=ds.map(phi);
 const tests=ds.filter(d=>d!==m&&!E.some(p=>m/p===d)).map(d=>ds.map(f=>{const k=f/gcd(f,d);return mob(k)*phi(f)/phi(k);}));
 const first=[0], fibers=[0];
 for(let r=1;r<m;r++){
  const map=new Map();let max=0;
  function f(i,rem,t){
   if(i===v.length){if(rem)return;const key=t.join(),k=(map.get(key)??0)+1;map.set(key,k);max=Math.max(max,k);return;}
   let z=t.slice();for(let c=0;c*v[i]<=rem;c++){f(i+1,rem-c*v[i],z);z=z.map((x,j)=>x+tests[j][i]);}
  }
  f(0,r,tests.map(()=>0));if(max>E.length+1)throw Error("overfull");
  for(let j=1;j<=max;j++)if(!first[j]){first[j]=r;fibers[j]=[...map.values()].filter(k=>k>=j).length;}
 }
 let q=1;for(let j=2;j<=E.length+1;j++){q*=E[j-2];if(first[j]!==m-m/q)throw Error([m,E,j,first]);}
 const expected=E.map((p,i)=>i===0||E[0]!==2?1:2);if(fibers.slice(2).join()!==expected.join())throw Error([m,E,fibers]);return [first.slice(2),fibers.slice(2)];
};
for(const [m,E] of [[6,[2,3]],[10,[2,5]],[12,[2,3]],[15,[3,5]],[18,[2,3]],[20,[2,5]],[24,[2,3]],[30,[2,3,5]],[30,[3,5]]]){
 console.log(m,E,census(m,E));
}
for(let signs=0;signs<8;signs++){
 const p=[2,3,5];let w=0;
 for(let b=0;b<8;b++){
  let k=1,z=0;for(let i=0;i<3;i++){const high=b>>i&1,s=signs>>i&1?1:-1;
   z+=s*(high?p[i]-1:-1);k*=high?1:p[i]-1;}
  w+=k*Math.abs(z);
 }
 if(w!==64)throw Error("three-axis minimum");
}
```
