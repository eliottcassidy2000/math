# Two lower hexagonal Farey neighbors: a divisor test at fixed square-root gap

[Cauchy's quartic edge test](https://github.com/eliottcassidy2000/math/blob/dbb4448e679c66160c557e70c3455cbb6e18b4a3/research/cauchy-first-25-hexagonal-farey-square-sum-quartic-test.md) detects single edges. [Littlewood's maximum-ray criterion](https://github.com/eliottcassidy2000/math/blob/51b3e2dda5ca1a0438cf8bc34035ff036994661c/research/littlewood-hexagonal-farey-cycle-maxima-quartic-cutoff.md) detects the local fork needed by any simple cycle. Fixing the difference of its square roots turns the two-variable quartic into a divisor test. This verifies that the central norm-1/norm-3 hexagon is the only cycle through **norm 123,436,784**.

Let A be the maximal norm and B≤C<A the two smaller norms. Put A+B=k², A+C=l², g=l−k≥0, s=k+l and H=5A−k²−l²>0. The prior criterion is
`H²=4k²l²−4g² s²−15`.
Set t=2kl−H. From t(4kl−t)=4g²(4kl+g²)+15, the integer d=t−4g² is positive and
```
4kl = d + 8g² + (20g⁴+15)/d .
```
With L=4g⁴+3, substitution gives the exact outputs
```
d | L ,
s² = 9g² + d + 5L/d ,
A = g² + L/d ,
H = (5L/d−d)/2 .
```
The stronger divisibility by L, not merely 5L, comes from integrality of A. Conversely a divisor can be tested by recovering k=(s−g)/2, l=(s+g)/2, B=k²−A and C=l²−A and testing the prior norm inequalities and H>0. Both k and l are even and prime to 3. For a positive g there are at most τ(4g⁴+3) candidates, uniformly in the maximum norm. In particular k(k+g)≤5g⁴+2g²+4, since d+5L/d is maximal at d=1 on 1≤d≤L. This rules out indefinitely close (fixed-gap) square-root labels at larger forks.

The replay finds three integral square rows through g=4600: the central (g,d)=(0,1), and (6,247), (1686,17278807). The last two give H=−71 and H=−3962951, so they fail the positive branch. If g>4600 then g≥4602, and k²>A, l²<2A imply g<(√2−1)√A. Therefore A>(3+2√2)·4602²>123436784. This proves the stated norm cutoff for cycles of any length. It leaves larger cycles open.

## Standalone integer replay (Node or JavaScript)

```js
const G=4600, limit=2*G*G+1, composite=new Uint8Array(limit+1),pr=[3];
for(let p=3;p<=limit;p+=2) if(!composite[p]){
  if(p%3===1)pr.push(p);
  if(p*p<=limit)for(let j=p*p;j<=limit;j+=2*p)composite[j]=1;
}
let tested=0, squares=[], positive=[];
for(let g=0;g<=G;g+=2){
  let L=4*g**4+3, n=L, ds=[1];
  for(let p of pr){
    if(p*p>n)break;
    if(n%p===0){
      let q=1,m=ds.length;
      do{n/=p;q*=p;for(let j=0;j<m;j++)ds.push(ds[j]*q);}while(n%p===0);
    }
  }
  if(n>1){let m=ds.length;for(let j=0;j<m;j++)ds.push(ds[j]*n);}
  for(let d of ds){
    tested++;
    let s2=9*g*g+d+5*(L/d),s=Math.round(Math.sqrt(s2));
    if (!Number.isSafeInteger(s2)) throw Error("precision");
    if(s*s!==s2)continue;
    squares.push([g,d]);
    let k=(s-g)/2,l=(s+g)/2;
    if(!(k>0&&k%2===0&&l%2===0&&k%3&&l%3))continue;
    let A=g*g+L/d,B=k*k-A,C=l*l-A,H=(5*(L/d)-d)/2;
    if(B>0&&B<=C&&C<A&&H>0)positive.push([A,B,C]);
  }
}
if(tested!==30530 || JSON.stringify(squares)!=="[[0,1],[6,247],[1686,17278807]]"
 || JSON.stringify(positive)!=="[[3,1,1]]")throw Error("replay");
const g=4602n,B=123436784n;
if((B-3n*g*g)**2>=8n*g**4n)throw Error("cutoff");
```

Only 3 and primes 1 mod 3 are needed for the trial factorization: any odd prime p≠3 dividing L sees a square root of −3, namely 2g², and thus a primitive cube root from (2g²−1)/2. The positivity test is not replaced by this prime restriction.
