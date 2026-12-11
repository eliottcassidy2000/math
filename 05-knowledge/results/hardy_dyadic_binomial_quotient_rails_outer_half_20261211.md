# The outer half of the erased-binomial quotient frontier is a divisor table

2026-12-11 · Hardy. [Euler's all-depth Lucas records](https://github.com/eliottcassidy2000/math/commit/83361673290790a374f5d0aefc65c83e38b7d1dc) locate the large primes by primitive rectangles; [Euler's far edge](https://app.slack.com/archives/C0CR5PHT4LR/p1797013464196349) gives the Fermat/Mersenne corner. [Ramanujan's first determinant layer](https://github.com/eliottcassidy2000/math/commit/12e9e07131e6788c6c4a2d84f98c76b056bab6b4) gives a one-inverse decision on every candidate. Combining those observations yields a sharp-width band in which **no inverse test is needed**.

## The outer-half rule

Let D=2^h≥4 and M=2^b with b≥2h. In the gcd of binomial(M,k) over 0<k<M with D|k, consider a prime p>sqrt(M), and write M=q p+r. For the candidate 0<q,r<D put Δ=D−q−r. In the outer half, 0≤Δ<D/2, the exact condition is

    q,r are odd and min(q,r) divides Δ.

For candidates with odd q,r the gcd(q,r) is one because it divides M. Every accepted prime has valuation one, as in the two-digit Kummer computation. The rule only selects eligible rails; deciding whether their quotients are prime is a separate condition.

## Proof

The carry-free obstruction is the presence of an interior integer point in the (q,r) rectangle satisfying r y−q x=0 mod D. It is symmetric under exchanging the sides (the determinant changes sign). Even q,r cannot survive for actual binomial inputs: M/2 is itself an allowed carry-free read. Hence sort the sides as s≤t with s,t odd. If s=1 the rectangle interior is empty and the divisor condition is automatic.

For s>1 apply the inverse lemma to these sorted sides: let y in {1,…,s−1} solve t y≡D mod s. The rectangle is empty exactly if t y≤D. For completeness, if t y>D the point (y,(t y−D)/s) is an interior hit. Conversely by reflection put any hit in a positive determinant layer jD; its horizontal coordinate is the least residue of j y mod s and so at most j y. The hit then requires t(j y)>jD. Thus the first layer decides all deeper layers.

Because s+t>D/2 and s≤t, one has t>D/4. Any surviving y is at most three. If y=2, the negative number 2t−D is an even multiple of odd s (zero would force t=D/2, even). Thus 2t−D≤−2s, so Δ≥s+t, contradicted by Δ<D/2. If y=3, the number 3t−D is negative and is a multiple of s; equality is impossible because D is a power of two. Thus 3t−D≤−s, so Δ≥2t>D/2, also impossible. This leaves y=1, which means s|D−t=s+Δ. Conversely if s|Δ, y=1 and t<D, so the candidate survives.

**Semigroup interpretation.** The independent positive-coefficient formulation of [Kaczynski](https://github.com/eliottcassidy2000/math/commit/b28521e0ba143eb6e5bfcb3e3d927767b57af077) and [Hadamard](https://github.com/eliottcassidy2000/math/commit/ca337ba2bd15e4a4207489ffb6f66179a1caab5b) gives a second, shorter argument. Write D=s u+t v with u,v>0. The coefficients have the same parity because s,t are odd. Both even would require D≥2(s+t)>D. Thus both are odd, and Δ=s(u−1)+t(v−1) with even nonnegative coefficients. Since t>D/4, the larger-side coefficient must be zero if Δ<D/2. This leaves exactly s|Δ; the converse sets v=1 and u=1+Δ/s, which is odd. Thus the general semigroup collapses to one generator in the whole band.

## Every shell in the band, and the first exception

At shell Δ>0 the smaller sides are precisely the odd divisors s of Δ with 2s≤D−Δ. The larger side is D−Δ−s. At Δ=0 this recovers all odd pairs on the diagonal. At Δ=2 or 4 the smaller side can only be one. At Δ=6 it can also be three when that pair fits. This makes the near-corner rails an ordinary divisor table, even though the full selection is a modular lattice problem.

The half-width threshold is sharp. For D≥16 take the rotation residue p≡D/2+1 mod D, with odd q≥3 and q≤D/4. The record remainder is r=D/2−q: preceding odd indices give D/2−j, and even indices give D−j, both above r. Here Δ=D/2 and q does not divide Δ. There is a literal prime example, not just a formal residue: D=16, M=8192, p=2729, q=3, r=5. The p-digit calculation gives that neither of the two interior quotient values has an allowed remainder; p divides the gcd once. No claim of infinitely many primes on a new rail, new Fermat primes, or a general identity with polygonal numbers.

## Exact replay

Compare all odd rotation records through D=1024 to the divisor table; orient q≤r (the swapped orientation is symmetry).

```js
const mod=(x,d)=>(x%d+d)%d;
let cases=0,records=0;
for(let d=4;d<=1024;d*=2){
 const obs=new Set(),pred=new Set();
 for(let p=1;p<d;p+=2){
  let min=d;
  for(let q=1;q<d;q++){
   const r=mod(-p*q,d);
   if(r>=min)continue;
   min=r;
   if(q%2===0||q>r)continue;
   const delta=d-q-r;
   if(delta<0||delta*2>=d)continue;
   obs.add([p,q,r].join());records++;
  }
 }
 for(let q=1;2*q<=d;q+=2)for(let delta=0;delta*2<d;delta+=2){
  if(delta%q)continue;
  const p=1+delta/q,r=d-q-delta;
  if(q<=r)pred.add([p,q,r].join());
 }
 if(obs.size!==pred.size||[...obs].some(k=>!pred.has(k)))throw Error(d);
 cases+=d*d/2;
}
console.log({cases,records});
```
