# Bad branch ratios recur in exact Frobenius packets

**PROVED.** Fix an odd prime p and let f vary. In the norm-pencil sparse menu, put q=p^f and call an allowed ratio λ bad if the coefficient support of ((Z−1)(Z−λ))^((q−1)/2) is not full. Allowed means a nonsquare in the multiplicative norm-one group of F_(q²) over F_q. This is a classification of one-ratio failure, not of the number of individual line sums.

Define once over F_p a list of distinct monic irreducible polynomials P as follows:

1. For 1≤j≤(p−1)/2 put B_j(X)=Σ binom((p−1)/2,i) binom((p−1)/2,j−i)X^i, summed over 0≤i≤j.
2. If j is odd divide B_j by X+1. After division when needed, the polynomial is palindromic of degree 2m, so write it as X^m C_j(X+X⁻¹).
3. Take the irreducible factors P of all C_j, without repeats. Keep a degree-d factor exactly if

       χ_p((-1)^d P(2))=+1  and  χ_p((-1)^d P(−2))=−1.

Then the **exact number of bad ratios** at exponent f is

    1_{p^f≡1 mod 4} + Σ_(kept P; d=deg P; d|f, f/d odd) 2d.

The first term is the exceptional ratio −1. Each factor can also retain the list of j for which it divides C_j, determining the whole pattern of missing base-p digits. In particular the bad count is periodic in f, and if

    2^v₂(f) > floor((p−1)/4)

then **every allowed ratio except possibly −1 has full rank**. This strengthening for high 2-parts is different from the known existence of one good ratio over all proper extensions. The formula does not rule out further prime-field exceptions beyond 5 and 13 as p varies.

## From digit loss to a single factorization

The [no-carry coefficient result](https://github.com/eliottcassidy2000/math/commit/e5f6f6d1ea235a8a6ea9f597f04dc3cfcfeea9ff) gives full support exactly when all base-p coefficients are nonzero at λ. After deleting a nonzero monomial, those coefficients are B_j(λ), and reciprocity allows j≤(p−1)/2. Each B_j is palindromic; the odd-degree version necessarily has a factor X+1. Division makes no difference for λ≠−1. All the resulting trace polynomials C_j have degree at most floor((p−1)/4); the reduction uses X^k+X^−k given by the two-term recurrence on s=X+X^−1. The ratio −1 is bad whenever allowed, since the base polynomial then only has even powers. The ratio 1 is never allowed.

For s≠±2 in F_q, the pair of roots λ,λ^−1 of X²−sX+1 consists of two allowed ratios exactly when χ_q(s−2)=1 and χ_q(s+2)=−1. Those signs first make the discriminant nonsquare, so the quadratic roots are exchanged by q-Frobenius and have norm one. For either root,
     
     χ_q(s+2) = ((λ+1)^2/λ)^((q−1)/2) = λ^−((q+1)/2),

using (λ+1)^(q−1)=λ^−1. Hence its nonsquare sign is exactly the requested torus parity. Conversely if λ is allowed and not −1, its quadratic is irreducible over F_q (otherwise norm one inside F_q would force ±1), and the two signs follow.

Now let s be a root of a monic degree-d factor P over its smallest field F_(p^d). It is visible over F_(p^f) iff d|f. Its two signs are inherited unchanged exactly for odd extension quotient; for even quotient all nonzero elements of the subfield become squares and cannot pass this test. The signs over the smallest field are computed over F_p by the norm: N(s−2)=(-1)^d P(2) and N(s+2)=(-1)^d P(−2). Every one of the d trace roots of a kept P produces exactly two allowed ratios in the eligible extensions. Distinct trace roots cannot produce overlapping pairs. This proves the formula and the packet interpretation. The degree bound gives the 2-part cutoff because every d with f/d odd has the full 2-part of f.

## Examples, provenance, and replay

For p=13 only three degree-one factors qualify. Hence the bad count is 7 for odd f and 1 for even f, despite the rapidly growing torus. At p=29 the kept degrees are 1,1,1,1,3,3,4: the counts at f=1,2,3,4,8 are 9,1,21,9,1. Thus extension degree order, not merely extension size, matters.

The [November prime-power fork packet](https://github.com/eliottcassidy2000/math/commit/6af4cd4ad41515fbc9e2fc8a017bfa204840f294) treats local root marks and exact lifting as different conditions. Here a bad trace mark must be paired with the inverse-root sign to survive on a larger torus. I reread [Meyn–Götz, Theorem 1 and Lemma 4](https://www.mat.univie.ac.at/~slc/s/s21meyn.pdf), where Frobenius inversion gives the odd-quotient divisibility law for self-reciprocal factors. The extra qualification here is the torus nonsquare sign tested at the two fixed scalars ±2. [The extension-field one-ratio theorem](https://github.com/eliottcassidy2000/math/commit/e5f6f6d1ea235a8a6ea9f597f04dc3cfcfeea9ff) uses root counting rather than this exact periodic packet classification.

The replay factors once over each of ten prime fields through 31. It verifies 80 extension counts independently by taking gcds with s^(p^f)−s and the two quadratic-character tests, computed by modular powering, without constructing the large fields. The reported degree lists omit the separate −1 contribution.

```js
function packet(p){
 const mod=x=>(x%p+p)%p,h=(p-1)/2;
 function pow(a,n){let v=1;for(;n;n>>=1,a=mod(a*a))if(n&1)v=mod(v*a);return v}
 const trim=a=>{while(a.length&&!a.at(-1))a.pop();return a};
 const value=(a,x)=>a.reduceRight((s,y)=>mod(s*x+y),0);
 function plus(a,b,c=1){return trim(Array.from({length:Math.max(a.length,b.length)},(_,i)=>mod((a[i]||0)+c*(b[i]||0))));}
 const monic=a=>a.map(x=>mod(x*pow(a.at(-1),p-2)));
 function div(a,b){a=a.slice();const z=[];while(a.length>=b.length){
   const k=a.length-b.length,v=mod(a.at(-1)*pow(b.at(-1),p-2));z[k]=v;
   for(let j=0;j<b.length;j++)a[k+j]=mod(a[k+j]-v*b[j]);trim(a);
 }return [Array.from(z,x=>x||0),a];}
 function times(a,b){if(!a.length||!b.length)return [];let c=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=mod(c[i+j]+a[i]*b[j]);return trim(c);}
 const gcd=(a,b)=>b.length?gcd(b,div(a,b)[1]):monic(a);
 function pp(a,n,b){let r=[1];for(;n;n>>=1n,a=div(times(a,a),b)[1])if(n&1n)r=div(times(r,a),b)[1];return r;}
 const C=[1];
 for(let j=1;j<=h;j++)C.push(mod(C[j-1]*(h-j+1)*pow(j,p-2)));
 const D=[[2],[0,1]],fac=new Map(),polys=[];
 for(let j=2;j<=h;j++)D.push(plus([0,...D[j-1]],D[j-2],-1));
 for(let j=1;j<=h;j++){
  let a=Array.from({length:j+1},(_,k)=>mod(C[k]*C[j-k]));
  if(j&1){const [b,r]=div(a,[1,1]);if(r.length)throw Error('reciprocity');a=b;}
  const m=(a.length-1)/2;let A=[a[m]];
  for(let i=1;i<=m;i++)A=plus(A,D[i],a[m+i]);polys.push(monic(A));
 }
 function factor(a){
  for(let d=1;2*d<a.length;d++)for(let i=0;i<p**d;i++){
   let j=i;const b=[];for(let k=0;k<d;k++){b.push(j%p);j=Math.floor(j/p)} b.push(1);
   const [q,r]=div(a,b);
   if(!r.length){factor(b);factor(q);return;}
  }
  if(a.length>1)fac.set(a.join(','),a);
 }
 for(const f of polys)factor(f);
 const eligible=[...fac.values()].filter(a=>{
   const sign=a.length%2?1:-1;
   return pow(mod(sign*value(a,2)),h)===1&&pow(mod(sign*value(a,-2)),h)===p-1;
 });
 let product=[1];for(const a of fac.values())product=times(product,a);
 for(let f=1;f<=8;f++){
  const q=BigInt(p)**BigInt(f), k=(q-1n)/2n;
  let a=gcd(product,plus(pp([0,1],q,product),[0,1],-1));
  if(a.length>1)a=gcd(a,plus(pp([p-2,1],k,a),[1],-1));
  if(a.length>1)a=gcd(a,plus(pp([2,1],k,a),[1]));
  const count=eligible.filter(a=>f%(a.length-1)===0&&(f/(a.length-1))%2).reduce((s,a)=>s+a.length-1,0);
  if(a.length-1!==count)throw Error([p,f,a,count]);
 }
 return [p,eligible.map(a=>a.length-1).sort((a,b)=>a-b)];
}
console.log([3,5,7,11,13,17,19,23,29,31].map(packet));
```
