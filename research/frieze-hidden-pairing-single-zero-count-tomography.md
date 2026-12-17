# One exact two-port zero count determines all hidden symplectic block depths

The [two-port histogram tomography](https://github.com/eliottcassidy2000/math/blob/64e0da1ccbc434d55018d5e11a9b4fad07437532/research/frieze-higher-kernel-two-port-histogram-tomography.md) recovers the hidden alternating form using counts at every depth. With exact counts and a known prime p, **the single full-depth zero count already suffices**. This is an aggregate count of ordered pairs, not two individual queries or an efficient algorithm for computing the count from an arbitrary representation.

Let K be the finite zero-anchor fiber, with alternating form B into Z/p^e. Quotient by its radical. The quotient is an orthogonal sum of perfect planes of depths d_1,…,d_m, each with coefficient p^(e−d_i) when expressed in the target ring. This standard splitting follows directly by choosing a pair with bracket of greatest additive order p^D, where D=max d_i. The quotient has exponent p^D, since p^D kills every pairing and its radical is zero. Normalize the pair to make its bracket the chosen generator of p^(e−D)R. Its two generators have order p^D, and pairing with them proves their independence and allows unique subtraction of the two projection coefficients from any vector. Split off this plane and repeat.

Let H be the count of ordered pairs with B(x,y)=0 divided by |K|². For t≥0 let V_t=∑_i max(d_i−t,0). Then
```
H = p^(−D) + (p−1) ∑_(0≤t<D) p^(−t−1−2 V_t).
```
If the form is zero, take D=0 and H=1.

To prove it, average additive characters of the target ring. For a character indexed by an element of valuation t, the average over y is 1 on precisely the x with p^t B(x,K)=0, and 0 elsewhere. The fraction of these x is p^(−2V_t), computed on the nondegenerate quotient. There are (p−1)p^(e−t−1) character indices of valuation t<e. All indices divisible by p^D contribute the initial p^(−D).

## Why no two depth lists have the same fraction

Use the terminating base-p expansion of H. Its leading digit is 1 at exponent −D. Every remaining nonzero digit is p−1, at exponent E_t=−t−1−2V_t for t=0,…,D−1. The exponents strictly increase with t because E_(t+1)−E_t = 2 #{i:d_i>t}−1≥1 on that range. Also E_(D−1)≤−D−2. There are no digit collisions or carries. Read D off the leading exponent, sort the remaining nonzero exponents increasingly, and recover V_t=(−E_t−t−1)/2. The differences V_t−V_(t+1) are the numbers of planes deeper than t. This gives every multiplicity; |K| then gives the radical size as |K|/p^(2V_0).

As a consequence, multiplying all homogeneous prescribed-pattern counts on the recovered alternating quotient by the appropriate power of the radical size gives the corresponding counts in K. This determines the homogeneous pair-count problem on any number of labelled ports, not a marked isometry of the original frame, the group extension by its radical, or an affine fiber with nonzero anchor readings. Nor does the argument assert that one global count over a composite ring recovers its prime factors' separate fractions.

## The 1,408 versus 2,176 seam

In the [64-element same-return-group example](https://github.com/eliottcassidy2000/math/blob/23149839f91bf64f635484e832a05af0c79c2f6c/research/ramanujan-frieze-identical-smith-returns-different-higher-pairing.md), the two observed probabilities are 11/32 and 17/32. Their terminating binary expansions are .01011 and .10001. They decode to one depth-two plane and two depth-one planes, respectively, both with radical of size four. The [88 pairs in the hidden mod-4 plane](https://github.com/eliottcassidy2000/math/blob/a7d8fc7435fabd0f0b16ccd75917df3fc2063ed6/research/frieze-hidden-symplectic-plane-exact-all-port-counts.md) give the same 11/32 once normalized, as expected after removing the radical. This is an exact compressed observation, not a physical Mondrian seam.

## Replay

```js
function replay(p,e){
 const P=BigInt(p), at=new Map();let tested=0;
 function visit(a,left,least){
 const pow=j=>P**BigInt(j), sh=1+2*e*a.length;
 let N=pow(sh-(a.at(-1)??0));
 for(let j=0;j<(a.at(-1)??0);j++)N+=(P-1n)*pow(sh-j-1-2*a.reduce((s,d)=>s+Math.max(0,d-j),0));
 const signature=(N*pow(1+2*e*7-sh)).toString();
 if(at.has(signature))throw Error([a,at.get(signature)]);at.set(signature,a.join(","));tested++;
 const digs=[];for(let exp=-sh;N;exp++,N/=P){const digit=N%P;if(digit)digs.push([exp,digit]);}
 const D=-digs.pop()[0];
 const V=digs.map(([exp,digit],j)=>{if(digit!==P-1n)throw Error("digit");return (-exp-j-1)/2;});
 V.push(0);const hist=V.slice(0,-1).map((v,j)=>v-V[j+1]);
 if(D!==(a.at(-1)??0)||V.length!==D+1||hist.some((v,j)=>v!==a.filter(d=>d>j).length))throw Error("bad decoding");
 if(left)for(let t=least;t<=e;t++)visit([...a,t],left-1,t);
 }visit([],7,1);return tested;
}
const checks=[replay(2,6),replay(3,6),replay(5,5)];
function brute(p,e,ds,rad){
 const q=p**e;
 let a=[[]];for(const d of ds){let b=[];for(const t of a)for(let i=0;i<p**d;i++)for(let j=0;j<p**d;j++)b.push([...t,i,j]);a=b;}
 let count=0;for(const x of a)for(const y of a){let v=0;for(let i=0;i<ds.length;i++)v+=p**(e-ds[i])*(x[2*i]*y[2*i+1]-x[2*i+1]*y[2*i]);if(v%q===0)count++;}
 return count*rad**2;
}
if(brute(2,2,[2],4)!==1408||brute(2,2,[1,1],4)!==2176||brute(2,2,[2],1)!==88)throw Error("pair replay");
console.log(checks);
```
