# Every restarted Pascal charge has a polynomial-time weighted decoder

The [near-dyadic path reduction](https://github.com/eliottcassidy2000/math/blob/a6efac433e0f71c5a1363a280dc79bed5bebceda/research/euclid-gilbreath-near-dyadic-distance-path-syndrome.md) and [Weil's folded dual-bank decoder](https://github.com/eliottcassidy2000/math/blob/cc149613790b6b8342e6391a2ee4f5b1abfee628/research/weil-gilbreath-near-dyadic-seam-alias-and-dual-decoder.md) expose the cyclic difference operator. A direct decode of its homogeneous kernel removes **all** exponential work, at **every distance j**, not just near dyadic powers. For s source bits and a report of length T=s+j with arbitrary nonnegative local weights (or any specified pair of costs per bit), the exact minimum charge takes O(T+s log(2+s)) operations and O(T) space.

## 1. Separate one forced report from a periodic homogeneous word

Let Δ y_i=y_i+y_(i+1), over F₂. In the restarted window model the report satisfies Δ^j y_i=t_i for 0≤i<s. When j=0 the entire report is forced. Otherwise choose y_0=…=y_(j−1)=0 and solve the pivots forward, obtaining a particular solution y*. Its tail of length s is computed fast: the truncated polynomial of that tail is (1+X)^(-j) t(X) modulo X^s, since multiplying the whole report polynomial by (1+X)^j gives the prescribed coefficients at degrees j,…,j+s−1. The inverse power can be replaced by the nonnegative exponent (−j) mod D, D the next power of two at least s, because (1+X)^D=1 mod X^s. One descending shift-XOR pass per nonzero exponent bit costs O(s log(2+s)).

Every remaining solution is y* plus a homogeneous word with Δ^j=0. Each finite homogeneous word extends uniquely forward using its first j bits. For p the next power of two at least j, Δ^p=1+S^p annihilates every extension, where S is the forward shift. Thus every homogeneous solution is p-periodic. Conversely any cyclic p-bit word in ker Δ^j restricts to a homogeneous solution. Swap the two physical report costs wherever y* is 1, then add the costs of positions with the same residue mod p. This pays the full arbitrary weighted physical price, including when some residues have no observed positions.

## 2. Weighted kernel solve by opposite halves

For a cyclic dyadic length n write H=n/2 and let A_i,B_i be the costs of choosing 0 or 1. Solve ker Δ^a, 0≤a≤n. At a=0 the unique word is zero; at a=n every bit can be chosen independently.

- If a≤H, Δ^H must vanish, so opposite halves are equal. Replace their paired costs by (A_i+A_(i+H), B_i+B_(i+H)), and solve ker Δ^a on H bits.
- If a>H, take the XOR of the opposite halves. This is Δ^H of the original word, so this H-bit XOR word must lie in ker Δ^(a−H). For each prescribed XOR bit its two physical bits can be optimized independently of all other pairs: at XOR 0 take min(A_i+A_(i+H), B_i+B_(i+H)); at XOR 1 take min(A_i+B_(i+H), B_i+A_(i+H)). Recurse with those two costs.

Each converse is exact: all equal-half lifts are allowed in the first case and all coordinatewise XOR lifts are allowed in the second. There is only **one** half-length subproblem per level. The geometric work sum is O(p)=O(T), and the final minimum telescopes back up. Crucially the first pair is i with i+H, not adjacent natural-order residues; a heap implementation must use bit-reversed leaves. This mechanism also computes the homogeneous part of Weil’s shorter folded seams without enumerating either free assignments or syndromes.

## Incremental pricing for a known window source

Once the particular report is precomputed, additional physical report prices only modify one residue cost pair. Keep the same opposite-half reduction as a fixed binary tree until the exponent becomes 0 or the current octave length. At that level the remaining coordinates are independent (forced zero in the former case); sum their cheapest admissible prices. A new report cost touches one leaf and one node per level, giving O(log(2+j)) time per price insertion or replacement. Thus after the source transform, prefix-by-prefix updates need no repeated min-plus bank scan. This is a charge oracle, not on its own a new cooling deadline or a prime-wall proof.

## Replay

The following tests 67,452 genuinely weighted syndromes against direct minimization, over every distance from 0 to 65, including non-near-dyadic distances.

```js
function shift(a,e) {
 const b=Uint8Array.from(a);
 for(let k=1;e;k*=2,e=Math.floor(e/2))if(e%2)for(let i=b.length-1;i>=k;i--)b[i]^=b[i-k];
 return b;
}
function homogeneous(P,Q,k){
 const n=P.length;
 if(k===0)return P.reduce((a,b)=>a+b,0);
 if(k===n)return P.reduce((a,b,i)=>a+Math.min(b,Q[i]),0);
 const d=n/2,A=[],B=[];
 for(let i=0;i<d;i++){
  if(k<=d){A[i]=P[i]+P[i+d];B[i]=Q[i]+Q[i+d];}
  else{A[i]=Math.min(P[i]+P[i+d],Q[i]+Q[i+d]);B[i]=Math.min(P[i]+Q[i+d],Q[i]+P[i+d]);}
 }
 return homogeneous(A,B,k<=d?k:k-d);
}
function lane(P,Q,a,t){
 const h=t.length,v=P.length;
 if(!h)return P.reduce((z,p,i)=>z+Math.min(p,Q[i]),0);
 if(!a)return P.reduce((z,p,i)=>z+(i<h?(t[i]?Q[i]:p):Math.min(p,Q[i])),0);
 let d=1,D=1;while(d<a)d*=2;while(D<h)D*=2;
 const b=shift(t,(D-a%D)%D),A=new Array(d).fill(0),B=A.slice();let rest=0;
 for(let i=0;i<v;i++){
  if(i>=h+a){rest+=Math.min(P[i],Q[i]);continue;}
  const j=i%d, x=i<a?0:b[i-a];
  A[j]+=x?Q[i]:P[i];B[j]+=x?P[i]:Q[i];
 }
 return rest+homogeneous(A,B,a);
}
function direct(j,z,w){return lane(new Float64Array(w.length),Float64Array.from(w),j,z);}
function brute(M,c,s,w){
 const j=M-c,T=j+s,L=1<<s;let v=new Float64Array(L).fill(Infinity);v[0]=0;
 for(let i=0;i<T;i++){
  let a=0;for(let r=0;r<s;r++){const m=i-r;if(m>=0&&m<=j&&(m&~j)===0)a|=1<<r;}
  const q=v.slice();for(let k=0;k<L;k++)q[k]=Math.min(v[k],v[k^a]+w[i]);v=q;
 }
 return v;
}
let checked=0;for(let j=0;j<=65;j++)for(let s=1;s<=9;s++){
 const w=Array.from({length:j+s},(_,i)=>(7*i*i+2*j*i+3*s+1)%19);
 const v=brute(j+1,1,s,w);for(let z=0;z<v.length;z++){
  const bits=Array.from({length:s},(_,i)=>z>>i&1);
  if(direct(j,bits,w)!==v[z])throw Error([j,s,z]);checked++;
 }
}
if(checked!==67452)throw Error(checked);
```
