# Mixed-depth Smith repair as an exact quotient-type chain

The [uniform weak-depth law](https://github.com/eliottcassidy2000/math/blob/97626885054626ad94839d32477f6864e7b25d40/research/absolute-shtuka-nested-completion-uniform-tail-smith-law.md) handles arbitrary marked offsets in one rectangular coset. There is another regime in which both the deep invariant factors and weak entry depths may vary arbitrarily: the zero residual coset regime. In the notation of [the locked completion model](https://github.com/eliottcassidy2000/math/blob/b0fcba609a271872c4a6a5c47c207f1ba9ae0340/research/absolute-shtuka-nested-lattice-completion-obstruction-module.md), require c_j∈π^(b_j)M for every j, where M is the finite deep quotient. This is exactly the regime in which at least one first completion has no lock penalty. The residual columns are then independent uniform vectors in π^(b_j)M.

**Claim.** The distribution of the full obstruction length is an exact Markov chain on quotient Smith types. The transitions for different weak depths commute. In particular the joint price can be computed without enumerating subgroups or full matrices.

After sampling some columns, let I be their span and Q=M/I. A later independent column of depth b maps onto the subgroup π^bQ, and all its fibers have the same size. Hence its image is uniform there even conditional on the exact past. The next quotient is Q/<v>. Its law depends only on the abstract type Q and b. Mutating the order of any two independent sampled columns leaves the final span unchanged sample by sample; this proves commutation of the transition kernels, for every starting type. At the end the excess cost is length(M)−length(Q).

### Explicit one-column kernel

Write Q=⊕_i R/(π^(λ_i)) with λ_i in nondecreasing order, and set B_i=min(b,λ_i). For residue field cardinality q, coordinates of v are independent and their valuations t_i (set t_i=λ_i for zero) obey
```
P(t_i=λ_i) = q^(−(λ_i−B_i));
P(t_i=j)   = (1−q⁻¹) q^(−(j−B_i))   for B_i≤j<λ_i.
```
To get the new type, set d_0=0 and
```
d_k = min( sum of k smallest λ_i,
           min_i[t_i + sum of k−1 smallest λ_j with j≠i] ).
```
The new valuations are d_k−d_(k−1), dropping zeros. Indeed Q/<v> is presented by the diagonal relations with one appended column v. Any nonzero k-minor either uses only diagonal entries or uses one coordinate of that new column times k−1 selected diagonal entries. Each candidate in the displayed minimum is attained by a corresponding minor (zero coordinates may be treated as π^λ_i without changing the presentation). Thus the minima are exact determinantal valuations.

Repeated equal λ_i require just the minimum coordinate valuation in the group. For multiplicity r the tail P(min t_i≥j)=q^(−r(j−B_i)) on B_i≤j≤λ_i. Therefore the transition sum can be compressed by equal-exponent groups rather than ranging over every coordinate separately. No polynomial bound in the number of different exponent groups is claimed.

For M=Z/2⊕Z/4 and depths 0,1, final quotient types (1),(1,1),(1,2),(2) have probabilities 10/16,3/16,1/16,2/16. In particular the length loss is 2,1,0 with probabilities 10/16,5/16,1/16. Both depth orders give the same answer.

### Why arbitrary nonzero centers need more than type

Over M=F_q² let the first column be uniform, then take a second column with depth 1 and fixed center e₁. Condition on the first image being a line. Quotient type is always (1). But the second column is zero in the quotient if the first line is <e₁>, and nonzero otherwise. For nonzero affine offsets the future center in the quotient is data: its type alone is not enough. This distinction concerns lattice repair, not Frobenius descent.

### Exact small replay

```js

function type(lam,v){
 let old=0; const out=[];
 for(let k=1;k<=lam.length;k++){
  let best=lam.slice(0,k).reduce((s,x)=>s+x,0);
  for(let j=0;j<lam.length;j++){
   let c=v[j]+lam.filter((_,i)=>i!==j).slice(0,k-1).reduce((s,x)=>s+x,0);
   best=Math.min(best,c);
  }
  out.push(best-old);old=best;
 }
 return out.filter(Boolean);
}
function tr(lam,b,q){
 let res=new Map();
 function visit(v,w){if(v.length===lam.length){
   let key=type(lam,v).join(',');res.set(key,(res.get(key)??0)+w);return;}
  let L=lam[v.length],B=Math.min(b,L),den=q**(L-B);
  for(let x=B;x<=L;x++)visit([...v,x],w*(x===L?1:(q-1)*q**(L-x-1))/den);
 }
 visit([],1);return res;
}
function seq(lam,bs,q){
 let r=new Map([[lam.join(','),1]]);
 for(const b of bs){let s=new Map();for(const [a,p] of r)for(const [v,h] of tr(a?a.split(',').map(Number):[],b,q))s.set(v,(s.get(v)??0)+p*h);r=s;}
 return [...r].sort();
}
function brute(bs){
 const S=Array.from({length:8},(_,i)=>[i%2,Math.floor(i/2)]), H=new Map();
 const ix=(x,y)=>x%2+2*(y%4);
 for(const a of S.filter(([x,y])=>(bs[0]===0||!x&&y%2===0)))
 for(const b of S.filter(([x,y])=>(bs[1]===0||!x&&y%2===0))){
  const im=new Set();for(let i=0;i<4;i++)for(let j=0;j<4;j++)im.add(ix(i*a[0]+j*b[0],i*a[1]+j*b[1]));
  const ord=8/im.size,cyc=ord!==4||S.some(([x,y])=>!im.has(ix(2*x,2*y)));
  const k=ord===1?'':ord===2?'1':ord===4?(cyc?'2':'1,1'):'1,2';H.set(k,(H.get(k)??0)+1/16);
 }
 return [...H].sort();
}
const a=seq([1,2],[0,1],2),b=seq([1,2],[1,0],2);
if(JSON.stringify(a)!==JSON.stringify(b)||JSON.stringify(a)!==JSON.stringify(brute([0,1])))throw Error('mixed quotient');

```
