# Two mandatory Gilbreath product addresses plus unsigned boundary data

This extends [the full-guard first-hit collision](https://github.com/eliottcassidy2000/math/blob/e8847c7d129d9f3cb0c5506662ddca5158661ffd/research/gilbreath-mandatory-address-first-unsigned-boundary-collision.md) and the [conditioned entropy cutoff](https://github.com/eliottcassidy2000/math/blob/2334c0beda2eafe5f505c7cce6974f3830e4b4ab/research/gilbreath-four-distinct-address-entropy-ceiling-150.md). Work in the prepared binary-mask model, not consecutive-prime realizations.

## An explicit collision surviving the repaired guard and both boundary stops

Use width 47, indexing 0 through 46 from the small-factor end. Compare
`A={1,17,19,43,45}` and `B={1,14,31,32,45}`. For row a, an included bit contributes `4i+a` unless excluded by its guard. The three-exclusion bank (row 2 excludes 7; row 4 excludes 3 and 11) gives the exact common products 1,037,443,680 and 1,492,254,720 on its mandatory rows 2 and 4. No excluded site occurs in either mask.

The unsigned-difference boundary in each direction begins 0,1,0 on both masks, so each first positive hit and first drop have the same depth and height. The terminal apex is also 0 on both. The first distinguishing boundary depths are 14 from the small end and 3 from the large end (initial row at depth 0). Exact replay:

```js
const A=[1,17,19,43,45], B=[1,14,31,32,45];
for(const [a,target] of [[2,1037443680n],[4,1492254720n]]) {
 const omitted=a===2?[7]:[3,11];
 const product=S=>S.reduce((v,i)=>v*BigInt(omitted.includes(i)?1:4*i+a),1n);
 if(product(A)!==target||product(B)!==target)throw Error('product');
}
function edge(S,rev){
 let x=Array.from({length:47},(_,i)=>+S.includes(rev?46-i:i)), r=[];
 while(x.length){r.push(x[0]);x=x.slice(1).map((y,i)=>Math.abs(y-x[i]));}return r;
}
for(const [rev,k] of [[false,14],[true,3]]){
 const a=edge(A,rev),b=edge(B,rev);
 if(a.slice(0,3).join('')!=='010'||b.slice(0,3).join('')!=='010'
 ||a.at(-1)!==0||b.at(-1)!==0||a.findIndex((x,i)=>x!==b[i])!==k)
  throw Error('boundary');
}
```

## At width 200, no choice of guards works on this pair, even with 64 extra symbols

Freeze the three sites at either end to 010, fix all other inactive bits to zero, and vary the 101 fair independent bits with `i=m−1`, `4≤m≤197`, largest prime factors of `2m−1` and `m` at most 83 and 47 respectively. Every word in this family has the same first hit and drop on both boundaries. The endpoint stipulation fixes these observations once and for all, so they incur no entropy cost. The exact certificate below bounds the **sum of the individual row entropies** by strictly less than 95 bits. Each guard removes independent summands from that row's valuation vector; its joint entropy cannot increase. We do not assert that arbitrary independent row guards decrease the joint entropy of the *pair*; the proof uses subadditivity between the two rows instead.

Consequently any *further* observation with at most 64 possible joint outcomes, even one deliberately chosen as a function of those products, yields entropy strictly less than `95+6=101`. It cannot distinguish all the words. This can, for instance, include any six named binary apex reads, or any six adaptively chosen binary reads with the choice of queries determined by the preceding reports. This is an all-guard statement about the specified pair and bounded auxiliary information, not a classification of every five-read error-correcting bank.

The upper bound on each unguarded row is H(v2)+sum H(vp|v2). The code uses integer subset-sum counts and floors of 64 log2(c), obtained exactly from the bit length of c^64.

```js
function fact(n) {
 const a=[]; for(let p=2;p<=n;p++)while(n%p===0){a.push(p);n/=p;}return a;
}
const G=[[],[]];
for(let m=4;m<=197;m++){
 const a=fact(2*m-1),b=fact(m);
 if((a.at(-1)??1)>83||(b.at(-1)??1)>47)continue;
 for(const [j,F] of [[0,[2,...a]],[1,[2,2,...b]]]){
  const v=new Map();for(const p of F)v.set(p,(v.get(p)??0)+1);
  G[j].push(v);
 }
}
const K=G[0].length, U=64n*(1n<<BigInt(K)), cache=new Map();
function interval(A,B){
 const L=1+B.reduce((a,b)=>a+b,0);
 let C=[1n],k=0;
 for(let i=0;i<A.length;i++){
  const w=A[i]*L+B[i];if(!w)continue;k++;
  const D=Array(C.length+w).fill(0n);
  for(let i=0;i<C.length;i++)if(C[i]){D[i]+=C[i];D[i+w]+=C[i];}
  C=D;
 }
 let t=0n;
 for(const c of C)if(c){
  if(!cache.has(c))cache.set(c,BigInt((c**64n).toString(2).length-1));
  t+=c*cache.get(c);
 }
 const upper=BigInt(k)*U-(t<<BigInt(K-k));
 return [upper-(U/64n),upper];
}
let total=0n;
for(const V of G){
 const A=V.map(v=>v.get(2));
 const P=[...new Set(V.flatMap(v=>[...v.keys()]))].filter(p=>p!==2);
 const [lo]=interval(A,A.map(()=>0));
 for(const p of P)total+=interval(A,V.map(v=>v.get(p)??0))[1];
 total-=BigInt(P.length-1)*lo;
}
if(K!==101||total>=95n*U)throw Error('width-200 certificate');
```

## Marked lattice interpretation

The two product rows, after prime valuation, are integer linear maps on support vectors. At binary input, unsigned differences are XOR; the apex at depth d is the linear mod-2 reading with coefficients binomial(d,i) mod 2. More generally, prescribe any named set of apices and take the kernel of their binary rows *on the integral valuation kernel*. The combined reads on a subcube are injective precisely when this common kernel has no nonzero ternary vector supported on its free sites: any collision gives such a vector, and the positive and negative supports of any such vector realize a collision after inserting the common fixed bits. Thus the exact reading problem retains the marked integral lattice, not just its rank or its separate reductions. This is a finite overlap model for reconstruction; it is not global Frobenius descent or a proof of Gilbreath.
