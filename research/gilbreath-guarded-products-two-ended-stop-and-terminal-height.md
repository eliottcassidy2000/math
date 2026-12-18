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

## Sharp cutoff for this guarded bank with three unsigned heights at each end

The three left binary apices determine the first three raw bits, since the Pascal transform is triangular with unit diagonal; the same holds from the right. Therefore a collision through width 46 has nonzero ternary difference only at sites 3 through 42. Those same indices and factors work at width 46 for all lower widths. Row reduction modulo 1009 and enumeration of the 5 free ternary coordinates finds no nonzero candidate. Integer collisions necessarily satisfy the modular equations. This makes width **47 sharp** with those six readings, even if we also read the old final apex, as above.

There is an operational difference at that first width. In small-factor-first order, append the same bit 1 to each witness. At depth 47 the two new apex bits are respectively 0 and 1, by the odd binomial coefficients at that depth. Hence the old exact products, the two local stops, and the old final apex cannot even predict the effect of one append. This is the repaired-guard counterpart of the [full-guard successor alias](https://github.com/eliottcassidy2000/math/blob/49aa85ba0a2a27639297cf9ce011fc910180a7df/research/gilbreath-product-collars-future-apex-information-lower-bound.md).

```js
const p=1009, mod=x=>(x%p+p)%p, inv=[0,1];
for(let i=2;i<p;i++)inv[i]=mod(-Math.floor(p/i)*inv[p%i]);
const I=Array.from({length:40},(_,i)=>i+3), V=new Map();
for(const [j,i] of I.entries()) for(const a of [2,4]){
 let x=(a===2&&i===7||a===4&&[3,11].includes(i))?1:4*i+a;
 for(let q=2;q<=x;q++) while(x%q===0){
  const k=a+':'+q;if(!V.has(k))V.set(k,Array(I.length).fill(0));
  V.get(k)[j]++;x/=q;
 }
}
const R=[...V.values()],P=[],F=[];
for(let j=0;j<I.length;j++){
 const r=R.findIndex((v,i)=>i>=P.length&&v[j]);
 if(r<0){F.push(j);continue}
 const k=P.length;[R[k],R[r]]=[R[r],R[k]];
 const u=inv[R[k][j]];R[k]=R[k].map(x=>mod(x*u));
 for(let t=0;t<R.length;t++)if(t!==k&&R[t][j]){
  const w=R[t][j];R[t]=R[t].map((x,l)=>mod(x-w*R[k][l]));
 }
 P.push(j);
}
let visits=0;const z=Array(I.length).fill(0);
function go(k){
 if(k<F.length){for(const v of [-1,0,1]){z[F[k]]=v;go(k+1)}return;}
 visits++;
 if(!F.some(i=>z[i]))return;
 const y=P.map((_,h)=>mod(-F.reduce((v,i)=>v+R[h][i]*z[i],0)));
 if(y.every(v=>v===0||v===1||v===p-1))throw Error('relation');
}
go(0);
if(visits!==3**F.length)throw Error('missing branch');
console.log(F.length,visits);
```

## The missing bit at the first width is exactly the next apex

After the old apex is read, the only remaining signed difference, up to sign, is the one in the explicit width-47 witness. The same ternary enumeration with 41 active columns gives six free coordinates. For each candidate use the Lucas mask at depth 46 to retain only those with equal old apex. It retains exactly two oriented differences, opposites, and the Lucas mask at depth 47 is nonzero on both. Thus just **one further bit is necessary and sufficient** to reconstruct the mask at this first width, and the next apex under a prescribed append is such a bit. This certifies a repair of the whole bank, not merely a distinguisher for one exhibited pair.

```js
const p=1009, mod=x=>(x%p+p)%p, inv=[0,1];
for(let i=2;i<p;i++)inv[i]=mod(-Math.floor(p/i)*inv[p%i]);
const I=Array.from({length:41},(_,i)=>i+3), V=new Map();
for(const [j,i] of I.entries()) for(const a of [2,4]){
 let x=(a===2&&i===7||a===4&&[3,11].includes(i))?1:4*i+a;
 for(let q=2;q<=x;q++) while(x%q===0){
  const k=a+':'+q;if(!V.has(k))V.set(k,Array(I.length).fill(0));
  V.get(k)[j]++;x/=q;
 }
}
const R=[...V.values()],P=[],F=[];
for(let j=0;j<I.length;j++){
 const r=R.findIndex((v,i)=>i>=P.length&&v[j]);
 if(r<0){F.push(j);continue}
 const k=P.length;[R[k],R[r]]=[R[r],R[k]];
 const u=inv[R[k][j]];R[k]=R[k].map(x=>mod(x*u));
 for(let t=0;t<R.length;t++)if(t!==k&&R[t][j]){
  const w=R[t][j];R[t]=R[t].map((x,l)=>mod(x-w*R[k][l]));
 }
 P.push(j);
}
const hits=[];let visits=0;const z=Array(I.length).fill(0);
function go(k){
 if(k<F.length){for(const v of [-1,0,1]){z[F[k]]=v;go(k+1)}return;}
 visits++;
 if(!F.some(i=>z[i]))return;
 const y=P.map((_,h)=>mod(-F.reduce((v,i)=>v+R[h][i]*z[i],0)));
 if(y.every(v=>v===0||v===1||v===p-1)){
  for(let h=0;h<P.length;h++)z[P[h]]=y[h]===p-1?-1:y[h];
  const S=I.filter((_,j)=>z[j]);
  if(S.filter(i=>(i&46)===i).length%2===0){
   if(S.filter(i=>(i&47)===i).length%2!==1)throw Error('next read fails');
   hits.push(S.join(','));
  }
 }
}
go(0);
if(visits!==3**F.length)throw Error('missing branch');
if(new Set(hits).size!==1||hits.length!==2)throw Error('relation census');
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
