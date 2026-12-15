# Exact binary Pascal rank of terminal tie depths at every suffix width

[Nemenyi's odd-minor certificate](https://github.com/eliottcassidy2000/math/blob/5938fb27bb69a819a250624fb21959bcda52a0f5/research/nemenyi_gilbreath_pascal_rank_joint_terminal_ties_20261215.md) reduces a marked signed suffix reconstruction to the F₂ matrix B_(d,j)=binom(d,j), d a supplied terminal tie depth and j=0,…,r−1. At power-of-two r the certificate is precisely coverage of every depth residue. Here is an exact no-elimination extension to arbitrary r and a replay through width 1,024. The comparison signs on the relevant cones are still assumed; failure of the binary test does not rule out a nonzero even minor over the integers.

## Pair recursion

Write r=P+s with P the largest power of two ≤r, 0≤s<P. Reduce the depth set D modulo 2P. Let A be its lower-half residues and B its upper-half residues shifted down by P, both sets in [0,P). Then, writing R_0=0,
```
R_r(D) = |A ∪ B| + R_s(A ∩ B).
```
The recursive rank always refolds its input modulo the period for the shorter width.

By Lucas, the first P entries of either row at x or x+P equal the Boolean zeta row indexed by x on all j<P. Those rows, one for each occupied x, are independent (the full zeta matrix is unit triangular). In the final s coordinates the lower row has zeros, and the upper row has the first s entries of the row at x. When both rows occur, subtract them. The difference has zero in the first P slots and gives precisely that shorter row. There are no further dependencies with nonzero low part. This is both an exact rank and a basis algorithm: retain one original row for each occupied x, and for every independent difference selected recursively retain the other original row from its pair. For s=0 this is the power-of-two coverage rule. For s=1 it says all residues mod P are needed but only *one* paired residue is needed. If only a single depth residue modulo a power W is missing, every width through W−1 still has full rank: descend the duplicate set, in which precisely one residue is missing again.

For the largest certified width up to a power W, split at P=W/2 using the same A,B. If A∪B misses a residue, recurse on (A∪B,P); otherwise return P plus the largest width for (A∩B,P). The widths that pass form an initial interval, since each shorter matrix only deletes columns. This uses one branch per level. Given a bitmap of W residues, even straightforward bitwise arrays use O(W) total bit operations across the shrinking levels. This is a Boolean-zeta decomposition of the *parity* matrix; it does not assert integer unimodularity of the original signed equations.

## Actual-prime replay, through 224,743

The absolute-difference triangles are generated from the actual primes, without presuming that the wall stays one. Eligibility means the last r labels lie strictly beyond the five-label seed. All six earlier power-of-two results through 64 were reproduced, and the rank recursion was compared with independent Gaussian elimination in 6,000 trials.

| Suffix width | Passing / eligible prefixes | First passing endpoint |
|---:|---:|---:|
| 96 | 19,450 / 19,901 | 2,293 |
| 127 | 19,158 / 19,870 | 4,099 |
| 256 | 17,724 / 19,741 | 11,779 |
| 320 | 17,721 / 19,677 | 11,779 |
| 511 | 15,657 / 19,486 | 28,871 |
| 768 | 14,134 / 19,229 | 39,509 |
| 1,023 | 10,345 / 18,974 | 71,387 |
| 1,024 | 8,823 / 18,973 | 82,217 |

At 71,387 the same binary certificate already determines **1,023** final labels, while requiring a power-of-two suffix would stop at 512. Exactly one tie-depth residue modulo 1,024 is absent there. This is a statement about a supplied finite sign chart and the rank it certifies, not a theorem that future prime endpoints have sufficient ties. See [the alternative modulus read](https://github.com/eliottcassidy2000/math/blob/f9ba10da0dd9b9ac2f7ccbcd7cee9dcb87ebcb97/research/gilbreath_terminal_ties_single_residue_certificate_mod193_20261215.md) for decoding one label with no strict signs once a particular tie is supplied; that is a different observation model.

```js
const low=n=>(1n<<BigInt(n))-1n;
function pop(x){let s=0;while(x){x&=x-1n;s++;}return s;}
const power=r=>2**Math.floor(Math.log2(r));
function rank(mask,r){
 if(!r)return 0;
 const P=power(r), period=2*P;let D=0n;for(;mask;mask>>=BigInt(period))D|=mask&low(period);
 const A=D&low(P), B=(D>>BigInt(P))&low(P);
 return pop(A|B)+rank(A&B,r-P);
}
function maxWidth(mask,W){
 if(W===1)return Number(mask&1n);
 const P=W/2, A=mask&low(P),B=(mask>>BigInt(P))&low(P);
 return (A|B)!==low(P)?maxWidth(A|B,P):P+maxWidth(A&B,P);
}
let state=314159;
function rand(){state=(Math.imul(state,1664525)+1013904223)>>>0;return state;}
let cross=0;
for(let z=0;z<6000;z++){
 const r=1+rand()%64,W=2*power(r);
 const ds=Array.from({length:1+(rand()%96)},()=>rand()%1017);
 let mask=0n;const piv=new Map;
 for(const d of ds){
  mask|=1n<<BigInt(d%(2*W));
  let a=0n;for(let j=0;j<r;j++)if((d&j)===j)a|=1n<<BigInt(j);
  while(a){
   const x=a&-a;
   if(!piv.has(x)){piv.set(x,a);break;}
   a^=piv.get(x);
  }
 }
 // Fold all copies of the period before handing the mask to rank.
 const M=2*power(r), fold=(mask|(mask>>BigInt(M)))&low(M);
 if(rank(fold,r)!==piv.size)throw Error("rank replay");
 cross++;
}
const P=[],B=new Uint8Array(250000),N=20000,W=1024;
for(let p=2;p<B.length;p++)if(!B[p]){P.push(p);for(let j=p*p;j<B.length;j+=p)B[j]=1}
const ray=new Int32Array(N+1), markers=new Uint8Array(W), words=new Uint32Array(W/32);
const widths=[2,3,4,5,6,7,8,9,11,16,17,24,31,32,33,48,63,64,65,96,127,128,129,160,192,224,255,256,257,288,320,384,448,511,512,513,640,768,896,1023,1024];
const s=widths.map(r=>({r,count:0,eligible:0,first:0,lastFail:0}));
let max=0,maxAt=[],diff=0, maxGain=0,gainAt=0;
for(let n=0;n<=N;n++){
 let x=P[n],y=ray[0];ray[0]=x;markers.fill(0);words.fill(0);
 for(let d=1;d<=n;d++){
  const next=ray[d];x=Math.abs(x-y);ray[d]=x;y=next;
  if(!x)markers[d&(W-1)]=1;
 }
 for(let i=0;i<W;i++) if(markers[i])words[i>>>5]|=1<<(i&31);
 let mask=0n;for(let j=words.length-1;j>=0;j--)mask=(mask<<32n)|BigInt(words[j]);
 const width=Math.min(maxWidth(mask,W),Math.max(0,n-4));
 if(width>max){max=width;maxAt=[];}if(width===max&&maxAt.length<6)maxAt.push(P[n]);
 const gain=width?(width-power(width)):0;
 if(gain>0)diff++;
 if(gain>maxGain){maxGain=gain;gainAt=P[n];}
 for(const a of s)if(n>=a.r+4){
  a.eligible++;
  if(width>=a.r){a.count++;if(!a.first)a.first=P[n];}
  else a.lastFail=P[n];
 }
}
const known=[19993,19984,19961,19919,19797,19543];
if(P[N]!==224743||[2,4,8,16,32,64].some((r,j)=>s.find(a=>a.r===r).count!==known[j]))throw Error("reference mismatch");
console.log({cross,max,maxAt,diff,maxGain,gainAt,s});
```

## Extension: largest full initial width in any prime base

[Riemann's independently derived rank recursion](https://github.com/eliottcassidy2000/math/blob/d1c798ff723c9e35cc28d90686ca90ef55f4c12b/research/gilbreath_any_width_terminal_tie_pascal_rank_digit_recursion.md) works over every prime field. The maximum-width version above inherits the same extension with one recursive branch. Let W=p^k, B=W/p, and m_u count distinct high digits among depths with low residue u mod B. The number of *complete* column blocks of B that can pass is exactly q=min_u m_u; if q=p then all W columns pass. Otherwise set E={u:m_u>q}. The exact largest initial full-rank width is **qB + maxWidth_p(E,B)**, with width 1 governed by whether the residue 0 occurs. Indeed each complete block adds independent Vandermonde evaluations of the next-degree binomial polynomial in the high digit; the first block that cannot be completely paid for has its residual evaluations only on E. Then apply the same reasoning to the shorter column prefix on E. For a W-entry bitmap the work is O(W) elementary scans over successively smaller domains, without a binary search over widths. The odd-prime statement is about the Pascal matrix only; the signed Gilbreath rows reduce to these unsigned Pascal rows only in characteristic two.

Checked against direct incremental column elimination in 4200 small cases over F₂, F₃, F₅, F₇, F₁₁.
```js
function maxPascal(D,p,W){
 if(W===1)return Number(D.size>0);
 const B=W/p,c=new Uint32Array(B);
 for(const d of D)c[d%B]++;
 let q=p;for(const v of c)q=Math.min(q,v);
 if(q===p)return W;
 const E=new Set();for(let u=0;u<B;u++)if(c[u]>q)E.add(u);
 return q*B+maxPascal(E,p,B);
}
function rankBest(D,p,W){
 const R=Array.from({length:W},(_,i)=>{let a=Array(W).fill(0);a[0]=1;for(let j=0;j<i;j++)for(let k=j+1;k>0;k--)a[k]=(a[k]+a[k-1])%p;return a;});
 // Determine highest full initial column rank by incrementally appending columns.
 const idx=[...D];let piv=0;
 for(let j=0;j<W;j++){
  let k=piv;while(k<idx.length&&R[idx[k]][j]===0)k++;
  if(k===idx.length)break;
  [idx[piv],idx[k]]=[idx[k],idx[piv]];
  const w=R[idx[piv]],u=w[j];let inv=1;while(u*inv%p!==1)inv++;
  for(let i=piv+1;i<idx.length;i++){
   const v=R[idx[i]],f=v[j]*inv%p;
   if(f)for(let t=j;t<W;t++)v[t]=(v[t]-f*w[t]+p*p)%p;
  }
  piv++;
 }
 return piv;
}
let seed=937165937,tests=0;const g=()=>seed=(Math.imul(seed,1664525)+1013904223)>>>0;
for(const p of [2,3,5,7,11])for(let k=1;p**k<=64;k++){
 const W=p**k;
 for(let z=0;z<300;z++){
  const density=g()%100;
  const D=new Set(Array.from({length:W},(_,i)=>i).filter(()=>g()%100<density));
  if(maxPascal(D,p,W)!==rankBest(D,p,W))throw Error("maximum rank");
  tests++;
 }
}
console.log(tests);
```
