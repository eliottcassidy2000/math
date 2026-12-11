# Eight-lane middle-shell code: exact near-total-erasure rank law

S273, Dec 11, 2026. The [four-blind threshold](lagrange_nim_middle_shell_rank_four_exact_masks_20261211.md) studies *few erased* sites. Here the complementary regime is *few visible antipodal pairs*. We give the full rank law through eleven visible pairs, an analytic description of the first two failures, and the four orbit types at the first three-fold failure.

There are 35 balanced bipartitions of eight lanes, one coordinate per antipodal pair of middle sites. Fix lane 0 and represent each partition by the triple \(S\) of other lanes on its side. The compressed blind code \(C\) consists of vectors \(v\) on triples of the other seven labels with \(\sum_{S\supseteq R}v_S=0\) for every \(R\) of size less than three. To see this, apply original lower-incidence checks containing lane 0; the others sum over triples containing \(R\) plus triples disjoint from \(R\), and inclusion-exclusion modulo two cancels the terms at \(R\). The original antipodal symmetry follows from the lower checks using the same inclusion-exclusion with a full 4-set. The resulting check matrix has rank 21, so \(\dim C=14\).

If \(J\) is the set of visible pairs and \(j=|J|\), the blind dimension is
\[
14-j+\delta(J),\qquad \delta(J)=\dim\{u\in C^\perp:\operatorname{supp}u\subseteq J\}.
\]
This is the column-rank deficit: a linear dependence among the observed coordinates is exactly a dual word supported in \(J\). One physical site in a pair suffices. With independent individual erasure probability \(\epsilon\), each pair is independently visible with probability \(1-\epsilon^2\).

## Exact counts

Each entry counts labeled size-\(j\) visible masks, not equivalence classes. Conditional probabilities divide by \(\binom{35}{j}\).

| j | deficit 0 | deficit 1 | deficit 2 | deficit 3 |
|---:|---:|---:|---:|---:|
| 0 | 1 | 0 | 0 | 0 |
| 1 | 35 | 0 | 0 | 0 |
| 2 | 595 | 0 | 0 | 0 |
| 3 | 6545 | 0 | 0 | 0 |
| 4 | 52360 | 0 | 0 | 0 |
| 5 | 324576 | 56 | 0 | 0 |
| 6 | 1621200 | 1960 | 0 | 0 |
| 7 | 6691830 | 32690 | 0 | 0 |
| 8 | 23188725 | 346815 | 280 | 0 |
| 9 | 67966955 | 2630005 | 10500 | 0 |
| 10 | 168253547 | 15136429 | 189420 | 0 |
| 11 | 346872960 | 68179125 | 2167515 | 6300 |

No larger deficit occurs through eleven. The 6,300 masks at the first deficit-three threshold split into four lane-permutation orbits. Here each triple abbreviates the side containing 0 plus the three specified labels:

| Orbit size | Mask representative |
|---:|---|
| 1680 | 123 124 134 234 125 126 456 127 137 237 567 |
| 2520 | 123 124 134 125 126 156 456 127 137 237 147 |
| 840 | 123 124 125 145 245 126 456 127 137 237 367 |
| 1260 | 123 124 125 345 126 346 356 456 127 347 567 |

## The first two deficits have short certificates

The dual enumerator, obtained independently by direct row-space enumeration and the binary MacWilliams transform, gives minimum weight five and exactly 56 minimum words. All can be described without an anchor: for each triple \(R\) of the eight lanes, mark the five balanced partitions placing \(R\) on one side. These are dual words by the incidence checks (if \(0\in R\), use pair containment; otherwise use all-in plus all-out). The 56 are distinct, since different triples share at most two marked partitions.

For a two-dimensional dual space, twice its support is the sum of its three nonzero word weights. Thus the earliest possible size is eight. At eight the weights must be \(5,5,6\), and the two minimum words must intersect in two coordinates. Distinct triples with intersection two share one partition; intersection one shares none; disjoint triples share exactly two. Therefore the first deficit-two masks come from unordered disjoint triples, giving \(\binom83\binom53/2=280\). A three-dimensional dual subspace cannot fit in eight, since each active coordinate occurs in four of the seven nonzero words, each of weight at least five.

## Exact enumeration without scanning all masks

Enumerate only the \(2^{21}\) dual words and the pair-spans whose unions have size at most eleven. A two-space is considered once, by using its first two nonzero elements ordered by (weight, mask). It contributes once to each containing visible mask. If a mask receives \(b\) contributions, \(b={\delta\brack 2}_2\). For the masks with no contributions, split deficits zero and one by the total number of nonzero dual words in size-\(j\) masks, namely \(\sum_{w>0} A_w\binom{35-w}{j-w}\). With 280, 2,940, 14,700, and 69,615 two-spaces supported on 8, 9, 10, and 11 pairs respectively, no enumeration over all \(\binom{35}{11}\) masks is needed. Finally adjacent transpositions generate the full lane-permutation orbits.

~~~js
const pc=x=>{let s=0;while(x){s++;x&=x-1}return s;};
const S=Array.from({length:128},(_,i)=>i).filter(i=>pc(i)===3), n=S.length;
let row=Array.from({length:128},(_,i)=>i).filter(i=>pc(i)<3).map(u=>S.reduce((x,s,i)=>(s&u)===u?x|(1n<<BigInt(i)):x,0n));
let rank=0;const piv=[];
for(let i=0;i<n;i++){const b=1n<<BigInt(i);let j=rank;while(j<row.length&&!(row[j]&b))j++;if(j===row.length)continue;[row[rank],row[j]]=[row[j],row[rank]];for(j=0;j<row.length;j++)if(j!==rank&&(row[j]&b))row[j]^=row[rank];piv[rank++]=i;}
const basis=[];for(let i=0;i<n;i++)if(!piv.includes(i)){const b=1n<<BigInt(i);let a=b;for(let j=0;j<rank;j++)if(row[j]&b)a|=1n<<BigInt(piv[j]);basis.push(a);}
const wt=x=>pc(Number(x&65535n))+pc(Number((x>>16n)&65535n))+pc(Number(x>>32n));
const words=[0n], W=Array(n+1).fill(0);
for(const a of basis)for(let j=0,e=words.length;j<e;j++)words.push(words[j]^a);
for(const a of words)W[wt(a)]++;
const bin=(a,b)=>{if(b<0||b>a)return 0;let x=1;for(let i=1;i<=b;i++)x=x*(a-i+1)/i;return x;};
const dual=W.map((_,j)=>W.reduce((s,w,i)=>s+w*Array.from({length:j+1},(_,a)=>(a%2?-1:1)*bin(i,a)*bin(n-i,j-a)).reduce((a,b)=>a+b,0),0)/words.length);
const low=Array.from({length:12},()=>[]), dualDirect=Array(n+1).fill(0);
const bL=row.slice(0,rank).map(x=>Number(x&4294967295n)>>>0), bH=row.slice(0,rank).map(x=>Number(x>>32n));
let lo=0,hi=0;
for(let j=0;j<2**rank;j++){
 if(j){const k=31-Math.clz32(j&-j);lo=(lo^bL[k])>>>0;hi^=bH[k];}
 const a=pc(lo)+pc(hi);dualDirect[a]++;
 if(a>=5&&a<=11)low[a].push([lo,hi]);
}
if(String(dualDirect)!==String(dual))throw Error("dual check");
for(const b of low)b.sort((a,c)=>a[1]-c[1]||a[0]-c[0]);
const dualSupports=Array.from({length:12},()=>[]);
const doubleTypes={};
for(let a=5;a<=11;a++)for(let b=a;b<=11;b++)if(a+b+5<=22)for(let i=0;i<low[a].length;i++){
 const [l,h]=low[a][i]; 
 for(let j=a===b?i+1:0;j<low[b].length;j++){
   const [r,s]=low[b][j], u=(l|r)>>>0,v=h|s, w=pc(u)+pc(v);
   if(w>11)continue;
   const c=2*w-a-b;
   if(c<5)throw Error("dual distance");
   const x=(l^r)>>>0,y=h^s;
   if(c<b || (c===b && (y<s || (y===s && x<r))))continue;
   dualSupports[w].push(u+2**32*v);
   const key=[a,b,c].join(",");
   doubleTypes[key]=(doubleTypes[key]||0)+1;
 }
}
const max=n=>2**n-1;
const results=[],ex=new Set();
for(let j=0;j<=11;j++){
 const seen=new Map();
 const mark=k=>seen.set(k,(seen.get(k)||0)+1);
 for(let w=8;w<=j;w++)for(const k of dualSupports[w]){
   if(w===j){mark(k);continue;}
   const u=k>>>0,v=Math.floor(k/2**32);
   const extras=[];
   for(let b=0;b<n;b++)if(!((b<32?u:v)>>>(b%32)&1))extras.push(2**b);
   for(let a=0;a<extras.length;a++){
      if(w+1===j)mark(k+extras[a]);
      else for(let b=a+1;b<extras.length;b++){if(w+2===j)mark(k+extras[a]+extras[b]);else for(let c=b+1;c<extras.length;c++)mark(k+extras[a]+extras[b]+extras[c]);}
   }
 }
 const count=[0,0,0,0,0,0];
 for(const [key,x] of seen){if(x===1)count[2]++;else if(x===7){count[3]++;if(j===11)ex.add(key);}else if(x===35)count[4]++;else if(x===155)count[5]++;else throw Error("bad plane count "+x);}
 const sum=dualDirect.reduce((s,x,w)=>w?s+x*bin(n-w,j-w):s,0);
 count[1]=sum-3*count[2]-7*count[3]-15*count[4]-31*count[5];
 count[0]=bin(n,j)-count[1]-count[2]-count[3]-count[4]-count[5];
 results.push(count);
}
const perms=[];
for(let a=0;a<7;a++){
  const f = m => {if(((m>>>a)^(m>>>(a+1)))&1)m^=(3<<a);return m;};
  perms.push(S.map(i=>{let m=f(2*i+1);if(!(m&1))m^=255;return S.indexOf(m>>>1);}));
}
const orbits=[];
while(ex.size){
 const k=ex.values().next().value,q=[k];ex.delete(k);
 for(let i=0;i<q.length;i++)for(const p of perms){
  const b=q[i],u=b>>>0,v=Math.floor(b/2**32);let c=0;
  for(let j=0;j<n;j++)if((j<32?u:v)>>>(j%32)&1)c+=2**p[j];
  if(ex.delete(c))q.push(c);
 }
 orbits.push([q.length,S.filter((_,i)=>Math.floor(k/2**i)%2).map(s=>Array.from({length:7},(_,i)=>i+1).filter(i=>s&(1<<(i-1))).join(""))]);
}
if (rank!==21 || dualDirect[5]!==56 || results[8][2]!==280 || results[10][3]!==0 || results[11][3]!==6300 || String(orbits.map(a=>a[0]).sort((a,b)=>a-b))!=="840,1260,1680,2520")throw Error("wrong thresholds");
console.log({results,orbits,doubleTypes});
~~~
