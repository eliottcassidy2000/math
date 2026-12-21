# The first five-bit cap has a nine-history local certificate

Independent of [Riemann's full closure placing the first five-bit cap at 38](https://github.com/eliottcassidy2000/math/blob/f79c70cfe8695a2ba6e3881b16bd825120f856de/research/riemann-gilbreath-five-marks-first-five-bit-cap38.md), this gives a much smaller bounded-history proof of the lower-cap exclusion. It extends [Hadamard's four-history check for four marks](https://github.com/eliottcassidy2000/math/blob/5aa61930e649b6f6ce2dad31afd89628484ce807/research/hadamard-gilbreath-four-mark-cap20-four-history-local-certificate.md), rather than repeating the millions of reachable forward observers.

## Two near-threshold bit principles

Odd C is already solved by online parity inversion. Even C≤32 leaves at most four unknown upper bits, since a strict mark excludes the maximum. For **C=34**, the parity-normalized next driver lies in 0,...,16. A five-digit fiber occurs iff it includes the star {0,1,2,4,8,16}. Necessity: if 0 or 16 is absent then the four low digits separate every candidate. Otherwise, if one of the four basis units is absent, query the other three lower bits. The all-zero branch then contains at most {0,16} and needs only the highest digit; every other branch has no high-value alias and needs at most the remaining low digit. Sufficiency: on the zero transcript each unit forces its own read. This criterion works at normalized cap 2^m+1 with m arbitrary, not just 17 options.

For C=36 the normalized domain is 0,...,17. Its only inclusion-minimal five-digit obstructions are
```
{0,1,2,4,8,16}
{0,1,3,5,9,17}
{0,2,3,4,5,8,9,16,17}
{1,2,3,4,5,8,9,16,17}.
```
The last two are not stars, which is why testing just the obvious five-coordinate star would not close cap36. This finite classification follows directly from optimal digit-tree recursion on every subset of those 18 values. The local proof below uses that recursion directly.

## Work backwards from four known outer drivers

At common depth write the five values from the five marked starts as (x,y,z,w,u). Its update is
```
 (|x-y|, |y-z|, |z-w|, |w-u|, u'),    u'∈{a,C-a},
```
where a is the fifth strict mark. All entries belong to [0,C−1]. This common-depth chart differs from the skew-right-edge chart by a shift of progressively later physical endpoints on the inner lanes. It exists for every depth starting at zero, where the common-depth state is exactly the five known raw marks. For the lower bound we can permit any common-depth states within the cap, even states not reachable from those marks.

Given four previous outer reports r,s,t,v, denote by A,B,D the inner y at the first three times; by E,F the inner z at the first two; and by G the inner w at the first time. Put Inv(a,b)={a+b,a−b}∩[0,C−1]. Then
```
 A∈Inv(r,s), B∈Inv(s,t), D∈Inv(t,v),
 E∈Inv(A,B), F∈Inv(B,D), G∈Inv(E,F).
```
For W∈{a,C−a}, the next outer value is exactly
```
 x_next = |v − |D − |F − |G − W||||.
```
This records the initial state (r,A,E,G,W) for every candidate. Parity is common throughout the fiber because all the inverse signs disappear modulo two, and both W values have the same parity. A fifth digit could only be needed if a value ≥32 occurs, forcing v≤C−33 or v≥32. Thus the search is small.

At **C=34**, there are *zero* four-report local fibers requiring five bits; no forward state closure is necessary.

At **C=36**, 25 local four-report overapproximations require five bits. To prepend an older report, keep an annotated state (r,A,E,G,W) with its mask of possible future outer values. Its predecessors can be enumerated as
```
 U∈{a,C-a}, w∈Inv(U,G), z∈Inv(w,E), y∈Inv(z,A), x∈Inv(y,r).
```
Group by the preceding outer value x and merge annotations on identical predecessor states. Discard any group whose union of next-output masks has decision depth ≤4. No state-set deduplication across depths is required. The exact counts are:

| Known consecutive outer history | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---:|---:|---:|---:|---:|---:|
| Cap-36 unresolved overapproximation groups | 25 | 47 | 20 | 12 | 4 | 0 |

Hence nine preceding reports always suffice to choose a four-bit decision tree at C36. For a history shorter than nine reports after the fifth mark, the whole history starts at common depth zero and its complete initial common-depth state is the known marks tuple. Filter every group of lengths 5,6,7,8 by that initial state (all strict entries). No such individual state has an unresolved five-bit fiber; the largest costs on the surviving problematic groups are 1,2,2,2 respectively. The other groups were already excluded by the union test. This covers *every* history length and all starts, without running a forward observer. Together with Riemann's explicit cap38 witness this reproduces the sharp onset with a bounded-memory check.

## Standalone exact replay

```js
function solve(C){
 const M=C+1,n=C/2,
 inv=Array.from({length:C},(_,a)=>Array.from({length:C},(_,b)=>[...new Set([a+b,a-b].filter(x=>x>=0&&x<C))])),
 bits=Array.from({length:5},(_,b)=>{let m=0;for(let j=0;j<n;j++)if(j>>b&1)m|=1<<j;return m}),
 memo=new Map();
 function cost(m){if(!(m&(m-1)))return 0;if(memo.has(m))return memo.get(m);let k=9;
  for(let a of bits){let x=m&a,y=m^x;if(x&&y)k=Math.min(k,1+Math.max(cost(x),cost(y)))}memo.set(m,k);return k}
 const enc=v=>v.reduce((a,b)=>a*M+b,0);
 function dec(v){let z=[];for(let i=4;i>=0;i--){z[i]=v%M;v=Math.floor(v/M)}return z}
 let hits=[];
 for(let r=0;r<C;r++)for(let s=0;s<C;s++)for(let t=0;t<C;t++)for(let v=0;v<C;v++)if(v<=C-33||v>=32){
  const combos=[];
  for(let A of inv[r][s])for(let B of inv[s][t])for(let D of inv[t][v])
  for(let E of inv[A][B])for(let F of inv[B][D])for(let G of inv[E][F])combos.push([A,D,E,F,G]);
  if(combos.length<3)continue;
  for(let u=1;u<=C/2;u++){
   let m=0;
   for(let [A,D,E,F,G] of combos)for(let W of [u,C-u]){
    let x=Math.abs(v-Math.abs(D-Math.abs(F-Math.abs(G-W))));m|=1<<(x>>1)
   }
   if(cost(m)<5)continue;
   const S=new Map();
   for(let [A,D,E,F,G] of combos)for(let W of [u,C-u]){
    let x=Math.abs(v-Math.abs(D-Math.abs(F-Math.abs(G-W)))),k=enc([r,A,E,G,W]);
    S.set(k,(S.get(k)||0)|1<<(x>>1))
   }
   hits.push({u,S})
  }
 }
 const counts=[],rootCosts=[];
 for(let ell=4;ell<=9;ell++){
  counts.push(hits.length);if(!hits.length)break;
  if(ell>=5){let max=0;for(let x of hits)for(let [k,m] of x.S)if(dec(k).every(a=>a>0))max=Math.max(max,cost(m));
   rootCosts.push(max);if(max>=5)throw Error("bad rooted start")
  }
  let next=[];
  for(let {u,S} of hits){
   let group=new Map();
   for(let [k,m] of S){let [r,A,E,G,W]=dec(k);
    for(let U of [u,C-u])for(let w of inv[U][G])for(let z of inv[w][E])for(let y of inv[z][A])for(let x of inv[y][r]){
     let j=enc([x,y,z,w,U]);if(!group.has(x))group.set(x,new Map());let g=group.get(x);g.set(j,(g.get(j)||0)|m)
    }
   }
   for(let g of group.values()){let m=0;for(let a of g.values())m|=a;if(cost(m)>=5)next.push({u,S:g})}
  }
  hits=next;
 }
 return {C,counts,rootCosts};
}
const a=solve(34),b=solve(36);
if(String(a.counts)!=="0"||String(b.counts)!=="25,47,20,12,4,0"||String(b.rootCosts)!=="1,2,2,2")throw Error("local census");
console.log(a,b);
```

Three older connections: [digit memory in all bases](https://github.com/eliottcassidy2000/math/blob/03e5684d45c69867ab28738b3c9d6b5d6ebcbba1/05-knowledge/results/digit_memory_all_bases_20261103/README.md) distinguishes finite history plus endpoint reads from arbitrary source recovery; [radix-4 six-edge gluing](https://github.com/eliottcassidy2000/math/blob/03e5684d45c69867ab28738b3c9d6b5d6ebcbba1/05-knowledge/results/radix4_six_edge_gluing_20261209/README.md) explains why the shared hidden bit must be retained with its actual gluing address; and [Golay joint pulse control](https://github.com/eliottcassidy2000/math/blob/03e5684d45c69867ab28738b3c9d6b5d6ebcbba1/05-knowledge/results/kaczynski_golay_prescribed_pulse_excursion_joint_optimum_20261212.md) distinguishes simultaneous histories from independent per-shore possibilities. Annotating each backward state by the exact future mask is the common remedy here.

This is a controlled boundary problem; the efficient local observation rule does not establish any actual prime cap or strict-mark recurrence.
