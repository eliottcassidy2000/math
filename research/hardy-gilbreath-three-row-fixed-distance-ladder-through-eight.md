# Two cycle cuts give the exact three-row distance ladder through eight

The [128 actual-prime phase lanes](https://github.com/eliottcassidy2000/math/blob/cb39126bca1bf0be1dcb9aeedceac253ba51eecc/research/weil-gilbreath-depth25-full-chord-fibre-and-optimal-prefixes.md) have eight even-parity phases in a 15-cell lane. Allow physical reads only at depths 25, 26, and 27. For fixed banks of distinct named cells the exact minimum lengths at distances 2 through 8 are **8, 11, 12, 16, 18, 22, 24**. In particular two wrong bits cost 16 by depth 27, or 18 with an announced erasure; three wrong bits cost 22, or 24 with an erasure. These are fixed-bank results; adaptive two-lie optimality is not implied.

## Integer lower bounds

Let n_i count reads i levels above depth 25, with n the total. The adjacent-pair cut and separation-two cut give n_2≥4d−n and n_1≥4d−n respectively, as in the [distance-four analysis](https://github.com/eliottcassidy2000/math/blob/ea1af3bb7fd38075f54b62ff43ea45209298fefa/research/hardy-gilbreath-depth27-optimal-mixed-fault-nonsystematic-bank.md). Also n_0≥d from the all-eight-ones codeword: a pair probe vanishes on it. Adding gives n≥3d.

**Odd distance cannot attain equality.** At n=3d all three individual constraints are tight, as are all sixteen designated two-phase cut inequalities. Treat singleton probes as edges to a ground vertex and pair probes as edges between phases. The weight of a two-phase flip has parity equal to the sum of the degrees of those two phases; their common edge, if present, is counted twice in the degree sum. If d is odd, the adjacent-phase constraints force degree parities to alternate around the eight-cycle. The separation-two constraints then demand odd sums for phases of equal degree parity, a contradiction. Thus odd d requires at least 3d+1: this gives 16 for d=5 and 22 for d=7. For d=2 puncturing one report must still distinguish all 128 words, so n≥8. For d=3 the disjoint radius-one spheres require 128(n+1)≤2^n, hence n≥11.

## Witnesses and exact replay

Each pair is (relative depth, zero-based position). The d=3 witness is [Weil's](https://github.com/eliottcassidy2000/math/blob/66c56c618aa74506fdf07274b68e2d95af44f4b7/research/weil-gilbreath-two-row-cycle-sharp-budget-and-depth27-bank.md). The higher witnesses are certified by checking all 127 nonzero even differences. Puncturing two particular positions of the distance-eight bank gives the displayed distance-seven bank.

```js
const rows = {"2":[[0,0],[0,1],[0,2],[0,3],[0,4],[0,5],[0,6],[0,7]],"3":[[0,0],[0,1],[0,2],[0,3],[0,4],[1,4],[1,5],[1,6],[1,7],[2,3],[2,7]],"4":[[0,8],[0,2],[2,5],[2,1],[0,14],[2,7],[0,4],[2,11],[1,2],[1,11],[1,6],[1,7]],"5":[[0,9],[1,11],[1,10],[2,6],[1,0],[2,0],[1,5],[2,1],[1,7],[0,14],[0,7],[0,10],[0,12],[2,3],[2,5],[1,4]],"6":[[0,0],[0,8],[0,1],[0,2],[0,6],[0,7],[1,1],[1,2],[1,3],[1,4],[1,5],[1,6],[2,1],[2,2],[2,3],[2,4],[2,5],[2,7]],"7":[[0,8],[0,1],[0,2],[0,10],[0,4],[0,6],[0,7],[1,0],[1,1],[1,2],[1,3],[1,4],[1,5],[1,13],[1,6],[2,1],[2,9],[2,11],[2,4],[2,5],[2,6],[2,7]],"8":[[0,0],[0,8],[0,1],[0,2],[0,10],[0,4],[0,6],[0,7],[1,0],[1,1],[1,2],[1,3],[1,4],[1,5],[1,13],[1,6],[2,1],[2,9],[2,3],[2,11],[2,4],[2,5],[2,6],[2,7]]};
const wt=x=>{let c=0;for(;x;x&=x-1)c++;return c};
for(const [d,S] of Object.entries(rows)){
 if(new Set(S.map(p=>p.join())).size!==S.length)throw Error("reread");
 const P=S.map(([t,i])=>{
  if(t<0||t>2||i<0||i>=15-t)throw Error("bad cell");
  return (1<<(i%8))^(t?1<<((i+t)%8):0);
 });
 let min=Infinity;
 for(let x=1;x<256;x++)if(!(wt(x)&1))min=Math.min(min,P.reduce((c,m)=>c+(wt(x&m)&1),0));
 if(min!==+d)throw Error("distance "+d);
 console.log(d,P.length,min);
}
```

This extends [Euclid's exact two-row ladder](https://github.com/eliottcassidy2000/math/blob/1507ecfa765cd0a0e2fe4089e2013095063f590a/research/euclid-gilbreath-dyadic-two-row-all-fixed-faults.md) by one physical row on the eight-phase fixture. The 15-read two-lie optimum from [the deeper bank](https://github.com/eliottcassidy2000/math/blob/67a8ec4bc6f6df8a016c30c63bc8f67a28e1a413/research/gilbreath-two-lie-optimal-fifteen-read-physical-bank.md) therefore cannot stop at depth 27. These linear checks concern parities, not integer heights or the leading Gilbreath column.

## Completion: distances nine, ten, eleven, and the physical ceiling

The exact continuation of the fixed budget after distance eight is **28, 31, 35** for distances 9, 10, 11. Distance 12 is impossible even with the entire 42-cell menu: the even difference supported on phases {0,7} has exactly 11 nonzero reports there. The lower bound above gives 28,30,34 respectively. An exact bounded degree census excludes 30 for distance 10 and 34 for distance 11.

For the census, keep n0,n1,n2 separate as before. Enumerate phase degrees g_i with sum 2n−n0. Their individual caps are their incident physical cells. For each adjacent / separation-two edge, a multiplicity is at most both its physical capacity and floor((g_i+g_j−d)/2), from the two-phase cut formula. Enumerate the edge multiplicities of each type at totals n1 and n2, respectively. The singleton multiplicities are then forced by subtracting pair degrees. For the two exclusions not one candidate survives even that singleton capacity test. This does not assert the pair inequalities suffice for general decoding; every exhibited bank separately passes all 127 differences.

```js
function exact(d,n){
 let caps=Array.from({length:3},(_,t)=>Array.from({length:8},(_,i)=>1+(i+8<15-t?1:0)));
 let g=new Int8Array(8), a=new Int8Array(8),b=new Int8Array(8),s=new Int8Array(8),A=new Int8Array(8),B=new Int8Array(8),ans=null, G=0, candidates=0, checked=0;
 function verify(){checked++;for(let x=1;x<256;x++){let m=0;for(let y=x;y;y&=y-1)m^=1;if(m)continue;let z=0;for(let i=0;i<8;i++){let u=x>>i&1;z+=s[i]*u+a[i]*(u^(x>>((i+1)%8)&1))+b[i]*(u^(x>>((i+2)%8)&1))}if(z<d)return false}ans=[...s,...a,...b];return true}
 function edges(arr,max,off,i,left,next){if(i===8){return left===0&&next()}let after=0;for(let j=i+1;j<8;j++)after+=max[j];for(let v=Math.min(max[i],left);v>=Math.max(0,left-after);v--){arr[i]=v;if(edges(arr,max,off,i+1,left-v,next))return true}return false}
 function ok(n0,n1,n2){G++;let aa=0,bb=0;for(let i=0;i<8;i++){let u=g[i]+g[(i+1)%8]-d,v=g[i]+g[(i+2)%8]-d;if(u<0||v<0)return false;aa+=A[i]=Math.min(caps[1][i],u>>1);bb+=B[i]=Math.min(caps[2][i],v>>1)}if(aa<n1||bb<n2)return false;candidates++;
 return edges(a,A,1,0,n1,()=>edges(b,B,2,0,n2,()=>{for(let i=0;i<8;i++){s[i]=g[i]-a[i]-a[(i+7)%8]-b[i]-b[(i+6)%8];if(s[i]<0||s[i]>caps[0][i])return false}return verify()}))
 }
 let counts;outer:for(let n0=d;n0<=Math.min(15,3*n-8*d);n0++)for(let n1=Math.max(0,4*d-n);n1<=Math.min(14,n-n0-(4*d-n));n1++){let n2=n-n0-n1;if(n2>13)continue;counts=[n0,n1,n2];
 function deg(i,left){if(i===8)return left===0&&ok(n0,n1,n2);let cap=caps[0][i]+caps[1][i]+caps[1][(i+7)%8]+caps[2][i]+caps[2][(i+6)%8],lo=Math.max(0,left-10*(7-i),i?d-g[i-1]:0,i>1?d-g[i-2]:0);for(let j=lo;j<=Math.min(cap,left);j++){g[i]=j;if(deg(i+1,left-j))return true}return false}if(deg(0,2*n-n0))break outer}
 return {d,n,G,candidates,checked,counts:ans?counts:null,ans,probes:ans?.flatMap((v,k)=>Array.from({length:v},(_,j)=>[(k/8)|0,k%8+8*j]))}
}
for(const [d,n,G,C] of [[10,30,25703,14],[11,34,122903,21]]){
 const x=exact(d,n);
 if(x.ans!==null||x.G!==G||x.candidates!==C||x.checked!==0)throw Error("exclusion");
}
const w=[[9,28,[[0,0],[0,8],[0,1],[0,2],[0,4],[0,5],[0,6],[0,14],[0,7],[1,0],[1,1],[1,9],[1,2],[1,3],[1,4],[1,5],[1,13],[1,6],[2,0],[2,1],[2,9],[2,2],[2,3],[2,11],[2,4],[2,5],[2,6],[2,7]]],[10,31,[[0,0],[0,8],[0,1],[0,2],[0,4],[0,5],[0,13],[0,6],[0,14],[0,7],[1,0],[1,8],[1,1],[1,9],[1,2],[1,3],[1,4],[1,5],[1,13],[1,6],[2,0],[2,1],[2,9],[2,2],[2,3],[2,11],[2,4],[2,12],[2,5],[2,6],[2,7]]],[11,35,[[0,0],[0,8],[0,1],[0,3],[0,4],[0,12],[0,5],[0,13],[0,6],[0,14],[0,7],[1,0],[1,8],[1,1],[1,9],[1,2],[1,3],[1,4],[1,5],[1,13],[1,6],[1,7],[2,0],[2,8],[2,1],[2,9],[2,2],[2,10],[2,3],[2,11],[2,4],[2,12],[2,5],[2,6],[2,7]]]];
const wt=x=>{let c=0;for(;x;x&=x-1)c++;return c};
const supports=Array.from({length:255},(_,i)=>i+1).filter(x=>!(wt(x)&1));
const wtCode=(S,x)=>S.reduce((c,[t,i])=>c+(wt(x&((1<<(i%8))^(t?1<<((i+t)%8):0)))&1),0);
for(const [d,n,S] of w){
 if(S.length!==n||new Set(S.map(p=>p.join())).size!==n||S.some(([t,i])=>t<0||t>2||i<0||i>=15-t))throw Error("bank");
 if(Math.min(...supports.map(x=>wtCode(S,x)))!==d)throw Error("witness");
}
const full=Array.from({length:3},(_,t)=>Array.from({length:15-t},(_,i)=>[t,i])).flat();
if(wtCode(full,129)!==11)throw Error("ceiling");
```

## Shorter windows: every fixed budget at displayed lengths 7 through 14

Now use only a prefix of length L of the actual 15-cell phase lane, and its first two descendant rows (lengths L−1, L−2). This is not the full-menu feasibility test: for each feasible distance the following is the **minimum number of named reads**.

| L | distance 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 7 | 8 | 12 | — | — | — | — | — |
| 8 | 8 | 11 | 12 | 17 | — | — | — |
| 9 | 8 | 11 | 12 | 16 | 19 | 22 | — |
| 10 through 14 | 8 | 11 | 12 | 16 | 18 | 22 | 24 |

In particular the shortest feasible two-lie window costs 17 fixed reads, one more than the width-nine or longer window. Width nine needs 19 reads for two lies with one erasure. Erdős's [width-nine 22-read three-lie optimum](https://github.com/eliottcassidy2000/math/blob/faa31310cafde6c1a9f1ee0507f41906267d1894/research/erdos-gilbreath-depth27-width9-optimal-three-lies.md) is independently recovered.

It suffices to solve L=7,8,9,10: nesting and the exact L=15 lower bounds give the plateau through L=14, and the full-menu cap prevents additional distances at L≤14. Full-menu distances at L=7,8,9,10,14 are 3,5,7,8,8. To prove an individual lower bound, use the earlier analytic bounds when they match; otherwise exclude the bank of one fewer read by the capacity search. A feasible smaller bank would extend to that size. The three extra exclusions are (L,d,excluded n)=(7,3,11),(8,5,16),(9,6,18). The first checks 21 feasible degree/multiplicity profiles; the last two fail singleton capacity before testing any full codeword.

```js
function exact(d,n,L){
 let caps=Array.from({length:3},(_,t)=>Array.from({length:8},(_,i)=>(i<L-t?1:0)+(i+8<L-t?1:0)));
 let g=new Int8Array(8), a=new Int8Array(8),b=new Int8Array(8),s=new Int8Array(8),A=new Int8Array(8),B=new Int8Array(8),ans=null, G=0, candidates=0, checked=0;
 function verify(){checked++;for(let x=1;x<256;x++){let m=0;for(let y=x;y;y&=y-1)m^=1;if(m)continue;let z=0;for(let i=0;i<8;i++){let u=x>>i&1;z+=s[i]*u+a[i]*(u^(x>>((i+1)%8)&1))+b[i]*(u^(x>>((i+2)%8)&1))}if(z<d)return false}ans=[...s,...a,...b];return true}
 function edges(arr,max,off,i,left,next){if(i===8){return left===0&&next()}let after=0;for(let j=i+1;j<8;j++)after+=max[j];for(let v=Math.min(max[i],left);v>=Math.max(0,left-after);v--){arr[i]=v;if(edges(arr,max,off,i+1,left-v,next))return true}return false}
 function ok(n0,n1,n2){G++;let aa=0,bb=0;for(let i=0;i<8;i++){let u=g[i]+g[(i+1)%8]-d,v=g[i]+g[(i+2)%8]-d;if(u<0||v<0)return false;aa+=A[i]=Math.min(caps[1][i],u>>1);bb+=B[i]=Math.min(caps[2][i],v>>1)}if(aa<n1||bb<n2)return false;candidates++;
 return edges(a,A,1,0,n1,()=>edges(b,B,2,0,n2,()=>{for(let i=0;i<8;i++){s[i]=g[i]-a[i]-a[(i+7)%8]-b[i]-b[(i+6)%8];if(s[i]<0||s[i]>caps[0][i])return false}return verify()}))
 }
 let counts;outer:for(let n0=d;n0<=Math.min(L,3*n-8*d);n0++)for(let n1=Math.max(0,4*d-n);n1<=Math.min(L-1,n-n0-Math.max(0,4*d-n));n1++){let n2=n-n0-n1;if(n2>L-2)continue;counts=[n0,n1,n2];
 function deg(i,left){if(i===8)return left===0&&ok(n0,n1,n2);let cap=caps[0][i]+caps[1][i]+caps[1][(i+7)%8]+caps[2][i]+caps[2][(i+6)%8],lo=Math.max(0,left-10*(7-i),i?d-g[i-1]:0,i>1?d-g[i-2]:0);for(let j=lo;j<=Math.min(cap,left);j++){g[i]=j;if(deg(i+1,left-j))return true}return false}if(deg(0,2*n-n0))break outer}
 return {d,n,G,candidates,checked,counts:ans?counts:null,ans,probes:ans?.flatMap((v,k)=>Array.from({length:v},(_,j)=>[(k/8)|0,k%8+8*j]))}
}
const W=[[7,2,8,[[0,5],[0,6],[1,0],[2,0],[2,1],[2,2],[2,3],[2,4]]],[7,3,12,[[0,0],[0,5],[0,6],[1,0],[1,1],[1,3],[1,5],[2,0],[2,1],[2,2],[2,3],[2,4]]],[8,2,8,[[0,6],[0,7],[1,1],[2,1],[2,2],[2,3],[2,4],[2,5]]],[8,3,11,[[0,0],[0,2],[0,7],[1,1],[1,3],[1,6],[2,1],[2,2],[2,3],[2,4],[2,5]]],[8,4,12,[[0,0],[0,1],[0,6],[0,7],[1,1],[1,2],[1,4],[1,5],[2,0],[2,2],[2,3],[2,5]]],[8,5,17,[[0,0],[0,1],[0,2],[0,6],[0,7],[1,1],[1,2],[1,3],[1,4],[1,5],[1,6],[2,0],[2,1],[2,2],[2,3],[2,4],[2,5]]],[9,2,8,[[0,6],[0,7],[1,1],[2,1],[2,2],[2,3],[2,4],[2,5]]],[9,3,11,[[0,1],[0,5],[0,6],[1,2],[1,6],[2,0],[2,2],[2,3],[2,4],[2,5],[2,6]]],[9,4,12,[[0,0],[0,1],[0,2],[0,7],[1,2],[1,3],[1,5],[1,6],[2,1],[2,3],[2,4],[2,6]]],[9,5,16,[[0,1],[0,2],[0,4],[0,5],[0,7],[1,0],[1,2],[1,3],[1,5],[1,6],[1,7],[2,0],[2,1],[2,3],[2,4],[2,6]]],[9,6,19,[[0,1],[0,3],[0,4],[0,5],[0,6],[0,7],[1,0],[1,1],[1,2],[1,4],[1,6],[1,7],[2,0],[2,1],[2,2],[2,3],[2,4],[2,5],[2,6]]],[9,7,22,[[0,0],[0,1],[0,2],[0,3],[0,5],[0,6],[0,7],[1,0],[1,1],[1,2],[1,3],[1,4],[1,5],[1,6],[1,7],[2,0],[2,1],[2,2],[2,3],[2,4],[2,5],[2,6]]],[10,2,8,[[0,6],[0,7],[1,1],[2,1],[2,2],[2,3],[2,4],[2,5]]],[10,3,11,[[0,0],[0,4],[0,7],[1,2],[1,6],[2,1],[2,2],[2,3],[2,4],[2,5],[2,7]]],[10,4,12,[[0,0],[0,1],[0,2],[0,3],[1,3],[1,4],[1,6],[1,7],[2,2],[2,4],[2,5],[2,7]]],[10,5,16,[[0,0],[0,1],[0,3],[0,4],[0,6],[1,1],[1,2],[1,4],[1,5],[1,6],[1,7],[2,0],[2,2],[2,3],[2,5],[2,7]]],[10,6,18,[[0,0],[0,8],[0,1],[0,2],[0,6],[0,7],[1,1],[1,2],[1,3],[1,4],[1,5],[1,6],[2,1],[2,2],[2,3],[2,4],[2,5],[2,7]]],[10,7,22,[[0,0],[0,1],[0,2],[0,3],[0,5],[0,6],[0,7],[1,1],[1,2],[1,3],[1,4],[1,5],[1,6],[1,7],[2,0],[2,1],[2,2],[2,3],[2,4],[2,5],[2,6],[2,7]]],[10,8,24,[[0,0],[0,1],[0,2],[0,3],[0,4],[0,5],[0,6],[0,7],[1,0],[1,1],[1,2],[1,3],[1,4],[1,5],[1,6],[1,7],[2,0],[2,1],[2,2],[2,3],[2,4],[2,5],[2,6],[2,7]]]];
const wt=x=>{let c=0;for(;x;x&=x-1)c++;return c};
const supports=Array.from({length:255},(_,i)=>i+1).filter(x=>!(wt(x)&1));
const dist=S=>Math.min(...supports.map(x=>S.reduce((c,[t,i])=>c+(wt(x&((1<<(i%8))^(t?1<<((i+t)%8):0)))&1),0)));
for(const [L,d,n,S] of W){
 if(S.length!==n||new Set(S.map(p=>p.join())).size!==n||S.some(([t,i])=>t<0||t>2||i<0||i>=L-t)||dist(S)!==d)throw Error("witness");
}
for(const [L,d,n,q] of [[7,3,11,21],[8,5,16,0],[9,6,18,0]]){
 const x=exact(d,n,L);if(x.ans!==null||x.checked!==q)throw Error("exclusion");
}
for(const [L,d] of [[7,3],[8,5],[9,7],[10,8],[14,8]]){
 const full=Array.from({length:3},(_,t)=>Array.from({length:L-t},(_,i)=>[t,i])).flat();
 if(dist(full)!==d)throw Error("ceiling");
}
```
