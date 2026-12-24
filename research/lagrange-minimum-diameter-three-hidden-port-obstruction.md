# The 14-site hidden obstruction is minimal at diameter three

For connected diameter-three crossing blocks obtained by deleting **three edge-disjoint perfect matchings**, the [7+7 pair](https://github.com/eliottcassidy2000/math/commit/f98178250018f806c1c6c10d370d4fc6c16f2e2a) is the smallest hidden port-neighborhood obstruction. The [6+6 general connected obstruction](https://github.com/eliottcassidy2000/math/commit/f0e0a7044398846361818ee8fabb250532325859) does not qualify because its switched graph has diameter four.

Below 6+6 the earlier degree argument applies: only C10 can be connected, and it has an l1 metric for every port set. At 6+6 a crossing block is cubic; diameter three is equivalent to requiring that every pair of rows and every pair of columns of the binary adjacency matrix have a common 1. There is exactly one such graph up to independent shore relabeling, with decimal row masks

    [7,11,28,44,49,50].

This is by exhaustive row masks: use three 1-bits per row, nondecreasing rows, exactly three per column, and canonicalize under all 720 column permutations followed by row sorting. The replay below enumerates rather than assuming the small graph classification.

## Port choices in this one graph

For up to two arbitrary ports the distance-plane construction works. For three ports on one shore nothing works. For 2+1 record two integers: number s of common neighbors of the two same-shore ports, and number b of their neighbors at the singleton (0, 1, or 2). Exactly (s,b)=(1,0) and (2,1) work. For four ports, exactly three labeled choices work, all 2+2: the 2×2 crossing edges among the ports form a perfect matching and each same-shore pair has two common neighbors. No larger port set works.

Every positive case in the replay has a unit-weight subset of admissible cuts covering every edge; every negative case has an edge uncovered by **all** admissible cuts. No solver tolerances are needed to decide those cases. The classification data are all readable from the named neighborhoods of the marks: adjacency at the singleton, common-neighbor counts, and literal marked 2×2 crossing mask. Thus matching these neighborhoods cannot hide feasibility at 6+6, even if different marked placements on the same underlying graph are allowed. At 7+7 the earlier two-switch preserves exactly those neighborhoods and defeats feasibility, establishing the minimum.

## Replay

The first function enumerates the unique diameter-three cubic bipartite graph. The second enumerates every port set of at least three sites and all potential root-monotone cuts. Each count is listed as [positive unit cover, uncovered edge, neither]; the final category is zero throughout. The 2+2 key lists the common-neighbor counts on each shore and the normalized 2×2 distance word (1=edge, 3=missing).

```javascript
console.log((()=>{
let re=[],p=[];function perm(v){if(v.length===6){p.push(v);return;}for(let i=0;i<6;i++)if(!v.includes(i))perm([...v,i]);}perm([]);
const pop=x=>{let r=0;while(x){x&=x-1;r++;}return r};const masks=Array.from({length:64},(_,i)=>i).filter(i=>pop(i)===3),seen=new Set();
function rec(L,C,j){if(L.length===6){
if(L.some((x,i)=>L.slice(i+1).some(y=>!(x&y))))return;let z=Array(6).fill(0);for(let i=0;i<6;i++)for(let j=0;j<6;j++)if(L[i]>>j&1)z[j]|=1<<i;if(z.some((x,i)=>z.slice(i+1).some(y=>!(x&y))))return;
const w=L.reduce((s,x)=>64*s+x,0);if(seen.has(w))return;re.push(L);for(let q of p){let X=L.map(m=>q.reduce((a,v,i)=>a|((m>>v&1)<<i),0)).sort((a,b)=>a-b);seen.add(X.reduce((s,x)=>64*s+x,0));}return;}
for(let i=j;i<masks.length;i++){let m=masks[i],B=C.map((x,k)=>x+(m>>k&1));if(B.some(x=>x>3||x+5-L.length<3))continue;rec([...L,m],B,i);}
}rec([],Array(6).fill(0),0);
return re;})());
console.log((()=>{
const rows=[7,11,28,44,49,50], E=rows.flatMap((m,i)=>Array.from({length:6},(_,j)=>j).filter(j=>m>>j&1).map(j=>[i,6+j]));const d=(x,y)=>x===y?0:(x<6)===(y<6)?2:(x>=6?rows[y]>>(x-6):rows[x]>>(y-6))&1?1:3;
let C=[];for(let s=1;s<2048;s++){let P=0,t=x=>s>>x&1;for(let p=0;p<12;p++)if(E.every(([x,y])=>{if(d(p,x)>d(p,y))[x,y]=[y,x];return t(x)===t(p)||t(y)!==t(p)}))P|=1<<p;if(P)C.push([s,P]);}
const pop=x=>{let c=0;while(x){x&=x-1;c++;}return c};let out={},unknown=[];for(let p=1;p<4096;p++)if(pop(p)>=3){
const cs=C.filter(([_,q])=>(p&q)===p).map(x=>x[0]);const k=pop(p), ports=Array.from({length:12},(_,i)=>i).filter(i=>p>>i&1);
let anyZero=E.some(([x,y])=>cs.every(s=>!((s>>x^s>>y)&1))),N=cs.length,weights;
for(let m=1;m<(1<<N)&&N<20;m++)if(E.every(([x,y])=>cs.reduce((r,s,i)=>r+((m>>i)&((s>>x^s>>y)&1)),0)===1)){weights=cs.filter((_,i)=>m>>i&1);break;}
const sideA=ports.filter(x=>x<6),sideB=ports.filter(x=>x>=6);
let sig=[sideA.length,sideB.length].sort().join();
if(k===3){if(sideA.length&&sideB.length){const X=sideA.length===2?sideA:sideB,Y=sideA.length===1?sideA[0]:sideB[0];sig+=":"+X.filter(x=>d(x,Y)===1).length+":"+Array.from({length:12},(_,j)=>j).filter(j=>d(X[0],j)===1&&d(X[1],j)===1).length;}else{const X=sideA.length?sideA:sideB;sig+=":"+Array.from({length:12},(_,j)=>j).map(j=>X.filter(x=>d(x,j)===1).length).sort().join("");}}
if(k===4&&sideA.length===2&&sideB.length===2){let a=sideA,b=sideB,R=[];let h=(x,y)=>Array.from({length:12},(_,i)=>i).filter(z=>d(x,z)===1&&d(y,z)===1).length;for(let s of [0,1])for(let t of [0,1])R.push([d(a[s],b[t]),d(a[s],b[1-t]),d(a[1-s],b[t]),d(a[1-s],b[1-t])].join(""));sig+=":"+h(...a)+":"+h(...b)+":"+R.sort()[0];} out[k]??={};out[k][sig]??=[0,0,0];out[k][sig][weights?0:anyZero?1:2]++;
if(!weights&&!anyZero){let A=E.map(([x,y])=>[...cs.map(s=>(s>>x^s>>y)&1),1]),r=0;for(let i=0;i<N;i++){let f=A.findIndex((z,j)=>j>=r&&Math.abs(z[i])>1e-8);if(f<0)continue;[A[f],A[r]]=[A[r],A[f]];let w=A[r][i];A[r]=A[r].map(x=>x/w);for(let j=0;j<A.length;j++)if(j!==r){let c=A[j][i];A[j]=A[j].map((x,l)=>x-c*A[r][l]);}r++;}
if(!A.slice(r).some(x=>Math.abs(x.at(-1))>1e-8))unknown.push([p,cs,r,A.slice(0,r)]);}
}
return {out,unknown:unknown.slice(0,5),len:unknown.length};})());
```

This is a local cut-metric distinction, not a counterexample to the global Erdős bound. Comparing [the complete double-matching checklist](https://github.com/eliottcassidy2000/math/commit/b7f7cb4fa1de5080f0f5950b0057500330fdf520), [the threshold LP](https://github.com/eliottcassidy2000/math/commit/06e2ecc0ad4debccf7cebd76a0aa93684d3cdc12), and [the three-port completion lens](https://github.com/eliottcassidy2000/each-problem/commit/1d80b14b67cbcaba952fd8c3fbe01fc1381598b3) separates named local information from unrestricted elongation of the missing components.
