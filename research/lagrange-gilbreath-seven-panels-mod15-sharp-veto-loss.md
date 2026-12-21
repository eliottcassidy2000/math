# One local mod-5 veto can be lost, but exactly five pairs are dangerous

This is a robustness check for [Hardy's zero-supplied-residue mod-15 wheel](https://github.com/eliottcassidy2000/math/blob/7de67e42977186e23f74d4f041a641b3e840b4f9/research/hardy-gilbreath-seven-panels-zero-residue-reads-mod15-wheel.md). The earlier [raw panel data](https://github.com/eliottcassidy2000/math/blob/7f72c7f75942c4daeaec77a77ff9ba319d38cca2/research/euclid-gilbreath-seven-panels-direct-indexed-mod-three-certificate.md) give the width-four half-gap bands and parity. The [boundary-state atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/c1288d54a29fcabb2f065b42665f468f38a2a492/concepts/curvature-and-duality/boundary-state-digest-sierpinski-lucas-dimers.md) is the comparison: a marked forbidden local state is different from reading the complete residue.

The full mod-15 check needs no supplied residue value. This test relaxes only its exclusion of a multiple of 5 at selected indexed positions. It still rejects a multiple of 3 everywhere, and chooses every possible nonzero initial residue mod 3 that obeys the remaining mod-5 vetoes. In particular the mod-5 veto is allowed to be lost at the first or last position, as well as in the interior.

**Result.** The seven apices remain certified after dropping any one local mod-5 veto. For two veto losses, a wrong apex is possible at exactly these five unordered pairs of position labels:
    
    {8,863; 8,933}
    {1,551,289; 1,551,619}
    {1,551,371; 1,551,619}
    {1,551,887; 1,551,919}
    {1,551,887; 1,551,943}.

The small pair affects only the panel ending at 8,933. Each of the other four pairs is harmful in *both* of the panels ending at 1,552,079 and 1,552,121. The resulting wrong apices in these cases are compatible with the relaxed wheel, not new actual prime panels. Whole residue corruption and dropping the mod-3 veto are not covered.

## Exact check

Track the running residue mod 15 and a counter for how many indices are divisible by 5, rejecting multiples of 3 along the whole tape. Rather than replay each pair of erased positions separately, record the positions where the mod-5 veto would have fired, keeping only tapes where that record has size at most two. A bad record of size exactly two proves that pair is harmful, while the absence of a bad record of size zero or one proves safety for any single loss. Positions are labeled by their magnitudes in the observed prime list solely to name indices; these magnitudes do not constrain candidate tapes. The depth fold is computed by maintaining the most recent right diagonal: appending x makes its new bottom entries x, |x−old[0]|, and so on. This is equivalent to the usual triangular fold and avoids refolding the whole input at each leaf.

Before folding, with up to one omitted veto the seven panels have 317, 266, 9,384, 3,064, 3,208, 17,064, and 15,432 allowed (start, tape) pairs, respectively. With up to two the numbers of bad pairs per panel are 9,0,0,0,0,890,734. The replay checks all five named pairs simultaneously.

~~~js
const specs=[[10,8933],[10,8951],[30,1446829],[30,1446889],[30,1446901],[30,1552079],[30,1552121]];
const capped=[1446719,1551731,1551853,1551733,8887,1446689,1551961];
const N=1552121,com=new Uint8Array(N+1);
for(let i=2;i*i<=N;i++)if(!com[i])for(let j=i*i;j<=N;j+=i)com[j]=1;
const P=[];for(let i=3;i<=N;i+=2)if(!com[i])P.push(i);
const starts=new Set(specs.flatMap(([d,p])=>{
 const e=P.indexOf(p);return P.slice(e-d-22,e-d);
}));
const marks=new Set([...starts,...capped]);
const apex=w=>{let a=w.slice();for(let j=a.length-1;j>0;j--)for(let i=0;i<j;i++)a[i]=Math.abs(a[i]-a[i+1]);return a[0];};


const out=[];
for(const [d,p] of specs){const e=P.indexOf(p),Q=P.slice(e-d-22,e+1),
  raw=Q.slice(1).map((q,j)=>(q-Q[j])/2), B=raw.map(x=>{const b=1+4*Math.floor((x-1)/4);return b+(b%2!==x%2?1:0);}),
  N=raw.length,goal=apex(raw), a=Array.from({length:N+1},()=>new Int16Array(N+1));
let found=null,stats=[];
for(let max=0;max<=2;max++){
 let n=0,bad=0, H=new Set(), w=[], bads=[];
 function go(j,s,k,initial){
  if(j===N){n++;if(a[j][j-1]!==goal){bad++;H.add(bads.join());if(!found)found=[max,initial,bads.slice(),w.slice(),a[j][j-1]];}return;}
  const old=a[j],cur=a[j+1];
  for(let x=B[j];x<=B[j]+2;x+=2){let v=(s+2*x)%15;
    if(v%3===0||k+(v%5===0)>max)continue;
    if(v%5===0)bads.push(Q[j+1]);w[j]=x;
    cur[0]=x;for(let l=1;l<=j;l++)cur[l]=Math.abs(old[l-1]-cur[l-1]);
    go(j+1,v,k+(v%5===0),initial);if(v%5===0)bads.pop();
  }
 }
 for(let s=1;s<15;s++)if(s%3&&+(s%5===0)<=max){bads=s%5===0?[Q[0]]:[];go(0,s,bads.length,s);}
 stats.push([n,bad,[...H]]);
 if(found||n>400000)break;
}
out.push([p,stats,found]);
}
const E=[...new Set(out.flatMap(([p,r])=>r[2][2]))].sort();
if(out.some(([p,r])=>r[0][1]||r[1][1]||r.length!==3)||
 E.join(";")!==[
 "8863,8933","1551289,1551619","1551371,1551619",
 "1551887,1551919","1551887,1551943"].sort().join(";")||
 out.map(([p,r])=>r[2][1]).join()!=="9,0,0,0,0,890,734")
 throw Error("veto-loss census");

~~~

A single lost veto is therefore harmless *uniformly on this finite candidate family*. It is still not a propagation theorem for the leading prime-2 wall.
