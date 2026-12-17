# Paley(7) frieze periods with bad shared edges: distance six

The [two period checks](https://github.com/eliottcassidy2000/abstract-structures/blob/484478eaddb43fd1a0fdf49ab794381df6adf7a1/abstract-concepts/paley-seven-fano-frieze-two-integral-periods.md) assume the fourteen oriented face sums vanish for the true edge cochain. Instead read **all 21 shared edges once**, with T arbitrary wrong edge values and S visible erased edges. The face checks computed from the reports may themselves now be wrong, and are not trusted as separate observations.

**Exact result.** For any nontrivial abelian coefficient group, one can recover the actual closed edge cochain, hence both integer or modular periods, iff
```
2T+S <= 5.
```
Thus two wrong shared edges can be corrected, as can five erased shared edges. Three wrong edges can conceal a nonzero winding. This model differs from [errors in independently reported transitive-triangle sums](https://github.com/eliottcassidy2000/math/blob/972c87a1e200a20ebe9e41183d267def6c87ff39/research/ramanujan-paley-seven-sharp-noisy-integral-period-reads.md).

## Proof using the dual support

Orient faces consistently by reversing one color of the bipartite dual. A closed primal cochain is then a conserved flow on the dual graph: the two contributions of one shared edge are opposite. A nonzero flow over an abelian group cannot have a degree-one vertex in its support, so the finite support contains a cycle. The dual graph is the girth-six Heawood graph; the replay below verifies the girth directly. Thus distinct closed cochains differ on at least six edges. If two candidates both fit received values, their difference is supported on at most 2T+S edges. This proves uniqueness and gives a decoder: solve the face equations while allowing a chosen support of at most T disagreements among the known edges; the promise gives existence, and feasible candidates all agree.

The length-six minimum is witnessed by circulating one nonzero coefficient on a dual hexagon. The 28 dual hexagons split into seven contractible and twenty-one noncontractible. Using the two named primal winding queries (0,6,5,0) and (0,6,3,0), the latter have period vectors, up to overall sign, (1,0),(0,1),(1,1), seven in each class. In particular a primitive one-coordinate obstruction exists over every nontrivial coefficient group. If 2T+S>=6, erase up to S of its six support edges, then split the remaining support observations between the zero cochain and the hexagonal flow. Both explanations fit; one has a nonzero period. This proves the sharp threshold even for recovering only the periods.

## Exact small replay

```js
const mod=x=>(x%7+7)%7,F=new Set([1,2,4]),T=[];
for(let a=0;a<7;a++)for(let b=a+1;b<7;b++)for(let c=b+1;c<7;c++){
 const u=F.has(b-a),v=F.has(c-b),w=F.has(mod(a-c));
 if(u===v&&v===w)T.push(u?[a,b,c]:[a,c,b]);
}
const K=new Map(), key=(a,b)=>Math.min(a,b)+","+Math.max(a,b);
T.forEach((v,i)=>v.forEach((a,k)=>{
 const b=v[(k+1)%3],s=key(a,b);if(!K.has(s))K.set(s,[]);K.get(s).push(i);
}));
const A=T.map(()=>[]);
for(const [s,a] of K){if(a.length!==2)throw Error("edge incidence");const [i,j]=a;A[i].push([j,s]);A[j].push([i,s]);}
const col=T.map(()=>0),Q=[0];col[0]=1;
for(const i of Q)for(const [j] of A[i])if(!col[j]){col[j]=-col[i];Q.push(j);}else if(col[j]===col[i])throw Error("dual color");
const cycles=new Map();let min=99;
for(let i=0;i<T.length;i++){
 function dfs(w,edges){
  const j=w.at(-1);
  for(const [u,e] of A[j])if(u===i&&w.length>=3){
   min=Math.min(min,w.length);if(w.length!==6)continue;
   const k=[...w].sort((a,b)=>a-b).join();
   const flow=new Map(edges.concat([[j,e]]).map(([a,c])=>[c,col[a]]));
   const sum=v=>v.reduce((z,a,h)=>{
    const b=v[(h+1)%v.length];return z+(flow.get(key(a,b))??0)*(F.has(mod(b-a))?1:-1);
   },0);
   let [x,y]=[sum([0,6,5]),sum([0,6,3])];if(x<0||(!x&&y<0)){x=-x;y=-y;}
   cycles.set(k,[x,y].join());
  } else if(u>i&&!w.includes(u)&&w.length<6)dfs([...w,u],[...edges,[j,e]]);
 }
 dfs([i],[]);
}
const hist={};for(const s of cycles.values())hist[s]=(hist[s]??0)+1;
if(min!==6||cycles.size!==28||T.length!==14||K.size!==21||
 ["0,0","1,0","0,1","1,1"].some(s=>hist[s]!==7))throw Error("dual systole");
```

The only premise on the true reports is closure on the actual torus faces. This is a marked finite geometry, not a proof of a physical Mondrian seam or an absolute-shtuka construction.
