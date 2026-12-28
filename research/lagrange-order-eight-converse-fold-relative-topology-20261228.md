# Order-eight converse folding: fifteen liftable homology classes are killed by flag completion

Let X be the unmerged edit metagraph's flag complex, Y the flag complex of the converse-folded simple graph, and L the image of X in Y (coherently liftable simplices). This is the same convention as the [order-seven relative localization](https://github.com/eliottcassidy2000/math/commit/d8e6bf9544a07f52fefb180992644791d48621f9). At order eight,

    H_3(Y,L;Z) = Z^15,    H_2(Y,L;Z) = Z^3200,
    ker[H_2(L;Z) → H_2(Y;Z)] = Z^15,

with primitive kernel. In particular the order-seven injectivity argument does not carry over. Four independent primitive classes in that kernel are literal tetrahedral boundary spheres: each face is liftable, but the four faces do not admit a common tetrahedral lift. These are classes killed by flag completion, not the branched-cover index-two cokernel classes in the [order-seven sphere witnesses](https://app.slack.com/archives/C0CR5PHT4LR/p1798444125872129). The latter question at order eight remains open in this calculation.

## Exact counts and ranks

The ordinary graph has 6,880 vertices and 91,161 edges; its fold has 3,528 vertices, 45,550 edges, 14,184 triangles, 453 tetrahedra and two four-simplices. Every vertex and edge lifts; 3,352 triangles and 169 tetrahedra do not. Both four-simplices have all five tetrahedral faces unliftable and their vertex sets are disjoint; there is no higher simplex. The relative d3 has 152 integral unit pivots and zero residual. Its kernel has rank 17, and the two disjoint relative d4 columns split off primitively (each has an entry ±1 and they have disjoint supports). This proves the relative groups.

The corresponding absolute d3 matrices for Y and L have, respectively, 451 and 284 unit pivots and no residual. Both H2 groups are consequently torsion-free. The two absolute d4 columns span the rank-two kernel primitively, proving H3(Y)=0. From the long exact sequence the rank-fifteen relative H3 injects into H2(L) as the kernel in question, and the kernel is primitive since its quotient embeds into the free H2(Y). Equivalently the rank drop is 451−284−152=15.

The four missing tetrahedra with all faces in L have vertices listed below, in the bit convention of the replay (canonical minimum within nondecreasing outdegree order, then minimum of the two converse representatives). Their four oriented boundary columns increase d3(L)'s rank from 284 to 288 with unit pivots and zero residual, proving independence and primitivity of the four generated classes in H2(L), hence in the kernel. This explicitly locates four of the fifteen killed directions; it does not classify the remaining eleven as surfaces.

    264740059 265264591 265268731 265279455
    264740059 264740079 264740443 265264591
    266837211 267361743 267365883 267376607
    266837211 266837231 266837595 267361743

## Reproducible exact replay (plain JavaScript)

```js

function model(nMax){
 const bit=(i,j)=>j*(j-1)/2+i;
 let reps=[0], charts=[];
 for(let n=2;n<=nMax;n++){
   const full=(1<<(n*(n-1)/2))-1,memo=new Map;
   function canon(a){
     if(memo.has(a))return memo.get(a);
     const adj=Array(n).fill(0),deg=Array(n).fill(0);
     for(let j=1;j<n;j++)for(let i=0;i<j;i++) {
       const yes=(a>>bit(i,j))&1, u=yes?j:i, v=yes?i:j; adj[u]|=1<<v;deg[u]++;
     }
     const rank=deg.slice().sort((a,b)=>a-b);
     const groups=rank.map(q=>deg.reduce((v,d,i)=>d===q?v|1<<i:v,0));
     let best=Infinity;
     const search=(p,used,v)=>{
       if(v>=best)return;
       const j=p.length;
       if(j===n){best=v;return;}
       for(let q=groups[j]&~used;q;q&=q-1){const x=31-Math.clz32(q&-q);let y=v;
         for(let i=0;i<j;i++)if(adj[x]>>p[i]&1)y|=1<<bit(i,j);
         p.push(x);search(p,used|1<<x,y);p.pop();
       }
     };search([],0,0);memo.set(a,best);return best;
   }
   const prev=reps;reps=[...new Set(prev.flatMap(a=>Array.from({length:1<<(n-1)},(_,w)=>canon(a|w<<bit(0,n-1)))))].sort((a,b)=>a-b);
   if(n<6)continue;
   const ind=new Map(reps.map((a,i)=>[a,i])),adj=reps.map(()=>new Set), rev=reps.map(a=>ind.get(canon(a^full)));
   for(let i=0;i<reps.length;i++)for(let j=0;j<n*(n-1)/2;j++){let k=ind.get(canon(reps[i]^1<<j));if(i!==k)adj[i].add(k);}
   const lead=rev.map((j,i)=>Math.min(i,j)), leaders=lead.flatMap((j,i)=>i===j?[i]:[]), sq=leaders.map(()=>new Set),lid=new Map(leaders.map((a,i)=>[a,i]));
   for(let i=0;i<reps.length;i++)for(const j of adj[i]){let a=lid.get(lead[i]),b=lid.get(lead[j]);if(a!==b)sq[a].add(b);}
   const fibers=leaders.map(i=>i===rev[i]?[i]:[i,rev[i]]);
   const lift=(abc)=>{const p=[];function check(j){if(j===abc.length)return true;for(const x of fibers[abc[j]])if(p.every(y=>adj[x].has(y))){p.push(x);if(check(j+1))return true;p.pop();}return false;}return check(0);};
   const rows=new Map(),cols=[],tri=[],tet=[];
   for(let a=0;a<sq.length;a++)for(const b of sq[a])if(b>a)for(const c of sq[b])if(c>b&&sq[a].has(c)){
     let T=[a,b,c];tri.push(T);if(!lift(T))rows.set(T.join(),rows.size);
     for(const d of sq[c])if(d>c&&sq[a].has(d)&&sq[b].has(d))tet.push([a,b,c,d]);
   }
   let gap=0;
   for(let T of tet)if(!lift(T)){let C=new Map;for(let i=0;i<4;i++){let j=rows.get(T.filter((_,k)=>k!==i).join());if(j!==undefined)C.set(j,i%2?-1:1);}if(C.size===0)gap++;cols.push(C);}
   const col0=cols.map(c=>[...c]),E=adj.reduce((v,a)=>v+a.size,0)/2,FE=sq.reduce((v,a)=>v+a.size,0)/2;
   let piv=0;
   for(let j=0;j<cols.length;j++){if(!cols[j].size)continue;let qi=[...cols[j]].find(([,v])=>Math.abs(v)===1);
     if(!qi){const k=cols.findIndex((c,i)=>i>j&&[...c.values()].some(v=>Math.abs(v)===1));if(k<0)break;[cols[j],cols[k]]=[cols[k],cols[j]];qi=[...cols[j]].find(([,v])=>Math.abs(v)===1);}
     const [p,v]=qi;for(let k=j+1;k<cols.length;k++)if(cols[k].has(p)){const scale=cols[k].get(p)*v;for(const [r,z] of cols[j]){const val=(cols[k].get(r)??0)-z*scale;if(!Number.isSafeInteger(val))throw Error('integer overflow');if(val)cols[k].set(r,val);else cols[k].delete(r);}}
     cols[j].clear();piv++;
   }
   charts.push({n,V:reps.length,E,FV:sq.length,FE,T:tri.length,Q:tet.length,relT:rows.size,relQ:cols.length,gap,piv,remaining:cols.filter(c=>c.size).length,signature:[[...rows].slice(0,3),col0.slice(0,3)],data:n===8?{reps,rev,adj:adj.map(a=>[...a]),leaders,sq:sq.map(a=>[...a]),tri,tet,unlift:[...rows.keys()]}:undefined});
 }
 return charts;
}
function absolute(data){
const {rev,adj,leaders,tri,tet,unlift,reps}=data;

const adjS=adj.map(a=>new Set(a)), ul=new Set(unlift);
function lift(s){const p=[];function ck(j){if(j===s.length)return true;const a=leaders[s[j]],b=rev[a];for(const x of a===b?[a]:[a,b])if(p.every(y=>adjS[x].has(y))){p.push(x);if(ck(j+1))return true;p.pop();}return false;}return ck(0);}
const face=t=>t.map((_,i)=>t.filter((_,j)=>i!==j).join());const id=new Map(tri.map((a,i)=>[a.join(),i]));
function unit(all){let cols=all.map(t=>new Map(face(t).map((k,i)=>[id.get(k),i%2?-1:1]))),piv=0;
 for(let j=0;j<cols.length;j++){if(!cols[j].size)continue;let qi=[...cols[j]].find(([,v])=>Math.abs(v)===1);
 if(!qi){const k=cols.findIndex((c,i)=>i>j&&[...c.values()].some(v=>Math.abs(v)===1));if(k<0)break;[cols[j],cols[k]]=[cols[k],cols[j]];qi=[...cols[j]].find(([,v])=>Math.abs(v)===1);}
 const [p,v]=qi;for(let k=j+1;k<cols.length;k++)if(cols[k].has(p)){const scale=cols[k].get(p)*v;for(const [r,z] of cols[j]){const val=(cols[k].get(r)??0)-z*scale;if(!Number.isSafeInteger(val))throw Error("integer overflow");if(val)cols[k].set(r,val);else cols[k].delete(r);}}
 cols[j].clear();piv++;}
 return [piv,cols.filter(c=>c.size).length];
}
const liftT=tet.filter(lift),gaps=tet.filter(t=>!lift(t)&&face(t).every(k=>!ul.has(k)));

const N=sq.map(x=>new Set(x)), five=[];
for(const T of tet) for(const v of N[T[3]]) if(v>T[3]&&T.slice(0,3).every(a=>N[a].has(v)))five.push([...T,v]);
if(five.length!==2 || new Set(five.flat()).size!==10 ||
   five.some(t=>t.some((_,i)=>lift(t.filter((_,j)=>j!==i)))))throw Error("four-simplex certificate");
return {y:unit(tet),l:unit(liftT),lg:unit(liftT.concat(gaps)),gaps:gaps.map(t=>t.map(v=>reps[leaders[v]]))};

}
const chart=model(8).at(-1);
const {data,...summary}=chart;
const report=absolute(data);
if(summary.V!==6880 || summary.E!==91161 || summary.FV!==3528 || summary.FE!==45550 ||
   summary.T!==14184 || summary.Q!==453 || summary.relT!==3352 || summary.relQ!==169 ||
   summary.gap!==4 || summary.piv!==152 || summary.remaining!==0 ||
   String(report.y)!=="451,0" || String(report.l)!=="284,0" || String(report.lg)!=="288,0")
  throw Error("rank certificate");
```

Archive perspectives: [self-line law](https://github.com/eliottcassidy2000/math/blob/6cb892f2cb39cf37057a0d2aaa992a4e45574c3f/00-navigation/SESSION-LOG.md#L9523-L9528) distinguishes fixed objects from paired orbit counts; [cube antipodal quotient](https://github.com/eliottcassidy2000/math/blob/6cb892f2cb39cf37057a0d2aaa992a4e45574c3f/00-navigation/SESSION-LOG.md#L36869-L36874) motivates separating the label quotient from the subsequent flag completion; [Baer near-miss](https://github.com/eliottcassidy2000/math/blob/6cb892f2cb39cf37057a0d2aaa992a4e45574c3f/00-navigation/SESSION-LOG.md#L63771-L63776) warns against identifying carriers from scalar counts. The [independent order-eight edge census](https://github.com/eliottcassidy2000/each-problem/commit/d12055fe43565db414458675c50b92b4578b3a44) also verifies the base count; none of its Hamilton data enters these chain computations.
