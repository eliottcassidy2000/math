# A single four-state chart rules out Hoffman–Singleton triangle holes

**Result.** Take nonnegative integer demands on the two switch-state charts and the retained physical-edge chart. If either switch-state chart has at most four positive demands, every nonnegative rational filling has a nonnegative integer filling. The other switch-state chart and the retained-label chart are unrestricted. This extends [the four-states-on-both-sides result](https://github.com/eliottcassidy2000/math/commit/78d8977e735ffda0138d11d740763d8caf3b1439), not merely its mass-four corollary. In particular, following [Hardy's decagon check](https://github.com/eliottcassidy2000/math/commit/38d9f9362407eca174e3faa807e3fe954afd3513), a mass-five hole must use five distinct states on both sides and have a state-support core with at least two independent cycles. This is for the degree-seven singleton chart, not an unrestricted Moore-57 obstruction.

## Support reduction

Project a triangle onto its edge in the bipartite switch-state graph. The label on each switch edge is the unique common physical edge of the two states. Thus a filling has prescribed integer state margins and label sums. The graph has no 4-cycles. Restrict to the subgraph of possible edges between positive-demand states. Repeatedly peel degree-one vertices: their unique edge carries exactly the remaining state margin, which is integral and nonnegative by rational feasibility. Subtract it from the other state and from the label target; isolate or remove zero-degree vertices. The remaining core still has at most four vertices on the small side.

For a vertex of degree d on the other side, charge its unordered pairs of neighbors to the small side. Distinct vertices never use the same pair. If any vertex has degree at least three, it uses at least three of the six pairs, and there are at most three other vertices in the core. This is the previous at-most-four-on-both-sides theorem. Otherwise every vertex on the other side has degree exactly two. Contract each length-two passage through one of these vertices to a single edge on the small side. The result is a simple graph on at most four vertices with minimum degree two (if nonempty). Its possibilities are a triangle, a quadrilateral, K4 minus one edge, or K4. The first two are switch cycles of length six or eight and are also covered by the earlier theorem. The two new cases are the (2,4,4) theta and the fully subdivided K4.

This is a transport refinement in the spirit of the historical [degree-resolved Hall cuts](https://github.com/eliottcassidy2000/math/commit/17a57f0999edb705bf5b4eede7989064c5e6b357) revisited by the Slack archive draw: keep state constraints exact before projecting. Here the state-margin equations leave a circulation lattice, so the corresponding refinement uses its small core and the projected lattice's maximal minors, not another aggregate cut.

## The two new cores

Fix an integral, possibly signed, state flow by solving on a spanning tree. Orient all original edges from one chart to the other, negating margins on the latter. All flows with those state margins differ from the tree flow by circulations. Use fundamental cycle vectors as an integral basis; the columns of V record the alternating sums of the retained labels. We need Vt equal to the integral residual label target.

* **Subdivided K4 minus one edge.** Use each long path against the short path, orienting both long paths from the same endpoint. The two cycle vectors are an integral basis (each has a different long path). With a chosen endpoint fixed, the exact census has 59,400 choices: 55,800 have rank two and gcd of 2-minors one. The remaining 3,600 have rank one and gcd of entries one. In the rank-one cases one column is zero or the two columns are equal; the null direction is one of the two basis cycles or their difference, in each case an oriented simple cycle.
* **Subdivided K4.** On the unsubdivided K4 with vertices 0,a,b,c take the oriented triangles (0,a,b), (0,b,c), (0,c,a), namely the fundamental cycles of the star at 0. At fixed 0, 7,440 cores have label rank three and gcd of 3-minors one. The other 1,440 have rank two and gcd of 2-minors one, and a zero projected direction from a simple triangle: one basis cycle, or the sum of all three (the triangle abc). The replay also tests the three pair-sums, which would yield a quadrilateral direction; none is needed.

In every case the gcd condition saturates the image of V in its rational span, by Smith normal form. Thus an integral label target attainable rationally has an integer parameter solution, giving a signed integral flow with the required state and label sums. At full rank it is the unique flow and hence nonnegative. Otherwise all solutions lie on an affine line directed by a simple cycle, whose edge entries in the original switch graph are 0 or ±1. The nonnegative part of this line is a nonempty closed interval with integer endpoints (or unbounded bounds may be dropped). Choose an integer parameter on the interval. Restore the peeled edges to finish. Saturation alone would not prove nonnegativity in the rank-deficient cases; the unit cycle direction is what does that.

## Exact replay (plain JavaScript)

Build the 50-vertex Hoffman–Singleton graph, its 350 induced 10-edge matchings, and the switch graph by the singleton intersection relation. Confirm vertex transitivity from five explicit permutations and test all rooted cores. For the theta, start with the two-edge passage and enumerate two internally disjoint length-four paths. For the subdivided K4, enumerate three other vertices whose six pairs have distinct common-neighbor witnesses. All gcd calculations are on small exact integers. Run the entire block with Node or another JavaScript engine.

```js
console.log(new Function(`
const H=Array.from({length:50},()=>[]);function e(a,b){H[a].push(b);H[b].push(a)}
for(let i=0;i<5;i++)for(let x=0;x<5;x++){
e(5*i+x,5*i+(x+1)%5);e(25+5*i+x,25+5*i+(x+2)%5);
for(let j=0;j<5;j++)e(5*i+x,25+5*j+(x+i*j)%5)
}
const E=[];for(let i=0;i<50;i++)for(const j of H[i])if(j>i)E.push([i,j]);E.sort(([a,b],[c,d])=>a-c||b-d);
const bits=E.map((_,i)=>1n<<BigInt(i)),I=new Map(bits.map((x,i)=>[x,i]));
const A=E.map(([a,b])=>E.reduce((m,[u,v],j)=>a!==u&&a!==v&&b!==u&&b!==v&&!H[a].includes(u)&&!H[a].includes(v)&&!H[b].includes(u)&&!H[b].includes(v)?m|bits[j]:m,0n));
const S=[];let calls=0;
function walk(P,Q){calls++;if(Q.length===10){S.push(Q);return;}
 let order=[],color=[],left=P;
 for(let c=1;left;c++){let B=left;while(B){const k=B&-B,j=I.get(k);order.push(j);color.push(c);left^=k;B&=~(k|A[j]);}}
 for(let i=order.length-1;i>=0;i--){if(Q.length+color[i]<10)return;let j=order[i];walk(P&A[j],[...Q,j]);P^=bits[j];}
}
walk((1n<<BigInt(E.length))-1n,[]);
const n=S.length;if(n!==350)throw Error('matching count');
const M=S.map(m=>[m.reduce((x,i)=>x|1n<<BigInt(i),0n), m.reduce((x,i)=>x|1n<<BigInt(E[i][0])|1n<<BigInt(E[i][1]),0n)]);
function pc(x){let n=0;while(x){x&=x-1n;n++}return n}
const tags=["10,20","1,2","0,5","0,7","0,10","1,10","2,12"];
const R=M.map(([a,b])=>new Uint8Array(M.map(([x,y])=>tags.indexOf([pc(a&x),pc(b&y)].join(',')))));

const gs = [[0,1,2,3,4,22,23,24,20,21,19,15,16,17,18,11,12,13,14,10,8,9,5,6,7,35,36,37,38,39,30,31,32,33,34,25,26,27,28,29,45,46,47,48,49,40,41,42,43,44],[0,1,41,8,35,15,16,48,3,33,27,29,14,13,12,5,6,32,23,49,20,21,39,18,42,25,26,10,28,11,30,36,17,9,38,4,31,44,34,22,45,2,24,47,37,40,46,43,7,19],[0,4,3,2,1,12,11,10,14,13,24,23,22,21,20,6,5,9,8,7,18,17,16,15,19,45,49,48,47,46,30,34,33,32,31,40,44,43,42,41,25,29,28,27,26,35,39,38,37,36],[7,6,5,9,8,16,15,19,18,17,0,4,3,2,1,14,13,12,11,10,23,22,21,20,24,40,44,43,42,41,27,26,25,29,28,39,38,37,36,35,46,45,49,48,47,33,32,31,30,34],[1,0,4,34,31,19,15,47,21,43,13,28,23,24,37,7,27,17,38,6,48,10,11,42,9,46,25,49,20,5,41,35,44,8,22,26,40,29,16,14,2,30,3,32,33,36,45,39,12,18]];
const ids=new Map(E.map(([a,b],i)=>[a*50+b,i]));
const state=new Map(S.map((s,i)=>[s.slice().sort((a,b)=>a-b).join(','),i]));
const perms=gs.map(p=>{
 if(new Set(p).size!==50)throw Error('permutation');
 const es=E.map(([a,b])=>ids.get(Math.min(p[a],p[b])*50+Math.max(p[a],p[b])));
 if(es.some(i=>i===undefined))throw Error('not an automorphism');
 return S.map(s=>state.get(s.map(i=>es[i]).sort((a,b)=>a-b).join(',')));
});
const orb=new Set([0]);for(const i of orb)for(const p of perms)orb.add(p[i]);
if(orb.has(undefined)||orb.size!==350)throw Error('not transitive');

function two(){

const N=R.map(row=>[...row.keys()].filter(i=>row[i]==1));const lab=(a,b)=>S[a].find(k=>S[b].includes(k));
function gcd(a,b){return b?gcd(b,a%b):Math.abs(a)}
let r={},c=0,ex={}; for(let v=1;v<350;v++){const u=N[0].find(b=>R[b][v]==1);if(u===undefined) continue;let p=[];
for(let x of N[0])for(let y of N[x])for(let z of N[y])if(x!==u&&z!==u&&y!==0&&y!==v&&x!==z&&R[z][v]==1)p.push([x,y,z]);
let root=[lab(0,u),lab(u,v)];
function step([x,y,z]){let a=new Int8Array(175);for(let [s,t] of [[0,x],[y,z],[u,v]])a[lab(s,t)]++;for(let [s,t] of [[x,y],[z,v],[0,u]])a[lab(s,t)]--;return a}
for(let i=0;i<p.length;i++)for(let j=0;j<i;j++)if(p[i].every(s=>!p[j].includes(s))){let a=step(p[i]),b=step(p[j]);let k=[...a.keys()].filter(s=>a[s]||b[s]),d=0;for(let s of k)for(let t of k)d=gcd(d,a[s]*b[t]-a[t]*b[s]);let g=0;for(let s of k)g=gcd(g,gcd(a[s],b[s]));if(!d&&g&&!(a.every(x=>!x)||b.every(x=>!x)||a.every((x,s)=>x===b[s])))throw Error('rank-one noncircuit');const key=[g,d].join(',');r[key]=(r[key]||0)+1;c++;}}
return {r,c,ex};
}
function three(){

const N=R.map(row=>[...row.keys()].filter(i=>row[i]==1));const C=R.map(()=>new Int16Array(350).fill(-1));for(let i=0;i<350;i++)for(let b of N[i])for(let j of N[b])if(i!==j){if(C[i][j]!==-1) throw Error("C4");C[i][j]=b}
const lab=(a,b)=>S[a].find(k=>S[b].includes(k));
function gcd(a,b){return b?gcd(b,a%b):Math.abs(a)}
function vec(seq){const a=new Int8Array(175);for(let k=0;k<seq.length;k++){let i=seq[k],j=seq[(k+1)%seq.length],b=C[i][j];a[lab(i,b)]++;a[lab(j,b)]--;}return a}
function check(V){const K=[...V[0].keys()].filter(k=>V.some(a=>a[k]));let g1=0,g2=0,g3=0;for(let i of K)for(let v of V)g1=gcd(g1,v[i]);for(let i of K)for(let j of K)if(i<j)for(let a=0;a<V.length;a++)for(let b=a+1;b<V.length;b++)g2=gcd(g2,V[a][i]*V[b][j]-V[a][j]*V[b][i]);if(V.length===3){const [a,b,c]=V;for(let i of K)for(let j of K)if(i<j)for(let k of K)if(j<k)g3=gcd(g3,a[i]*(b[j]*c[k]-b[k]*c[j])-a[j]*(b[i]*c[k]-b[k]*c[i])+a[k]*(b[i]*c[j]-b[j]*c[i]));}if(!g3&&g2){let z=[1,2,4,3,5,6,7].find(m=>K.every(i=>V.reduce((x,v,j)=>x+((m>>j)&1)*v[i],0)===0));if(!z)throw Error('not a simple signed circuit');return [g1,g2,g3,z===7?'triangle':z===1||z===2||z===4?'triangle':'quadrilateral'].join(',')}return [g1,g2,g3].join(',')}
const U=[...C[0].keys()].filter(i=>C[0][i]>=0);let hist={},ex={};for(let a of U)for(let b of U)if(a<b&&C[a][b]>=0)for(let c of U)if(b<c&&C[a][c]>=0&&C[b][c]>=0&&new Set([C[0][a],C[0][b],C[0][c],C[a][b],C[a][c],C[b][c]]).size===6){let V=[vec([0,a,b]),vec([0,b,c]),vec([0,c,a])],key=check(V);hist[key]=(hist[key]||0)+1;}
return {hist,ex,N0:U.length};
}
const a=two(), b=three();if(a.r['1,0']!==3600||a.r['1,1']!==55800||a.c!==59400||b.hist['1,1,1']!==7440||b.hist['1,1,0,triangle']!==1440||Object.keys(b.hist).length!==2)throw Error('census');return { a:a.r,b:b.hist };

`)());
```
