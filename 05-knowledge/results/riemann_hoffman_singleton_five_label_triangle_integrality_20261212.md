# No Hoffman–Singleton triangle holes with at most five labels per compatibility component

For the Hoffman–Singleton triangle bank, suppose an integral demand has a nonnegative rational filling. If each component of its active physical-edge compatibility graph contains at most **five labels**, then the demand has a nonnegative integer filling. There is no mass restriction. In the new dense cases the state margins already determine the physical-label margins: **every switch circulation has zero label change**, even when the switch support has cycle rank two.

## Reduction and certificate

Use the bipartite switch graph between the two parity charts of maximum induced matchings. A switch has the label of the physical edge it retains. Two labels are compatible exactly when they can occur in an induced matching. Distinct compatibility components can be handled independently: a state cannot contain active labels from two components, and so the active switch edges of distinct components cannot meet.

The [unicyclic compatibility result](https://github.com/eliottcassidy2000/math/commit/d817c5e61c4640a846d96711f0f6852f83193862) handles components with at most one cycle. A connected component of order four with at least two cycles has at least five compatibility edges; one of order five has at least six. Smaller components cannot have two cycles. The five physical permutations from the [small-state-support replay](https://github.com/eliottcassidy2000/math/commit/a1087500e76379ff29e09e5fdb47a5faa7d7673f) preserve physical adjacency and hence both the switch graph and its retained-label map. Their orbit on the compatible unordered pair {2,13} has all 7,875 compatible pairs. Thus it suffices to enumerate sets containing {2,13}, without taking any quotient by alleged further symmetry.

In the table, the partition lists the nonzero **switch** cycle ranks of its connected components. All counts are for the pair-rooted census, not counts of orbits. A row may include disconnected compatibility graphs; checking them as well only enlarges the census.

| Labels | Minimum compatibility edges | Switch cycle ranks | Pair-rooted sets |
|---:|---:|:---|---:|
| 4 | 5 | none | 3,136 |
| 4 | 5 | 1 | 168 |
| 5 | 6 | none | 416,440 |
| 5 | 6 | 1 | 26,660 |
| 5 | 6 | 1, 1 | 116 |
| 5 | 6 | 2 | 64 |

For example, {2,13,33,148,153} has a rank-two switch component. Its two fundamental cycles both have zero alternating label counts. The replay checks every fundamental cycle for every set in the table; there are no nonzero label changes. One may discard vertices containing fewer than two active labels when checking this: such a vertex has degree at most one in the active switch graph and is on no cycle.

For the dense cases, choose any nonnegative integral flow realizing only the integer state margins. Such a flow exists by integral bipartite transportation, since the rational filling witnesses feasibility on the active switch edges. The difference between these two flows is a real circulation. The fundamental cycles span all real circulations, and the label map kills them, so the integral flow has the same label totals as the rational one. This proves the claim, and also shows that **a genuine cone hole requires a single compatibility component with at least six active labels and at least two independent compatibility cycles**. This is not a characterization of cone membership or an existence claim at six labels.

## Three archive connections

- [Sink/depth exchanges in the tangent-hole examples](https://github.com/eliottcassidy2000/math/commit/190c571e3b1ececd61fb21dbf075d0f89b2c09b1) eliminate the depth-independent seed parameter before scanning clocks. Here the analogous exact reduction eliminates all but one orbit of the anchor pair before scanning extensions.
- [Five-port Collatz stopping strata](https://github.com/eliottcassidy2000/math/commit/86ab525ab9b382b3761b54bf1026bcbacb657be8) separate conclusions inside a verified parity sector from assertions about all tournaments. Here the parity charts are kept throughout the certificate; counting label multiplicities without their alternating signs does not test a circulation.
- [Borsuk one-erasure two-axis bank](https://github.com/eliottcassidy2000/math/commit/0bb9b835e82d88b4bff9862830a09e7d99ac2d53) separates failure of the read map from behavior on its allowed support. Here a large switch cycle rank is likewise not evidence for an independent label constraint: the entire cycle space can be invisible.

## Replay

Append to the [three-label switch construction](https://github.com/eliottcassidy2000/math/commit/b878eaf0abc51909889a545efd0fc8e6d3cb8633), after the line defining all the lists in `choices` and before `const l=[176,304]`. In the histogram keys, the first field is the switch rank partition, the second is the list of gcds of nonzero fundamental label changes (empty in every case), and the unused third would report the gcd of the two-column minors if there were two nonzero changes. The sign in each fundamental cycle is the root-to-tail tree read plus the non-tree edge, minus the root-to-head tree read, with every switch oriented from parity zero to parity one.

```js
const gs=["00010203040m0n0o0k0l0j0f0g0h0i0b0c0d0e0a08090506070z101112130u0v0w0x0y0p0q0r0s0t191a1b1c1d1415161718","000115080z0f0g1c030x0r0t0e0d0c05060w0n1d0k0l130i160p0q0a0s0b0u100h0912040v180y0m19020o1b11141a17070j","00040302010c0b0a0e0d0o0n0m0l0k06050908070i0h0g0f0j191d1c1b1a0u0y0x0w0v14181716150p0t0s0r0q0z13121110","07060509080g0f0j0i0h00040302010e0d0c0b0a0n0m0l0k0o14181716150r0q0p0t0s131211100z1a191d1c1b0x0w0v0u0y","0100040y0v0j0f1b0l170d0s0n0o11070r0h12061c0a0b16091a0p1d0k05150z18080m0q140t0g0e020u030w0x1019130c0i"].map(s=>s.match(/../g).map(x=>parseInt(x,36)));
const eIndex=new Map(E.map(([i,j],k)=>[50*i+j,k]));
const maps=gs.map(g=>E.map(([a,b])=>bits[eIndex.get(50*Math.min(g[a],g[b])+Math.max(g[a],g[b]))]));

for (const g of gs) if(g.length!==50||new Set(g).size!==50) throw Error("bad permutation");
if(maps.some(map=>map.some(x=>x===undefined))) throw Error("not an automorphism");
const un=new Set();
for(let i=0;i<175;i++)for(let j=0;j<i;j++)if(A[i]&bits[j])un.add(175*j+i);
const queuePairs=[2*175+13];
if(un.size!==7875||!un.delete(queuePairs[0]))throw Error("pair count");
for(const key of queuePairs)for(const map of maps){
  const a=I.get(map[Math.floor(key/175)]), b=I.get(map[key%175]);
  const next=175*Math.min(a,b)+Math.max(a,b);
  if(un.delete(next))queuePairs.push(next);
}
if(un.size)throw Error("not transitive on compatible pairs");
const P=E.map(()=>E.map(()=>[]));for(let u=0;u<350;u++)for(const a of S[u])for(const b of S[u])if(a!==b)P[a][b].push(u);
function scan(k,min){
const active=[2,13],st=new Uint8Array(350),seen=new Uint8Array(350),pred=new Int16Array(350), Q=new Uint16Array(350), verts=new Uint16Array(2*k*k),path=new Int8Array(350*k);let hist={}, ex={};
const go=()=>{
let es=0;for(let i=0;i<k;i++)for(let j=0;j<i;j++)es+=+(P[active[i]][active[j]].length>0);if(es<min)return;
let nv=0;for(let i=0;i<k;i++)for(let j=0;j<i;j++)for(const v of P[active[i]][active[j]])if(!st[v]){st[v]=1;verts[nv++]=v;}
let rs=[],cs=[];
for(let a=0;a<nv;a++){const root=verts[a];if(seen[root])continue;
let tail=1,r=0;seen[root]=1;pred[root]=-1;Q[0]=root;for(let j=0;j<k;j++)path[root*k+j]=0;
for(let i=0;i<tail;i++){
const u=Q[i], t=types[u]===0?1:-1;
for(const v of N[u])if(st[v]){
const l=active.indexOf(Sw[u][v]);if(l<0)continue;
if(!seen[v]){seen[v]=1;pred[v]=u;Q[tail++]=v;for(let j=0;j<k;j++)path[v*k+j]=path[u*k+j]+(j===l?t:0);}
else if(t===1&&pred[u]!==v&&pred[v]!==u){r++;const c=active.map((_,j)=>path[u*k+j]-path[v*k+j]+(j===l?1:0));if(c.some(Boolean))cs.push(c);}
}
}
if(r)rs.push(r);
}
for(let i=0;i<nv;i++)st[verts[i]]=seen[verts[i]]=0;
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);let det=0;
if(cs.length===2)for(let i=0;i<k;i++)for(let j=0;j<i;j++)det=gcd(det,cs[0][i]*cs[1][j]-cs[1][i]*cs[0][j]);
const key=rs.sort().join(",")+"/"+cs.map(c=>c.reduce(gcd,0)).sort().join(",")+"/"+det;
hist[key]=(hist[key]||0)+1;ex[key]??={active:[...active],cs};
};
function take(i){if(active.length===k){go();return;}for(let j=i;j<175;j++)if(j!==2&&j!==13){active.push(j);take(j+1);active.pop();}}
take(0);return {hist,ex};
}
const a=scan(4,5).hist, b=scan(5,6).hist;
if(JSON.stringify(a)!=='{"//0":3136,"1//0":168}'||
   JSON.stringify(b)!=='{"//0":416440,"1//0":26660,"1,1//0":116,"2//0":64}')
  throw Error(JSON.stringify({a,b}));
console.log(a,b);
```
