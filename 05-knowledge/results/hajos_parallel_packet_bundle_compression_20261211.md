# Hajós compression with arbitrarily many parallel two-port packets

The [simple-scaffold compression](https://github.com/eliottcassidy2000/math/commit/e8cdb07179e7050f581e95c5daab00572e036424) extends to a loopless **multigraph** scaffold. Replace every scaffold edge by one simple two-terminal packet, with the same two hubs as ports and all interiors private. Allow any number of packets on one unordered pair of hubs. The final glued graph must be simple (so at most one packet in a bundle has an actual port edge) and even. If the underlying simple scaffold is planar or has pathwidth at most five, and each packet has pathwidth at most four (or at most five with its ports together in a bag), then the glued graph satisfies Hajós' bound. Arbitrarily many parallel packets require no extra global width. The unrestricted conjecture remains open.

## Local credit of a path

Let D be a packet's private interior count, c the number of local cycles, R the number of disjoint-in-edges simple port paths exposed. Measure its credit by D−2c. An even packet may be set aside with R=0 if it has a closed decomposition of cost at most floor(D/2). Otherwise it must have odd D, a closed witness of cost at most (D+1)/2, and an open witness with R=2. For this open witness:
- If the packet has no actual port edge, the triangle cap either gives the cheap closed option or gives c≤(D−3)/2, hence credit at least 3.
- If the port edge exists, split the cycle containing it into that edge and its complementary path. This gives credit at least 1.
An odd packet always exposes R=1. With no actual port edge, add it and delete it from its cycle to get c≤floor((D+1)/2)−1, so credit at least 1. An odd packet with a real port edge instead uses the degree-two cap to get c≤floor(D/2), so credit at least 0.

These bounds follow from the actual graph and its caps: by [Fuchs–Gellert–Heinrich](https://arxiv.org/abs/1705.07066) each simple even cap of pathwidth at most six has its Hajós decomposition. For width at most four, put both ports in every bag and append the cap vertex in a separate bag with the ports; for width five with a common bag, insert a copy of that bag enlarged by the cap vertex. This covers both a virtual direct edge and the cap with one new vertex. More generally the proof below only needs the listed local witnesses.

## Bundle cancellation

Fix one pair of hubs and let D now denote the total private interior count in the bundle. Every path is paid for by at least one credit, except that the unique possible packet with a real direct edge can fall short by **one in total**. Hence before gluing the exposed paths, the bundle has total credit at least R−1, where R is their number. Each pair glued into a cycle costs two credits.

Pair paths **from different source packets**. They share only their ports, so each pair makes a simple cycle (two length-one branches cannot coexist in the simple final graph). When R is even and at least four, such a pairing always exists: list paths consecutively by packet and pair the first half against the second. No packet contributes more than two consecutive paths. When R is odd, leave one path out first; in the only delicate case R=3, leave a path from the packet giving two paths if one exists. Then the remaining paths can be paired by the same rule. This yields:

- An **odd bundle** has one residual path and credit at least zero after the gluing: its remaining cost is at most floor(D/2).
- An **even bundle** can close all its paths, leaving credit at least −1. Because credit has the parity of D, this is a cheap closed witness when D is even. For odd D, keep the closed witness and obtain an open witness by undoing any one new cycle, leaving two paths, hence credit at least 1. This is precisely the expensive-even certification required by the simple-scaffold theorem.

For R=0 there is nothing to glue. For R=2 with both paths contributed by one source packet, do **not** pair them. Use that packet's supplied closed witness (credit at least −1), or its supplied two paths (credit at least 1), and add the other cheap closed witnesses. The same parity bookkeeping applies. This is the only case that can expose two paths sharing a private vertex after the bundle reduction; the previous simple-scaffold fallback already handles it.

We now have one certified packet per unordered pair. Apply the prior compression: odd bundles become edges, cheap even bundles disappear, and expensive even bundles become a single edge plus a private two-edge route. That decorated simple graph remains planar when the underlying simple scaffold is planar, so [Seyffarth's planar theorem](https://www.sciencedirect.com/science/article/pii/0012365X9290610R) applies. For a width-five underlying scaffold the decoration raises width by at most one, so the width-six theorem applies. Both give the needed compressed bound, which then lifts without reusing any edge. This also lets the earlier compression be used directly when some other argument bounds the decorated graph.

A two-hub example illustrates why bundling matters: take one direct odd edge and two disjoint length-two odd paths on the same pair. Their bundle has even port parity only after including a fourth odd packet, but already these three have a valid odd certificate. Glue the two length-two paths into one physical cycle and use the direct edge as the remaining odd path. The compressed graph never has three parallel edges. The reusable distinction from the original [cactus splice](https://github.com/eliottcassidy2000/math/commit/6f0291adfc49095d8ab6de0afec8c4d052c5fc2e) is that local multiplicity is settled first, without spending vertices on extra dummy routes.

## Exact replay

Tests 4,551 ordered bundles of up to five packets, including shared-hub routes and the unique weak real-edge packet, verifying physical cycle simplicity, disjoint edge coverage, and closed and open budgets.

```js
const key=(u,v)=>u<v?u+","+v:v+","+u;
const all=(a)=>a.flatMap(x=>x);
let boards=0,odd=0,even=0,opened=0;
function audit(T){
 let N=2;
 const P=T.map(k=>{
  let paths=[],C=[],closed=null;
  if(k===0){let a=N++,b=N++;C=[[0,a,1,b]];}
  if(k===1){let a=N++,b=N++,w=N++;paths=[[0,w,1],[0,a,w,b,1]];closed=[[0,a,w],[1,b,w]];}
  if(k===2){let a=N++;paths=[[0,1],[0,a,1]];closed=[[0,1,a]];}
  if(k===3){let a=N++;paths=[[0,a,1]];}
  if(k===4){let a=N++,b=N++;paths=[[0,a,b,1]];}
  if(k===5){let a=N++,b=N++;paths=[[0,1]];C=[[0,a,b]];}
  return {paths,C,closed};
 });
 const E=new Set(),items=[];
 function route(p,c,cb){for(let j=1;j<p.length;j++)cb(key(p[j-1],p[j]));if(c)cb(key(p.at(-1),p[0]));}
 for(let i=0;i<P.length;i++){
  const {paths,C}=P[i];
  for(const p of paths)items.push([i,p]);
  for(const [a,c] of [...paths.map(p=>[p,false]),...C.map(p=>[p,true])])
   route(a,c,k=>{if(E.has(k))throw Error("graph not simple");E.add(k);});
 }
 function replay(C,W,cap){
  if(C.length>cap)throw Error("budget");
  const seen=new Set();
  for(const [a,c] of [...W.map(x=>[x,false]),...C.map(x=>[x,true])]){
   if(new Set(a).size!==a.length||(c?a.length<3:a[0]!==0||a.at(-1)!==1))throw Error("not simple");
   route(a,c,k=>{if(!E.has(k)||seen.has(k))throw Error("hit");seen.add(k);});
  }
  if(E.size!==seen.size)throw Error("not covered");
 }
 const D=N-2,R=items.length,base=all(P.map(z=>z.C));
 let tail=[];
 if(R&1){
  let i=0;if(R===3)for(let j=0;j<2;j++)if(items[j][0]===items[j+1][0]){i=j;break;}
  tail=items.splice(i,1).map(o=>o[1]);odd++;
 }else even++;
 if(R===2&&items[0][0]===items[1][0]){
  replay([...base,...P[items[0][0]].closed],[],Math.floor((D+1)/2));
  if(D%2){replay(base,items.map(o=>o[1]),(D-1)/2);opened++;}
 }else{
  const pairs=[];
  for(let i=0;i<items.length/2;i++){
   const [h,a]=items[i],[j,b]=items[i+items.length/2];
   if(h===j)throw Error("internal two-route glue");
   pairs.push([[...a,...b.slice(1,-1).reverse()],a,b]);
  }
  replay([...base,...pairs.map(x=>x[0])],tail,Math.floor((D+(1-R%2))/2));
  if(R%2===0&&pairs.length&&D%2){
   replay([...base,...pairs.slice(1).map(x=>x[0])],pairs[0].slice(1),(D-1)/2);opened++;
  }
 }
 boards++;
}
function walk(a,weak){audit(a);if(a.length===5)return;for(let k=0;k<6;k++){const w=+(k===2||k===5);if(weak+w<=1)walk([...a,k],weak+w);}}
walk([],0);
console.log({boards,odd,even,opened});
```
