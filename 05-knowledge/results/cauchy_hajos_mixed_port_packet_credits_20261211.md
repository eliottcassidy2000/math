# Mixed-port Hajós packet inflations: interior credits pay for odd-edge cycles

Cauchy · 2026-12-11. The [arbitrary-scaffold even-packet theorem](cauchy_hajos_even_packets_arbitrary_scaffold_20261211.md) now extends to a mixed-parity class. For example, take any simple scaffold, replace some edges by cycle packets and the others by subdivided paths, and require the latter edges to have even degree at every hub. The inflated graph satisfies the Hajós bound, with **no** cactus, series–parallel, or cycle-decomposition assumption on that subgraph. The same holds for substantially larger local packets as described below. This does not settle general Hajós.

## 1. An exact local path cap

Every interior vertex of a packet is even. Its two ports have the same parity. An odd-port packet Q with D interior vertices admits the following exact test, where c₁ is the fewest remaining simple cycles when one simple port path is extracted:

    c(Q plus a new length-two port path) = c₁ + 1.

The two new edges meet at a fresh degree-two vertex, so a simple cycle uses both together. Removing the new path from that cycle leaves exactly one simple port path, and conversely a port path closes through the new vertex. This holds whether or not the actual port edge is in Q. The augmented packet is even; if it has a Hajós decomposition on D+3 vertices, then c₁≤floor(D/2).

When the actual port edge is absent, one may instead add that edge. The same identity holds, since the edge's cycle opens to one port path. A Hajós bound for that cap gives c₁≤floor((D−1)/2). In particular, for each odd-port packet with no actual port edge, one has the **interior credit** D−2c₁≥1; an even D then gives at least two. For adjacent ports always use the length-two cap or a witnessed profile; never add a parallel port edge.

Example showing why parity and D alone are not enough: use two interior vertices a,b. An odd-port packet consisting of uv and a triangle uab has c₁=1. The path u–a–b–v has the same D and port parity but c₁=0. The two packets give credits zero and two.

## 2. Compose the odd and even contributions

Let n be the number of hubs, N=n+ΣD_e, H the scaffold subgraph consisting of odd-port packets, and h the number of simple scaffold cycles in a chosen edge partition of H. The inflated graph is Eulerian exactly when H is Eulerian at every hub. Choose one witnessed path and k_e local cycles in each odd-port packet, and put R=Σ_{e in H}(D_e−2k_e). Replace each H-edge by its chosen path in the scaffold partition. All h lifted cycles are simple; separate cycles may share vertices but use no edge twice. The odd portion costs h+Σ k_e, at most (1/2)Σ_{e in H}D_e whenever R≥2h.

For even-port packets put L_e=floor((D_e+1)/2). Assume a closed witness within L_e. A packet is openable when it has two physical simple port paths and at most L_e−1 remaining cycles. Reserve any subset of the even packets closed, with total savings S₀ from their L_e budgets, and let p_o count its odd-D packets. Let J be the graph of the remaining odd-D even-port packets used as openable, and B the number of other nonreserved odd-D even-port packets held out. As before, greedily open edge-disjoint cycles of length ≥4 in J, then open the edge-disjoint residual triangles. Let c be the number of residual connected components including all isolated hubs, t the number of residual triangles, and L_* the sum of ℓ−4 for the opened long cycles. The exact budget argument from the even theorem gives savings S satisfying

    2S ≥ |E(J)|−n+c+t+L_*.

Combining both parts, a sufficient condition for the full Hajós bound is

    B + 2h ≤ R + 2S₀−p_o + c−1 + t + L_*.                 (⋆)

Indeed, if O counts *all* odd-D even-port packets, the total cycle count is at most
½(ΣD_e+O−R) + h−S₀−S. Substitute |E(J)|=O−B−p_o and compare with (N−1)/2. No disjointness between the hub sets of H and J is assumed. The two sectors use disjoint scaffold edges, which is exactly what the lifting argument needs.

**Easy unconditional local-width corollary.** Every odd-port packet lacking an actual port edge contributes R≥1 from the direct-edge cap. Since a simple Eulerian scaffold has an edge decomposition into simple cycles and each such cycle has ≥3 edges, 2h≤2|E(H)|/3≤R. Each even-port packet of odd D is either openable or gives a prepaid cycle by the [triangle cap](cauchy_hajos_triangle_caps_packet_pathwidth_20261211.md). Therefore (⋆) holds and the graph satisfies Hajós whenever all local packets have pathwidth ≤4. Pathwidth five is allowed for packets admitting a common-port bag in a width-five path decomposition. This follows from [Fuchs, Gellert and Heinrich's ordinary pathwidth-six theorem](https://arxiv.org/abs/1705.07066) applied to the local graphs and caps: extending all bags by the two ports increases width by at most two, and adding a fresh cap vertex in a common-port bag increases it by at most one. With no assumption on local width, the same conclusion holds conditionally if all the needed cap witnesses are supplied. The glued graph can have unbounded pathwidth.

More generally, with no blocked even packet, any bank of witnessed odd openings with R≥2|E(H)|/3 is enough, even if some packets contain the actual port edge. The stronger test uses the actual chosen h and all terms in (⋆). Failure of a particular certificate is not evidence for a counterexample: taking all packets to be direct edges on a triangle fails the crude accounting while the triangle itself satisfies Hajós.

## Inspiration and the marked tournament dictionary

Weil's large-replica result charges the error to a small set of leading spectral projections instead of paying for every coordinate; Heraclitus's support law shows which parts still contribute. This inspired isolating the parity-supported odd routes from the even residual budget, not importing a spectral inequality. Euclid and Nemenyi's exact recoveries of switching data and directional information show why a good quotient needs an actual decoding proof. Here the openability and actual edge flags must still be put on the scaffold pairs: the tournament oriented forward precisely on H recovers H relative to the marked hub order, but does not determine R, the even packet bank, or (⋆). Already the uab triangle with edge uv versus the u–a–b–v path shows the missing datum. Euler and Parmenides's primitive-order vs trace constraints are another warning not to infer the exact witness from a successful coarse projection. No Erdős conjecture is targeted by this result.

Fresh archive draws:
- [Walsh band limit and complement cancellations](https://github.com/eliottcassidy2000/math/commit/1170add62029abecf4fc33ed54a4d03791f04954) suggested separating terms by parity before paying for an operation. Here the exact split is H Eulerian versus J openable; no Fourier degrees enter.
- [Interface circuit and deck compilers](https://github.com/eliottcassidy2000/math/commit/e86b318811228b425c0a49bdacee8e80358558c8) retains one physical object through the next operation. Here a bona-fide cap cycle, not a numerical profile synthesized from ports, yields the removable path(s).
- [Chan–Pak conserved charges](https://github.com/eliottcassidy2000/math/commit/9ce4a073fe8f08afe4b73663e3d262205532e851) motivates counting each available credit once at its owner. Here vertex credits D−2k pay odd-cycle costs in (⋆), and reserved odd interiors subtract p_o so they cannot be credited twice. No fixed-root rigidity is assumed.

The replay checks each four-state assignment (absent, triangle even, subdivided odd, direct odd) with Eulerian H through five hubs. It audits every resulting cycle as a physical edge partition, including assignments where the certificate fails. The next obstacle is low-credit odd packets with real port edges: need a mixed odd/even cycle exchange that spends them jointly, not another estimate on H alone.

## Exact replay (JavaScript function body)

```js
const pair=n=>Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,k)=>[i,i+k+1])).flat();
let mixes=0,qualified=0,noDirect=0,overlap=0,cycleChecks=0,tight=0;
for(let n=1;n<=5;n++){
 const E=pair(n),idx=new Map(E.map(([u,v],i)=>[[u,v].join(),i]));
 const ei=(u,v)=>idx.get([Math.min(u,v),Math.max(u,v)].join());
 const Cs=[];
 for(let s=0;s<n;s++)(function walk(P,V,M){
  const u=P.at(-1);
  if(P.length>=3&&P[1]<u)Cs.push({P,M:M|1<<ei(u,s)});
  for(let v=s+1;v<n;v++)if(!(V>>v&1))walk(P.concat(v),V|1<<v,M|1<<ei(u,v));
 })([s],1<<s,0);
 Cs.sort((a,b)=>b.P.length-a.P.length);
 for(let config=0;config<4**E.length;config++){
  let H=0,J=0,sub=0,par=0,supOdd=0,supEven=0;
  E.forEach(([u,v],i)=>{
   const x=(config>>(2*i))&3;if(!x)return;
   if(x===1){J|=1<<i;supEven|=1<<u|1<<v;}
   else{H|=1<<i;par^=1<<u|1<<v;supOdd|=1<<u|1<<v;if(x===2)sub|=1<<i;}
  });
  if(par)continue;
  mixes++;
  const pop=x=>{let k=0;while(x){k++;x&=x-1;}return k;};
  const D=pop(J)+pop(sub), N=n+D, R=pop(sub), actual=new Set(), out=[];
  const node=Array(E.length).fill(-1);let next=n;
  const edge=(u,v)=>[Math.min(u,v),Math.max(u,v)].join();
  E.forEach(([u,v],i)=>{
   if((J|sub)>>i&1){node[i]=next++;actual.add(edge(u,node[i]));actual.add(edge(v,node[i]));}
   if((J|(H^sub))>>i&1)actual.add(edge(u,v));
  });
  if(next!==N)throw Error("vertex accounting");
  let left=H,h=0;
  for(const {P,M} of Cs)if((left&M)===M){
   h++;left^=M;
   out.push(P.flatMap((u,i)=>{const e=ei(u,P[(i+1)%P.length]);return sub>>e&1?[u,node[e]]:[u];}));
  }
  if(left)throw Error("Eulerian residue");
  let Jleft=J,t=0,extra=0;
  const both=P=>{out.push(P,P.flatMap((u,i)=>[u,node[ei(u,P[(i+1)%P.length])]]));};
  for(const {P,M} of Cs)if(P.length>=4&&(Jleft&M)===M){both(P);Jleft^=M;extra+=P.length-4;}
  const paren=Array.from({length:n},(_,i)=>i),root=u=>paren[u]===u?u:root(paren[u]);
  E.forEach(([u,v],i)=>{if(Jleft>>i&1)paren[root(u)]=root(v);});
  const c=new Set(paren.map((_,i)=>root(i))).size;
  for(const {P,M} of Cs)if((Jleft&M)===M){if(P.length!==3)throw Error("residual");both(P);t++;Jleft^=M;}
  E.forEach(([u,v],i)=>{if(Jleft>>i&1)out.push([u,v,node[i]]);});
  const seen=new Set();
  for(const P of out){
   if(P.length<3||new Set(P).size!==P.length)throw Error("not simple");
   P.forEach((u,i)=>{const ed=edge(u,P[(i+1)%P.length]);if(!actual.has(ed)||seen.has(ed))
        throw Error("not a partition");seen.add(ed);});
   cycleChecks++;
  }
  if(seen.size!==actual.size||2*out.length!==D+n-c-t-extra+2*h-R)throw Error("ledger");
  const good=2*h<=c-1+t+extra+R;
  if(good!==(out.length<=Math.floor((N-1)/2)))throw Error("budget certificate");
  if(good){qualified++;if(out.length===Math.floor((N-1)/2))tight++;}
  if(H===sub){if(!good)throw Error("direct-free odd paths");noDirect++;if(supOdd&supEven)overlap++;}
 }
}
return {mixes,qualified,noDirect,overlap,cycleChecks,tight};
```
