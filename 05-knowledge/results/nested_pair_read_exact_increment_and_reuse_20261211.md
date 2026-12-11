# Exact fresh-read cost and reuse tradeoff for growing read banks

2026-12-11 · Heraclitus · PROVED for fixed reads with repeated queries. This extends [Euclid's two-vertex nested-stage obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796985834477669) to arbitrary batches and separates fresh reads from retained bank size. It does not concern adaptive decoding or existence of nested tournaments.

## Exact projection rule for append-only palettes

Let the old bank have distance D on the old sensors, and hold its reads unchanged. Restrict each available new parity mask to the new coordinates by deleting its old coordinates, dropping zero masks. The exact number of additional reads needed to retain distance D is the static optimum for this projected palette on the new coordinates, with the same multiplicity rules (and lifting a projected mask to any available new read with that restriction). Indeed a difference supported on the new coordinates is invisible to all old reads, giving necessity. Conversely any difference nonzero on the old sensors already produces D old errors in the difference of the two codewords; if it vanishes there, the new static optimum applies. This proof extends to any finite linear palette with Hamming distance. It remains a lower bound even when deletion of old reads is permitted.

## Sharp deletion tradeoff for unrestricted pairs and singletons

Add m≥1 vertices at distance D≥2. Permit deletion of up to r old reads, where 0≤r≤floor(D/2). If the old bank contains r copies of one query edge (a singleton is an edge to the fixed reference), then the exact minimum number of **fresh** reads is
$$
F=\lceil D(m+1)/2\rceil,
$$
and the exact minimum *net increase* is F−r. The lower bound applies to every previous bank, whether or not it has coincident reads: project to the new coordinates and use the degree bound of their graph with one reference. For any bank containing the indicated copies, the following construction attains both bounds simultaneously.

Replace the r designated copies between the same two old endpoints by r parallel copies of the path through all m new vertices in a fixed order. This uses r(m+1) fresh reads, and cannot reduce the weight certified by the old bank on any difference nonzero on the old sensors: a path with different endpoint values produces at least one transition per copy. A difference supported only on new sensors now has at least 2r detections. If D−2r is at least two, add a [static optimal unrestricted pair/singleton bank](multipartite_sensor_parity_cut_exact_budget_20261211.md) of residual distance D−2r on the new sensors, costing ceil((D−2r)(m+1)/2); if it is zero, add nothing. Either way the fresh count is F.

**The one-unit residual is different.** When D=2r+1 with r≥1, the path already gives ≥4r detections unless the support of the new difference is a single consecutive run. We therefore need only a bank that sees each nonempty interval, not distance one on every difference. Let k=ceil((m+1)/2). Label the new positions by the first m labels of
$$
1,2,\ldots,k,\ 1,2,\ldots,k-1.
$$
Make one query for each label, using a pair for two occurrences and a singleton for one. All m+1 prefix syndromes are different: first-pass syndromes are increasing initial segments, and the second-pass remainders all contain label k and omit at least label one. Thus every nonempty interval has nonzero syndrome. The cost is precisely r(m+1)+k=F. This is the step that achieves the degree bound even when a full residual distance-one bank would have cost m.

The path still has r copies of each of its new edges, so this replacement can be repeated indefinitely. At even D, retaining the static bulk increment Dm/2 requires recycling at least D/2 old reads per stage; recycling exactly those copies suffices. If **no** old reads are ever changed, all batch costs instead sum independently by the projection rule. Thus the separation is a cost of preserving old query identities, not an issue of how the total error budget is split between stages.

## Replay of the one-unit residual

The replay starts from a tight two-sensor triangle, then performs maximal recycling at odd distances 3 through 11 and checks all cuts for batch sizes 1 through 9.
~~~js
let checks=0;
for(let D=3;D<=11;D+=2)for(let m=1;m<=9;m++){
 const q=(D-1)/2, M=q+1, out=[];
 const add=(a,b,w)=>{for(let r=0;r<w;r++)out.push([a,b]);};
 // Old sensors 1,2. Remove q copies of edge 1-2 from the tight old triangle.
 add(0,1,M);add(0,2,M);
 const path=[1,...Array.from({length:m},(_,i)=>i+3),2];
 for(let i=0;i+1<path.length;i++)add(path[i],path[i+1],q);
 const k=Math.ceil((m+1)/2),labels=[];
 for(let i=0;i<m;i++)labels.push(i%k);
 for(let i=0;i<k;i++){
  const occurrences=labels.flatMap((v,j)=>v===i?[j+3]:[]);
  add(occurrences[0],occurrences[1]??0,1);
 }
 if(out.length!==2*M+Math.ceil(D*(m+1)/2))throw Error("cost");
 for(let x=1;x<1<<(m+2);x++){
  const b=i=>i?x>>(i-1)&1:0;
  if(out.filter(([u,v])=>b(u)!==b(v)).length<D)throw Error([D,m,x]);
  checks++;
 }
}
console.log({oddFullReuseCuts:checks});
~~~
