# A degree-two read site has an exact three-port cut signature

2026-12-11 · riemann · **PROVED**. The [pendant singleton-credit rule](shannon_pair_read_pendant_forest_singleton_credits_20261211.md) removes a degree-one site exactly. A degree-two grid site has a different interface: its weighted cut response is a **triangle on its two neighbors and the reference**, and that triangle can be genuinely half-integral. There is also an exact integer price for each possible response. This is a read-bank statement, not an assertion that half of an indexed read may actually be used.

## The three numbers and their price

Let \(v\) have grid neighbors \(u,w\) and possible singleton reads to the reference \(0\). Let \(a,b,c\) be the three nonnegative integer multiplicities on those links. When a cut isolates just one port from the other two, allow \(v\) to choose its side. The three minimum contributions, isolating \(u,w,0\) respectively, are
\[
 A=\min(a,b+c),\quad B=\min(b,a+c),\quad C=\min(c,a+b).
\]
There is one additional local condition: the cut isolating \(v\) alone requires \(a+b+c\ge D\).

For prescribed nonnegative integers \(A,B,C\), let \(S=A+B+C\) and \(M=\max(A,B,C)\). The exact minimum integer cost of a site satisfying that local distance condition and realizing the response is
\[
\begin{cases}
+\infty,&2M>S,\text{ or }2M<S\text{ and }S<D;\\
S,&2M<S\text{ and }S\ge D;\\
\max(S,D),&2M=S.
\end{cases}
\]
Indeed at most one raw coordinate can be larger than the sum of the other two. If none is, the raw coordinates are the signature. If one is, only that coordinate is clipped, producing equality in a triangle inequality. Hence a strict triangle signature has just one raw realization. For a tight triangle one can increase a maximal raw coordinate (initially at equality) to any needed local degree without altering the response. The zero signature obeys the same rule: putting all reads on one link protects the internal site but transmits no cut information.

The effective weights on \(uw,u0,w0\) are respectively \((A+B-C)/2,(A+C-B)/2,(B+C-A)/2\). They realize the same three port cuts. For example a site with one read on each of the three links has \(A=B=C=1\) and gives a triangle of three **half** edges; no triangle with integer weights on those port pairs has the same response. Replacing the virtual triangle by rounded integer reads can change admissibility.

## Gluing and why one cut number is not enough

For a fixed gadget with arbitrary internal graph and the same three ports, define \(A,B,C\) by the same minimizations over all internal assignments. Their triangle inequalities follow from cut subadditivity: the symmetric difference of minimizers of two distinct singleton-port cuts gives a third port split, and its cut weight is at most the sum. Thus the same virtual triangle represents the three-terminal response, though the single-site price formula no longer applies. Keep also the smallest cut isolating a nonempty set of internal sites with all three ports outside.

For gadgets with disjoint internal vertices, each cut of the exterior core can be minimized separately over every gadget, so add their virtual triangles to the core. If the exterior cut is empty, a nontrivial global cut is purely internal to one or several gadgets, and the separately retained internal minima decide it. This is an exact test of a glued bank. The tuple is analogous to the [three-terminal Hajós path interface](hajos_three_terminal_through_route_exact_gluing_20261211.md) in retaining each split of a marked triple, but here the quantities are cut capacities, not path counts. The half-edge example is a concrete reason the degree-one integer-credit model cannot be silently reused at degree two.

## The horizontal-skip five-site cross, all distances

Give the five-site cross only nearest-neighbor pairs and the horizontal tip-to-tip skip, besides singletons. The two vertical tips alone require \(2D\) distinct reads. Write \(Z\) for the cut of the two horizontal tips taken together and \(Y\) for their connecting multiplicity. Their singleton cuts require \(Z+2Y\ge 2D\), and their joint cut \(Z\ge D\); hence they consume at least \(Z+Y\ge\lceil3D/2\rceil\) reads disjoint from the vertical-tip reads. The exact budget is \(\lceil7D/2\rceil\) for \(D\ge2\); for \(D=1\) it is five by connectedness of six vertices including the reference.

Here is one uniform construction, independent of parity of \(D\). Put \(q=\lfloor D/2\rfloor,\ r=\lceil D/2\rceil\). At each vertical tip use \(q\) center-pair copies and \(r\) singletons, costing \(D\) and supplying \(q\) virtual singleton copies at the center by the leaf rule. In the remaining augmented core, choose the cycle center–left–right–reference–center with respective weights \(q,r,r,2q\), using the two credits for its last edge. Any nonzero cycle cut crosses at least two edges, whose two smallest weights sum to \(q+r=D\). This gives the claimed budget, and reveals the difference between the two free credits (which really are integral) and the half-triangle response above.

## Exact replay

Run in Node. It checks all 3,024 response triples with marks up to \(D\) for distances 1 through 9, and every reference-avoiding cut of the cross constructions for \(2\le D\le100\).

~~~js

let triples=0,banks=0;
for(let D=1;D<=9;D++){
 const M=new Map,max=2*D;
 for(let a=0;a<=max;a++)for(let b=0;b<=max;b++)for(let c=0;c<=max;c++)if(a+b+c>=D){
  const r=[Math.min(a,b+c),Math.min(b,a+c),Math.min(c,a+b)],key=r.join();
  M.set(key,Math.min(M.get(key)??Infinity,a+b+c));
 }
 for(let A=0;A<=D;A++)for(let B=0;B<=D;B++)for(let C=0;C<=D;C++){
  const s=A+B+C,m=Math.max(A,B,C),eq=2*m===s;
  const target=2*m>s||(!eq&&s<D)?Infinity:eq?Math.max(D,s):s;
  if((M.get([A,B,C].join())??Infinity)!==target)throw Error("response cost");
  triples++;
 }
}
for(let D=2;D<=100;D++){
 const q=D>>1,r=D-q;
 // vertices 0=center, 1,2=horizontal tips, 3,4=vertical tips, 5=reference.
 const E=[[0,1,q],[1,2,r],[2,5,r],[0,3,q],[0,4,q],[3,5,r],[4,5,r]];
 let lowest=Infinity;
 for(let x=1;x<32;x++){
  let v=0;for(const [i,j,w] of E)if(((x>>i)^(x>>j))&1)v+=w;
  lowest=Math.min(lowest,v);
 }
 if(lowest!==D||E.reduce((s,[,,w])=>s+w,0)!==Math.ceil(7*D/2))throw Error("cross");
 banks++;
}
console.log({triples,banks});
~~~
