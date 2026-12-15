# Exact physical parallel repair on lane A of the tiled theta

The [12-position tiled theta](https://github.com/eliottcassidy2000/math/blob/ef1b3f469ccca5c4dcd9f2930cf275c1fe30ff37/research/gilbreath-balanced-theta-nonwrapping-dyadic-first-panel.md) has balanced series-class sizes but more costly physical repair. The earlier [lane A endpoint charge](https://github.com/eliottcassidy2000/math/blob/ba96c425175bce8d5699fab31bd460cad3a60c78/research/gilbreath-tiled-theta-linear-rigid-boundary-repair-surcharge_20261215.md) gave a \(5/8\) leading lower bound, and the [lane C component argument](https://github.com/eliottcassidy2000/math/blob/97a7384f62f63d8cd6a74ec94279f187a23dd9eb/research/gilbreath-tiled-theta-third-lane-sharp-three-quarter-repair.md) gives a \(3/4\) rate there. Lane A now has an exact final-batch cost:
\[
\begin{cases}
3k&N=12k+4,\ N\ge16;\\
3k+1&N=12k+8,\ N\ge128;\\
8&N=32.
\end{cases}
\]
Here \(N\) is a power of two, the initial bad syndrome points to lane A, and the lie is already spent. The large-order banks below use no rereads. At \(N=512\) the lane-A repair costs **127** physical reads, not the unrestricted 86. This is a statement about this particular first panel and lane.

## Cut out every physical residue-2 vertex

Contract the other lanes and the two common endpoints to the reference. Distinct cyclic fault positions give the same repair signature iff the nonempty proper interval of boundaries between them is a union of query graph components: each comparison toggles exactly once iff its endpoints are on opposite sides of that interval.

In tile \(j\), lane A visits \(2+12j,3+12j,4+12j,6+12j\). Mark the reference and the physical residue-2 sites. For \(d=8\) the two extra cap sites are \(U=N-6\) (also mark it, residue 2) and \(V=N-2\) (residue 6, not marked). Deleting all marks from the quotient leaves only the consecutive chains \((3+12j,4+12j,6+12j)\) and, when present, the singleton \(V\). Indeed the differences among residues 3,4,6 are 1,2,3; only the first two occur as signed dyadic strides and only at the short lengths 1,2. The cap site \(V\) is too far from the remaining last-tile sites for either short length. Thus a selected query component avoiding all marks would be a contiguous interval, a collision. The number of query components can be at most the number of marks. With \(4k+1\) boundaries and \(k+1\) marks when \(d=4\), this gives \(3k\) reads. For \(d=8\) there are \(4k+3\) boundaries and \(k+2\) marks, giving \(3k+1\).

## Banks that meet these bounds

For each tile, read its residue-2 site against its residue-4 site (span 2). Read every residue-3 and residue-6 site against some vertex on another lane (a reference comparison). Such comparisons of span at most four exist by the first-panel construction's outside-neighbor property. In the quotient these choices give a reference component and the disjoint pairs consisting of the residue-2 and residue-4 sites in each tile. Both arcs between the two sites of any pair contain a reference vertex, so no interval avoiding the reference component can contain an entire pair. Applying the same argument to the complement excludes an interval that contains the entire reference component. This gives all \(3k\) reads when \(d=4\).

For \(d=8,\ N\ge128\), start from the same bank plus reference reads at \(U,V\). Replace the two reference reads at \(U\) and at the residue-6 site in tile \(k-3\) by their one mutual comparison. Its literal span is \(32\). The new pair has a retained residue-3 reference site on one arc and \(V\) on the other. The old tile pairs still have a residue-3 reference site inside and \(V\) outside. Thus the same separation proof holds, with exactly \(3k+1\) reads. The comparisons are fresh: within-tile residue 2→4 skips residue 3, the cap chord skips whole tiles, and the reference comparisons may use internal sites of other branches rather than a shared hub.

At \(N=32\) there are eleven cyclic boundaries. Evaluating all literal dyadic comparisons and identifying complementary answer masks yields 25 nonconstant distinct masks. Enumerating all seven-mask subsets gives no separating bank; eight suffice, for example \((0,4),(0,16),(1,3),(2,6),(2,18),(7,15),(10,26),(14,30)\). The finite replay is below. It only tests this cap, not the general proof.

~~~js
const N=32,P=[1,2,3,4,6,14,15,16,18,26,30,29],L=P.length-1;
const F=(1<<L)-1, masks=new Set;
for(let a=0;a<N;a++)for(let d=1;a+d<N;d*=2){
 const i=P.indexOf(a),j=P.indexOf(a+d); let m=0;
 for(let k=0;k<L;k++) if ((i>k&&i<L)!==(j>k&&j<L))m|=1<<k;
 if(m!==0&&m!==F)masks.add(Math.min(m,F^m));
}
const Q=[...masks];
function visit(parts,i,b){
 if(parts.length===L)return true;
 if(!b)return false;
 for(let j=i;j<Q.length;j++){
  const p=parts.flatMap(v=>[v&Q[j],v&~Q[j]].filter(Boolean));
  if(p.length>parts.length&&visit(p,j+1,b-1))return true;
 }
 return false;
}
if(Q.length!==25||visit([F],0,7)||!visit([F],0,8))throw Error("cap replay");
~~~

The important distinction remains: some balanced theta layouts have nearly unrestricted physical repair (e.g. [two-fiber tripods](https://github.com/eliottcassidy2000/math/blob/00b12e3c2ca01bb2b5f0371d4762e725101ce582/research/gilbreath-balanced-literal-tripod-no-rereads.md)); this repeating tiled one does not. All statements concern signed parity observations, not the existence of a prime mismatch.
