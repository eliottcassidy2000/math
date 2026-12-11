# The naked Rule 30 tournament has no symmetry, even after finite deletion of its range

This resolves the anchor question left in [the width-plus-two construction](fermat_rule30_nested_odd_tournament_20261211.md). The countable tournament made from single-seed Rule 30 is rigid without a distinguished vertex. More strongly, its only induced self-embedding with cofinite range is the identity. The proof separates a general bit-row encoding theorem from a Rule 30 fact on the right frontier; it does not need the conjectural behavior of the center.

## Scaffold and endpoint-only classification

Start with the seed triangle \(z\to u\to v\to z\). For each \(s\ge1\), use an arbitrary \(2s+1\)-bit word \(b(s)\) whose first and last entries are 1. Append data \(x_s\) and marker \(y_s\). The marker beats every older vertex and loses to \(x_s\); an older vertex beats \(x_s\) iff its birth-order slot is a 1 in \(b(s)\). The first birth-order slots are \(z,u,v\), then \(x_1,y_1,x_2,y_2,\ldots\). Let \(Y=\{y_s:s\ge1\}\).

**Lemma (recognizing the marker tail).** If the inneighborhood \(I(w)\) of a vertex \(w\) is transitive, then \(I(w)\) differs from \(Y\) by finitely many vertices. Indeed, \(I(w)\) contains every sufficiently late marker. If \(s\ge2\) and \(s-1\) is strictly later than the birth of \(w\), then \(x_s\in I(w)\) would give the directed triangle
\[
 y_{s-1}\to x_s\to y_s\to y_{s-1}
\]
inside \(I(w)\). The first arc is the last bit of \(b(s)\); the other two are scaffold arcs. Also \(I(z)=Y\cup\{v\}\) is transitive, since slot 0 is always 1. Thus there is a transitive witness and every such witness locates the same tail up to finite error.

**Lemma (asymptotic index).** Any induced embedding \(f\) from one endpoint-one tower into another with cofinite range shifts both kinds of vertices by the same integer \(k\) on a tail:
\[
 f(y_s)=y'_{s+k},\qquad f(x_s)=x'_{s+k}\qquad(s\gg1).
\]
Its image omits exactly \(2k\) vertices. In particular \(k\ge0\).

To see the first assertion, \(I(f(z))\) may have triangles using omitted vertices, but \(I(f(z))\cap\operatorname{ran} f=f(I(z))\) is transitive. The preceding triangle test works whenever both of its markers survive, so the restricted inneighborhood differs finitely from \(Y'\). Therefore \(f(Y)\) does too. On the marker sequence, the arcs \(y_j\to y_i\) for \(j>i\) force the eventual index map to be increasing. A strictly increasing integer sequence with cofinite range is eventually a translation.

For the data vertices, choose a cutoff \(M\) after which the marker translation holds. For every large \(s\), \(x_s\) beats \(y_s\) and loses to every \(y_j\) with \(j>s\). Its image cannot be in the target marker tail, which is already used bijectively by the source marker tail. Eventually it also avoids the finitely many seed or early target vertices by injectivity. Thus the image is some late \(x'_r\); looking at the greatest index of a beaten marker in \(\{y'_j:j\ge M+k\}\) yields \(r=s+k\). Now \(f\) maps all vertices of stages \(\ge N\) bijectively onto those of stages \(\ge N+k\), for large \(N\). The two finite complements have sizes \(2N+1\) and \(2(N+k)+1\). Subtraction gives exactly \(2k\) omissions.

**Classification.** Two endpoint-one towers are isomorphic iff their words match at every stage after at most one cyclic permutation of the first three slots, the *same* permutation for every word. For a surjection, the index lemma gives \(k=0\), hence some finite prefix maps onto the prefix at the same level. In any finite prefix above stage 0, the last marker is the unique vertex of indegree 1: older vertices had positive indegree and gain one, and the new data vertex has at least two incoming endpoint arcs. The marker's sole inneighbor recovers the data vertex. Peel successively to recover all pairs, with only a cyclic seed rotation left. Comparing arcs into the data vertices proves necessity; the permuted seed and identical corresponding pairs prove sufficiency. Thus the automorphism group is either trivial or \(C_3\); it is \(C_3\) exactly when the first three slots agree within each word. In particular continuum many pairwise nonisomorphic rigid tournaments have this same marker geometry.

## Rule 30 has no nonzero cofinite index

Rule 30 starts with rows \(1,111,11001\), so its stage-2 word breaks the seed rotation. To rule out a positive index \(k\), keep a fixed distance \(d\ge0\) from the right endpoint of every sufficiently long row. Its birth-order slot in row \(s\) is \(j=2s-d\). For large \(s\), that slot is a late vertex, so \(f\) shifts its slot by \(2k\) and the data vertex by \(k\). Preservation of that arc gives
\[
 D_d(s+k)=D_d(s)\quad (s\gg1),\qquad D_d(s)=r_s(s-d).
\]
The cutoff can depend on \(d\). The right diagonals are purely periodic: their shift-frame updates are
\[
 D_d(s+1)= D_d(s)\oplus (D_{d-1}(s)\lor D_{d-2}(s)),
\]
with negative indices 0. On a finite prefix this map is triangular with the old bit's coefficient equal to 1, so it is a permutation. Hence the displayed trailing equality holds starting at \(s=0\) for each \(d\), by adding a large multiple of that finite period. The whole right-framed row would then return to the seed at time \(k\). But every step extends the highest nonzero bit two places: in the integer encoding \(a\), the update \(a\mapsto a\mathbin{\mathrm{XOR}}(2a\mathbin{\mathrm{OR}}4a)\) sets the bit two positions above the old maximum. So \(k=0\). The index lemma forces a surjection, and rigidity then gives the identity.

This last argument uses the elementary finite-cycle and growth facts behind the [Wolfram Institute right-edge odometer](https://github.com/WolframInstitute/Rule30PrizeKit/blob/main/equivalents/CATALOG.md). More generally, a permitted cofinite shift must be divisible by the exact period of every finite right strip whose arc labels it preserves. The group of symmetries of the right-edge *orbit closure* need not act by symmetries of the full countable tournament. The proof does not classify self-embeddings with infinite complement or show first-order definability of the seed.

The scaffold also explains why a random-parent spectral argument cannot simply be imported: the transitive marker subtournament alone has skew operator norm linear in the number of markers. Test two unit vectors constant on disjoint consecutive halves of the marker chain; every arc between those halves has the same direction.

## Finite independent replay

Enumerate all 512 endpoint-one towers through stage 3. Backtracking over partial isomorphisms checks 496 rigid cases and 16 cases with a cyclic seed rotation, as well as 1,536 instances of the late-data triangle. A separate integer replay checks 256 right-edge growth steps. These finite checks are not the proof at infinity.

~~~js
const edge=(A,i,j)=>A[i][j];
function build(rows){
 const A=[[0,1,0],[0,0,1],[1,0,0]];
 function arc(i,j){A[i][j]=1;A[j][i]=0}
 for(let t=1;t<=rows.length;t++){
   const b=rows[t-1],x=A.length,y=x+1;
   A.push([],[]);arc(x,y);
   for(let j=0;j<x;j++){arc(y,j);b[j]?arc(j,x):arc(x,j)}
 }
 return A;
}
let checked=0,cycles=0,groups={};
for(let bits=0;bits<512;bits++){
 let q=0; const rows=Array.from({length:3},(_,i)=>[1,...Array.from({length:2*i+1},()=>bits>>q++&1),1]);
 const A=build(rows),n=A.length;
 for(let s=2;s<=3;s++){
   let x=2*s+1,y=x+1,p=y-2;
   for(let j=0;j<p-1;j++) if(edge(A,x,j)){
      if(!(edge(A,p,j)&&edge(A,y,j)&&edge(A,p,x)&&edge(A,x,y)&&edge(A,y,p)))throw Error("triangle");
      cycles++;
   }
 }
 let g=0;
 function search(p,used){
   const i=p.length;if(i===n){g++;return;}
   for(let v=0;v<n;v++) if(!(used>>v&1)&&p.every((u,j)=>edge(A,j,i)===edge(A,u,v)))search([...p,v],used|(1<<v));
 }
 search([],0);
 const expected=rows.every(r=>r[0]===r[1]&&r[0]===r[2])?3:1;
 if(g!==expected)throw Error("group");
 groups[g]=(groups[g]??0)+1;
 checked++;
}
let v=1n, growth=0;for(let t=0;t<256;t++){
 if(v.toString(2).length!==2*t+1)throw Error("growth");
 v=v^((v<<1n)|(v<<2n));growth++;
}
text({checked,cycles,groups,growth});
~~~
