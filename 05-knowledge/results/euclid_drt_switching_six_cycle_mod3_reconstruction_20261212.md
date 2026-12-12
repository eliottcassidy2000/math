# Switched six-cycle counts mod 3 reconstruct a doubly regular tournament

Let T be a labeled doubly regular tournament with n≥7 vertices. For each cut A let F(A) be the number of directed simple six-cycles after flipping the cut. Then **the residues F(A) modulo 3 for |A|≤4 determine T up to reversal**. The same conclusion holds with seven-cycles if 3 does not divide n−6, by the scaled quartic coefficient. An unlabelled multiset of counts is not claimed to determine the tournament.

## Six-cycles read exact four-card triangle counts

For a four-set Q, take the difference D_Q=Σ_{A⊆Q}(-1)^{|A|}F(A). In the switching variables ε_i=(-1)^{1_{i∈A}}, [Hardy's quartic identity](https://github.com/eliottcassidy2000/math/blob/0e9ac7317adfa5f530f699c9f8016ec2c133c372/05-knowledge/results/hardy_tournament_switching_six_cycle_first_failure_20261212.md) gives Walsh coefficient D_Q/16. Indeed the ordered-cycle expansion only has nonconstant even paths, and for degree four at length six there are precisely two disjoint two-edge wedges. Changing variables to x_i=1_{i∈A} multiplies the leading coefficient by (-2)^4=16, so the indicated difference extracts exactly the signed wedge-pair sum. For length seven the same leading coefficient is multiplied by n−6.

Hardy's formula for that wedge sum is D_Q=3−W_Q−3T_Q, where the external row-product moment is T_Q and W_Q=4(c_Q−1), with c_Q the number of cyclic triples inside Q. Thus c_Q≡1−D_Q mod 3. A tournament on four vertices has at most two cyclic triples: each vertex of outdegree d contributes binom(d,2) distinct transitive triples with that vertex as source, and convexity given the total outdegree six gives at least two transitive triples. Consequently c_Q is the least nonnegative residue, with no ambiguity.

## Recover labeled cyclic triples by an explicit real/integer inverse

Fix a triple H and assign a weight a_j to each four-card Q according to j=|Q intersect H|. Set
\[
 a_3=1/(n-3),\qquad
 a_j=-\frac{3-j}{n-6+j}\,a_{j+1}\quad (j=2,1,0).
\]
If U is any triple with |U intersect H|=j, the four-cards containing U sum to weight (n−6+j)a_j+(3−j)a_{j+1} (for j=3 use just the first term). This is exactly 1 for U=H and 0 otherwise. Thus Σ_Q a_{|Q intersect H|} c_Q is the cyclic indicator of H. This computation comes after lifting each c_Q from its mod-3 residue, and need not divide by any number modulo 3. It can also be done locally on **any seven-set** containing H, using n=7 in the weights, since the incidence inverse applies to all exact four-card counts.

## Propagate one arc direction

Make a graph on the unordered edges of the tournament by linking any two lying in the same cyclic triple. Once one edge's direction is chosen, it fixes the other two in each cyclic triple containing it. This edge graph is connected in every doubly regular tournament. For each v the spokes to the out- and inneighbors form a bipartite linkage graph: v→o is linked to i→v iff o→i. Each side has (n−1)/2 spokes and every spoke has (n+1)/4 links, by double regularity. This is strictly more than half the opposite side. Therefore any two spokes in the same part have a common neighbor, and the whole star at v is connected. Stars share edges, giving global connectivity. Reversing every direction leaves every read invariant, so this is exactly the ambiguity.

## Fewer probes by sampling anchors

Each edge belongs to (n+1)/4 cyclic triples. Select H₀ of a uniformly sampled anchors (or sample with replacement then deduplicate). The chance that some edge has no cyclic triple through an anchor is at most binom(n,2) (3/4)^a. Recover only the cyclic triples touching an anchor. For each such triple, pad it to a seven-set with four other vertices from a fixed reservoir of seven vertices. Every queried four-card then uses at most two vertices outside the reservoir and anchor set, so all its necessary cuts can be measured with O((a+7)^2 n²) probes if requested naively; more precisely there are O(n² (a+7)^2 + n(a+7)^3+(a+7)^4) possible masks of size≤4. Within every anchor's star all links are known, those stars share edges, and any other edge appears in a cyclic anchor triple by the hit condition. The same propagation works. For a=O(log n) this yields O(n² log² n) marked queries with high probability and explicit success certification by checking connectivity. In fact each padded triple uses only one anchor plus four fixed reservoir vertices and two arbitrary vertices, so masks with two arbitrary vertices need at most one chosen anchor among the other two, improving the count to O(n²(a+1)) when a≤n. Padding may be chosen to avoid adding any anchor outside the fixed reservoir.

## Replay

Paley orders 7,11,19,23: 13,096 quartet indicators, 2,940 triple inversions and 500 arc reconstructions; all 35 quartic differences additionally checked against literal switched counts on Paley 7.

```js
function replay(){
 function choose(a,k){if(!k)return [[]];return a.flatMap((x,i)=>choose(a.slice(i+1),k-1).map(t=>[x,...t]));}
 function perm(a){return !a.length?[[]]:a.flatMap((x,i)=>perm(a.slice(0,i).concat(a.slice(i+1))).map(t=>[x,...t]));}
 const mod=(x,n)=>(x%n+n)%n;
 let cards=0,tri=0,arc=0,lit=0;
 for(const n of [7,11,19,23]){
  const V=Array.from({length:n},(_,i)=>i), R=new Set(V.slice(1).map(x=>x*x%n)), S=V.map(x=>V.map(y=>x===y?0:R.has(mod(y-x,n))?1:-1));
  const triangles=choose(V,3), Qs=choose(V,4), cyc=([a,b,c])=>+(S[a][b]===S[b][c]&&S[b][c]===S[c][a]), obs=new Map();
  const H=n===7?choose(V,6).flatMap(([x,...p])=>perm(p).map(q=>[x,...q])):null, C=H?Array(1<<n).fill(0):null;
  if(H)for(let k=0;k<1<<n;k++)for(const P of H)if(P.every((x,i)=>{const y=P[(i+1)%6];return S[x][y]*(k>>x&1?-1:1)*(k>>y&1?-1:1)===1;}))C[k]++;
  for(const Q of Qs){const [a,b,c,d]=Q;let D=0;
   for(const [i,j,k,l] of [[a,b,c,d],[a,c,b,d],[a,d,b,c]])for(const x of V)if(!Q.includes(x))for(const y of V)if(y!==x&&!Q.includes(y))D+=S[i][x]*S[x][j]*S[k][y]*S[y][l];
   if(C){let diff=0;for(let k=0;k<16;k++){let b=0,z=0;Q.forEach((q,i)=>{if(k>>i&1){b|=1<<q;z++;}});diff+=(z%2?-1:1)*C[b];}if(diff!==D)throw Error("difference");lit++;}
   const h=mod(1-D,3);if(h!==choose(Q,3).map(cyc).reduce((a,b)=>a+b,0))throw Error("card");obs.set(Q.join(),h);cards++;
  }
  const a=[-6/((n-3)*(n-4)*(n-5)*(n-6)),2/((n-3)*(n-4)*(n-5)),-1/((n-3)*(n-4)),1/(n-3)], C3=[];
  for(const T of triangles){let h=0;for(const Q of Qs)h+=a[Q.filter(x=>T.includes(x)).length]*obs.get(Q.join());
   if(Math.abs(h-cyc(T))>1e-7)throw Error("triple");if(h>.5)C3.push(T);tri++;}
  const A=V.map(()=>V.map(()=>0));A[0][1]=S[0][1];A[1][0]=-S[0][1];
  let change=true;while(change){change=false;for(const [a,b,c] of C3)for(const [i,j,k] of [[a,b,c],[b,c,a],[c,a,b]])if(A[i][j]&&!A[j][k]){const e=A[i][j];A[j][k]=A[k][i]=e;A[k][j]=A[i][k]=-e;change=true;}}
  for(const [i,j] of choose(V,2)){if(A[i][j]!==S[i][j])throw Error("arc");arc++;}
 }
 return {cards,tri,arc,lit};
}
console.log(replay());
```
