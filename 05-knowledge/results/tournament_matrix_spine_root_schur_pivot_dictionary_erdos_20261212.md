# Two staircase tilings: binary boards, switching charts, and reversible skew pivots

December 12, 2026. **Proved finite dictionary.** The nonreflexive binary board keeps two labelled tilings. It transports identities in a specified chart; it is not an identity of the unmarked tournament metagraph with the ordinary binary matrix algebra. The new pivot result identifies the precise image and fibers once entries of absolute value 3 are admitted.

## 1. Two gauges on the same labelled switching class

Use labels 0,…,m, where N=m+1. A staircase tiling fixes the oriented path 0→1→⋯→m and assigns the chord (i,j+1) for every 0≤i<j<m. Two such tilings fill the upper and lower halves of an m×m board, with the pair of entries read in the same increasing chord order. The diagonal is absent; a free diagonal would require m additional bits. This is the labelled half-triangle split in the [March binary codec](https://github.com/eliottcassidy2000/math/commit/13d150f71366ba520f219679b2c5f34334455e2c); both halves have exactly m(m−1)/2 bits, as the codec's loops implement.

Write S for the skew sign adjacency, +1 on a forward arrow and −1 on its reverse. Switching is S↦DSD for a diagonal sign matrix D. Prescribed signs on the oriented edges of any spanning tree fix exactly one representative of each labelled switching class: fix the sign at a reference vertex and solve the edge equations outwards along the tree. In particular the spine and the out-star at a root are two gauges on the same class (the [selfie gauge](https://github.com/eliottcassidy2000/math/commit/22ba184396ad5efae6d525fa1046212290d0be8c) is the path version).

Let R=N₀(S) be the out-star normal form at 0, so R_{0i}=1. Its core on 1,…,m is an arbitrary sign tournament. The two coordinate conversions are
```text
R_ij = S_0i · S_ij · S_0j               (i,j ≠ 0);
d_0 = 1, d_(i+1) = d_i R_(i,i+1);
S_ij = d_i R_ij d_j.
```
Use these independently on the two halves. They are products of known signs, or linear XOR formulas if negative signs are represented by 1. This gives the same board size for two rooted cores, but not the same cell values as the spine board.

Rerooting an already normalized chart at s uses the same rule N_s(R)_{ij}=R_si R_ij R_sj for i,j≠s, with root row +1. Because N_s is invariant under switching, N_t N_s=N_t, including along chains of three roots. Restricting to a set containing the retained root commutes with normalization. On deletion of the root one must name a new root; the formula supplies the transition. This is an exact finite comparison rule, without a claim of an arithmetic Frobenius operator or an absolute shtuka.

There is a simple loss witness for forgetting labels. In the core chart, put the first increasing-edge bit in the upper half and the second on its transpose. Take both core tournaments all-negative above the diagonal. The board is zero. After simultaneously interchanging the first two core labels, the corresponding two entries are both one, and the board has rank two rather than zero, over any field. Relabelling acts on the reconstructed skew matrices by simultaneous permutation; it does not act on the displayed binary board by ordinary permutation conjugation. In this chart, encode the two cores instead as the single skew matrix R₁+iR₂ if complex coefficients are available; this encoding *does* intertwine simultaneous permutation. Raw-board rank is an obstruction to untyped transfer, not to using matrix algebra with a declared chart. The [halving dictionary](https://github.com/eliottcassidy2000/math/commit/ff54e64a12370d7bdc41f5d0f468ac8c89525381) gives a related warning at characteristic two.

## 2. A two-vertex pivot gives an ordered join with weights 1 and 3

[Euclid independently proved](https://github.com/eliottcassidy2000/math/commit/376f7d08a66a36761dfe7075f28f670bf37f882f) the same pivot formula and sharp unweighted criterion, with principal-minor and Smith refinements. Here the formula is the starting point for the weighted image and inverse fiber. Normalize at r. Choose s≠r, write V for the other labelled vertices, and read a_i=R_si on V. In block order (r,s,V), the upper-left skew block is J₂=[[0,1],[−1,0]], the next block has rows (1)_i and (a_i)_i, and the bottom block is U=R[V]. The exact skew Schur complement is
```text
W_ij = U_ij + a_i − a_j.
```
Indeed BᵀJ₂⁻¹B has entries a_i−a_j. Integral triangular congruence with determinant one takes the original block matrix to J₂⊕W. Thus the rank drops by two over any field after reduction, determinant is unchanged in this block order, and in even order Pf(R in block order)=Pf(W). Keep the permutation sign if quoting the Pfaffian in a different vertex order.

Partition V into L={i:a_i=+1} and Q={i:a_i=−1}. Within a part W retains the old signs at weight 1. Every cross edge is directed L→Q; it has weight 3 if it already went that way in U, and weight 1 if it was reversed. In particular the pivot remains an **unweighted** tournament exactly when s lies on no directed triangle in the core R off r. A triangle s→i→j→s contributes precisely a weight-3 arc i→j. This criterion is over the integers. Modulo 3 the weight-3 arcs vanish rather than becoming tournament edges.

**Image and exact fibers.** Given a labelled skew weighted tournament W with magnitudes 1 and 3, form its unweighted orientation and order its strongly connected components C₁,…,C_c from source to sink. The possible old splits L|Q are exactly the prefix cuts at boundaries h satisfying
```text
max_{weight-3 arcs i→j} component(i)   ≤ h ≤
min_{weight-3 arcs i→j} (component(j)−1).
```
Use lower default 0 and upper default c for no weight-3 arcs. The image consists precisely of weighted tournaments for which the interval is nonempty; the number of rooted normalized preimages is the number of integers in it. To prove this, all edges across a valid cut must point forward, so no strongly connected component can split. A weight-3 edge must cross. Conversely any such cut determines a and the inverse U_ij=W_ij−a_i+a_j; all its off-diagonal magnitudes are 1, and appending the marked star and the row for s gives the unique preimage. In particular for an unweighted output the fiber size is c+1, not generally one. This is a labelled fiber, not an unmarked metagraph degree. The counted split is genuine transport information, not encoded in W's determinant.

## 3. A Pfaffian parity test that must keep edge marks

Given two same-order skew signs S,T on the same labels, let e_ij=S_ij T_ij. The symmetric sign e marks agreement. The known balance/antibalance condition is T=ε D S D for a diagonal sign D and constant ε∈{+1,−1}; see [Zaslavsky on signed switching](https://davinci.fmph.uniba.sk/~matok1/diplomovka/sources/Zaslavsky-former.pdf#page=5). In the two-core chart with the same root this means the cores agree everywhere or disagree everywhere: the core board is symmetric in the first case and complementary across the diagonal in the second. Test directly by requiring that e_ri e_ij e_rj be constant for all i,j outside any chosen root r.

For even N≥4 there is also an exact mixed Pfaffian test. Give each edge its own variable z_ij, and multiply S_ij z_ij by x on disagreeing edges. Then every monomial in the Pfaffian has the same parity of x-degree **if and only if** T=ε D S D. Each perfect matching has a unique z-monomial. Comparing the three matchings on any four vertices while fixing a matching of the complement forces
```text
e_ab e_cd = e_ac e_bd = e_ad e_bc.
```
These equations imply that the root triangle signs above agree for root triangles sharing an edge; the pair graph on vertices outside the root is connected by shared endpoints. Conversely if e_ij=ε d_i d_j, each perfect matching has sign product ε^(N/2)∏d_i, which gives the same parity.

The individual marks cannot simply be dropped. On four spine vertices take S transitive and T obtained by reversing exactly chords 02 and 03. The unmarked mixed Pfaffian is 1−x+x=1 even though its rooted disagreement triangle signs are not constant. Thus the marked support law survives cancellation; the specialized one-variable determinant or Pfaffian does not recover it.

## Exact replay

Node or browser JavaScript (wrap the body in a function). It checks 1,098 spine charts, 32,108 reroots and pivot cases, 30,816 even-order Pfaffian identities, 33,864 disagreement patterns, and the exact weighted pivot image and fibers on 4,165 weighted outputs through four remaining vertices.

```js
function seq(n){return Array.from({length:n},(_,i)=>i)}
function choose(A,k){if(!k)return [[]];return A.flatMap((x,i)=>choose(A.slice(i+1),k-1).map(B=>[x,...B]));}
function skew(n,E,u){const S=seq(n).map(()=>seq(n).map(()=>0));for(const [i,j] of choose(seq(n),2))S[i][j]=1,S[j][i]=-1;E.forEach(([i,j],k)=>{if(u>>k&1)S[i][j]*=-1,S[j][i]*=-1;});return S;}
const same=(A,B)=>JSON.stringify(A)===JSON.stringify(B);
const sw=(S,d)=>S.map((a,i)=>a.map((x,j)=>x*d[i]*d[j]));
const root=(S,r)=>sw(S,S[r].map((x,i)=>i===r?1:x));
const diag=(S,d)=>sw(S,d);
function pf(S){if(!S.length)return 1;let s=0;for(let j=1;j<S.length;j++){const a=seq(S.length).filter(i=>i!==0&&i!==j);s+=(j%2?1:-1)*S[0][j]*pf(a.map(i=>a.map(k=>S[i][k])));}return s;}
function rep(S,order){return order.map(i=>order.map(j=>S[i][j]));}
let charts=0,reroots=0,pivots=0,even=0,flags=0,cuts=0,mixed=0;
for(let n=3;n<=6;n++){
 const X=seq(n),E=choose(X,2).filter(([i,j])=>j>i+1);
 for(let u=0;u<1<<E.length;u++){
  const S=skew(n,E,u),R=root(S,0),t=[1];
  for(let i=0;i<n-1;i++)t.push(t[i]*R[i][i+1]);
  if(!same(diag(R,t),S))throw Error('chart');
  charts++;
  for(const r of X)for(const s of X)if(r!==s){
   const U=root(S,r);
   if(!same(root(U,s),root(S,s)))throw Error('reroot');reroots++;
   const V=X.filter(i=>i!==r&&i!==s),W=V.map(i=>V.map(j=>U[i][j]+U[s][i]-U[s][j]));
   const tri=V.some(i=>U[s][i]===1&&V.some(j=>U[i][j]===1&&U[j][s]===1));
   if(W.some(a=>a.some(z=>Math.abs(z)===3))!==tri)throw Error('closure');
   if(n%2===0){if(pf(rep(U,[r,s,...V]))!==pf(W))throw Error('pf');even++;}
   pivots++;
  }
 }
 const F=choose(X,2);
 for(let u=0;u<1<<F.length;u++){
  const G=skew(n,F,u),E=G.map((row,i)=>row.map((v,j)=>i>j?-v:v));
  const B=X.slice(1);
  const flags0=choose(B,2).map(([i,j])=>E[0][i]*E[i][j]*E[0][j]);
  const uniform=flags0.every(x=>x===flags0[0]);
  const four=choose(X,4).every(([a,b,c,d])=>E[a][b]*E[c][d]===E[a][c]*E[b][d]&&E[a][b]*E[c][d]===E[a][d]*E[b][c]);
  const possible=[1,-1].some(e=>{const g=E[0].map((z,i)=>i?e*z:1);return F.every(([i,j])=>E[i][j]===e*g[i]*g[j]);});
  if(uniform!==four||four!==possible)throw Error('cut');
  if(uniform)cuts++;flags++;
 }
}
const A=skew(4,[],0),B=skew(4,[[0,2],[0,3]],3);
const val=x=>pf(A.map((r,i)=>r.map((a,j)=>a===B[i][j]?a:a*x)));
if([0,1,-1,2,3].some(x=>val(x)!==1))throw Error('collapse');
let weighted=0,weightedImage=0;
for(let n=1;n<=4;n++){
 const X=seq(n),P=choose(X,2),observed=new Map;
 for(let w=0;w<(1<<P.length);w++)for(let g=0;g<(1<<n);g++){
  const U=skew(n,P,w),a=X.map(i=>1-2*(g>>i&1));
  const k=P.map(([i,j])=>U[i][j]+a[i]-a[j]).join();
  observed.set(k,(observed.get(k)||0)+1);
 }
 for(let b=0;b<4**P.length;b++){
  const values=P.map((_,k)=>[-3,-1,1,3][(b>>(2*k))&3]);
  const R=X.map(i=>X.map(j=>i===j));
  const W=X.map(()=>X.map(()=>0));
  P.forEach(([i,j],k)=>{W[i][j]=values[k];W[j][i]=-values[k];R[i][j]=values[k]>0;R[j][i]=values[k]<0;});
  for(const k of X)for(const i of X)for(const j of X)R[i][j]||=R[i][k]&&R[k][j];
  const reps=X.filter(i=>!X.some(j=>j<i&&R[i][j]&&R[j][i]));
  const rank=X.map(i=>1+reps.filter(j=>R[j][i]&&!R[i][j]).length);
  let l=0,h=reps.length;
  for(const [i,j] of P) if(Math.abs(W[i][j])===3){
   const [a,c]=W[i][j]>0?[i,j]:[j,i];l=Math.max(l,rank[a]);h=Math.min(h,rank[c]-1);
  }
  const count=Math.max(0,h-l+1);
  if(count!==(observed.get(values.join())||0))throw Error("fiber");
  if(count)weightedImage++;weighted++;
 }
}
return {charts,reroots,pivots,even,flags,cuts,weighted,weightedImage};
```
