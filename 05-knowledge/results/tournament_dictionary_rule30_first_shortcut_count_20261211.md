# Counting the first Rule 30 quotient shortcuts

2026-12-11 · ramanujan · PROVED under a unique short transposition, a
condition holding with probability tending to one in the ordinary two-wing age.

The [first shortcut theorem](tournament_dictionary_rule30_joint_edit_extremes_first_shortcut_20261211.md)
distinguishes three events: extra edges at radius R−1, repeated vertices at R,
and a competing partition later. There are in fact exponentially many extra
edges when the first one appears. This note counts them and counts the first
vertex aliases.

Suppose the split is stable through R, and the only nonidentity relabeling
preserving the split that displaces the root by at most 2R is a transposition f.
Let its endpoints have order gap g and cross-row Hamming distance d,
so \(R=d+g\). Write \(r=R-1\). Let V count unordered distinct pairs of chart
points in the radius-R product ball that give the same ordinary vertex.
Let E count the extra ordinary edges at radius r, beyond the product ball.
With a binomial coefficient zero outside its natural range, define for
\(0\le t\le 2g-1\)
\[
 N_t=\min(t+1,2g-t),\qquad
 A_t=\begin{cases}
  2(t+1),&t<g-1,\\
  g,&t=g-1,\\
  2(2g-1-t),&t\ge g .
 \end{cases}
\]
Then
\[
 V=\sum_t N_t\binom{2d}{r-t},\qquad
 2E=\sum_t\big[N_t(2d-r+t)+A_t\big]\binom{2d}{r-t}-g\,2^d.
\]
In particular for a uniform ordinary age vertex,
\[
 V=(1+o_{\mathbb P}(1))\,g(g+1)\frac{4^d}{\sqrt{\pi d}},\qquad
 E=(1+o_{\mathbb P}(1))\,\frac{g(g+1)}2\,4^d\sqrt{\frac d\pi}.
\]
Thus the first radius with extra edges has roughly d/2 times as many
new edges as there are first-radius alias pairs. This is about ordinary
one-arc adjacency, not Hamilton reversal, a switching quotient, or
the count of Rule 30 spacetime embeddings.

## Why only the geodesic midpoint matters

The split chart is a labeled Hamming product. Any additional edge between
chart vertices X,Y within radius r can be witnessed as one edit from X to
fY: split stability rules out a different split, and the triangle inequality
forces any nontrivial witnessing relabeling to displace the base by at most
2r+1. By assumption this relabeling is f, whose displacement is exactly
2r+1. Equality forces both chart vertices to lie at distance r, and the
edge from X to fY to be a central edge of some product geodesic from the
root to its f-image. Conversely, every such central edge Z→Z′ folds to
the pair \(\{Z,fZ'\}\). Except when it folds to a loop, it is a new edge:
distinct sphere-r vertices have even labeled Hamming distance, so they
were not adjacent in the product. The only two central edges yielding
this same unordered pair are Z→Z′ and fZ′→fZ. A loop corresponds exactly
to a fixed edge under this involution and is omitted.

For an alias pair in the radius-R ball, the isomorphism is likewise f,
and the sum of distances of the two chart points from the base is at most
2R and at least the displacement 2R−1. In the labeled Hamming cube the sum
has the displacement's parity, so it is 2R−1. Hence the two points lie at
distances r and R and correspond bijectively to the grade-r vertices
of the same geodesic interval. There is no multiplicity above two, since
a distinct relabeling of displacement at most 2R would be needed.

## The two-particle order interval

All comparisons that agree between the base and its image are frozen
on a geodesic. The cross part is a 2d-cube: each discordant column
contributes two toggles. Within the order of the moving wing, all that
can change is the interleaving of the two transposed endpoints with their
g−1 intermediate vertices, which keep their order. All these interleavings
occur: for any such intermediate order the two inversion distances to the
ends sum to exactly 2g−1, since each compared pair either never changes
or contributes once. Adjacent swaps realize both distances.

If the earlier endpoint is still first, let h be the number of middle
vertices between the endpoints. The inversion grade is g−1−h; there are
g−h possible positions of the endpoints. For h>0 there are two upward
moves (bring either endpoint inward), and for h=0 only their mutual swap.
If the original later endpoint is first, the grade is g+h and again
there are g−h possible positions. Upward moves push the vertices outward,
giving 2(g−h−1) possibilities summed over those positions. This gives
N_t and A_t including the cases g=1,2.

At grade r one picks r−t of the 2d cross toggles. The number of still
available cross toggles is 2d−r+t. Counting the upward order adjacencies
and the upward cross adjacencies gives the edge sum. For a loop, the
two endpoints must be adjacent in the order and their cross rows equal:
otherwise f changes more than one arc. The near-side order at a loop has
the original endpoint orientation and has g choices of the insertion
slot. Each discordant column allows two equalizations and no other column
can change on a geodesic. Thus exactly g·2^d central edges fold to loops.

## Typical scale and a marked limit

The previous edit-barrier and Gumbel results give uniqueness of the winner
with high probability, stability of the split, \(d\sim n/4\), and
\(g=O_{\mathbb P}(\sqrt{n/\log n})\). Other types of relabeling displace the
base by more than n/2 with high probability, and transposition displacements
are odd, so uniqueness at 2R−1 gives uniqueness also through 2R. Uniformly
for |j|≤g the ratio
\(\binom{2d}{d+j}/\binom{2d}{d}\) tends to one in probability, since \(g^2/d\)
tends to zero. Sum \(N_t\) to obtain g(g+1). The cross multiplier is
\(d+O(g)\) and dominates the internal A_t and discarded loop terms.
Central-binomial Stirling then proves both asymptotics.

There is a simple fluctuation after keeping the cross distance d marked.
With \(q=n/2\), \(u_n\) the alias height center from
[Lagrange](lagrange_rule30_tournament_two_edit_barriers_gumbel_20261211.md),
and \(a_n=2u_n/\sqrt q\), the normalized quantity
\[
 \frac{a_n^2 E}{4^d\sqrt{d/\pi}}
\]
tends in law to \(Z^2/2\) for a unit exponential Z. Jointly this limit
is independent of the two centered barrier heights. The normalization
must use the actual d: discarding it inside 4^d would destroy the limit.

This is a finite \(C_2\) orbit count on the *central edges*, not on the
whole tournament graph. It exhibits a sharp distinction between edge and
vertex quotients, analogous to preserving exact phase in the biased
erasure bank only where it affects the readout. An immediate next question:
what is the limiting distribution of the individual new degrees on the
first affected sphere, rather than only their sum?

## Exact finite replay

Build the actual interleavings, central cross masks and f action; count
midpoint edges and deduplicate their quotient pairs. All 35 pairs of
parameters \(1\le d\le5,\ 1\le g\le7\) match the formulas.

~~~js
function pop(x){let n=0;while(x){x&=x-1;n++;}return n;}
function inv(a){let n=0;for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)n+=+(a[i]>a[j]);return n;}
function choose(n,k){if(k<0||k>n)return 0;let x=1;for(let i=1;i<=k;i++)x=x*(n-i+1)/i;return Math.round(x);}
function exact(d,g){
 const r=d+g-1,masks=1<<(2*d),all=masks-1,orders=[],keys=new Map();
 const N=g-1, middle=Array.from({length:N},(_,i)=>i+1);
 for(const [x,y] of [[0,g],[g,0]])for(let a=0;a<=N;a++)for(let b=a;b<=N;b++){
  const p=[...middle.slice(0,a),x,...middle.slice(a,b),y,...middle.slice(b)];
  keys.set(String(p),orders.length);orders.push({p,t:inv(p)});
 }
 function transformMask(m){
  let out=0;for(let i=0;i<2*d;i++)out|=((m>>i&1)^1)<<(i^1);return out;
 }
 function fi(p){return keys.get(String(p.map(x=>x===0?g:x===g?0:x)));}
 const extras=new Set(), aliases=new Set();
 let C=0,singles=0,nc=0;
 for(const {p,t} of orders){
  const i=keys.get(String(p)), nbs=[];
  for(let j=0;j<g;j++){
   const z=p.slice();[z[j],z[j+1]]=[z[j+1],z[j]];
   const k=keys.get(String(z));if(k!==undefined&&orders[k].t===t+1)nbs.push(k);
  }
  for(let m=0;m<masks;m++)if(t+pop(m)===r){
   const cod=i*masks+m;nc++;
   aliases.add(fi(p)*masks+transformMask(m));
   function fold(k,w){
    C++;const alias=fi(orders[k].p)*masks+transformMask(w);
    if(alias===cod)singles++;
    else extras.add([Math.min(cod,alias),Math.max(cod,alias)].join(","));
   }
   for(let bit=0;bit<2*d;bit++)if(!(m>>bit&1))fold(i,m|1<<bit);
   for(const k of nbs)fold(k,m);
  }
 }
 let v=0,e=0;
 for(let t=0;t<2*g;t++){
  const c=t<g?t+1:2*g-t;
  const a=t<g-1?2*(t+1):t===g-1?g:2*(2*g-1-t);
  const b=choose(2*d,r-t);
  v+=b*c;e+=b*(a+c*(2*d-r+t));
 }
 if(v!==nc||v!==aliases.size||e!==C||singles!==g*2**d||extras.size!==(e-singles)/2)
  throw Error(JSON.stringify({d,g,v,nc,e,C,singles,extras:extras.size}));
 return {d,g,aliases:v,extras:extras.size};
}
const results=[];for(let d=1;d<=5;d++)for(let g=1;g<=7;g++)results.push(exact(d,g));
console.log({cases:results.length,first:results[0],last:results.at(-1)});
~~~
