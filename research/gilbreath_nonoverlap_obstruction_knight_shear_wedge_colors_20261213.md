# Disjoint Gilbreath cones, marked wedge colors, and the knight boundary

Use half-gaps x_i=(p_(i+3)−p_(i+2))/2, p₁=2. Cell (t,i) is orange if D^t x at column i is at least two. It is indexed by its actual top support [i,i+t]. A full top-anchored tile with base [a,b] consists of all cells [i,i+t] contained in [a,b]. This is the full **input** triangle, not the forward source triangle or a clipped paint mask.

## The infinite disjoint-cover test

For any prescribed colored set, attach its entire support interval to each marked cell. Form the overlap graph of these intervals (an edge for shared top indices). Any two marks in one connected component **must** be put in the same tile: otherwise the two tiles repeat a top cell. The hull of the component, if finite, is the smallest possible tile for the component. The hulls of distinct components are disjoint: a chain of overlapping intervals contains every top index between its extremes, so overlapping hulls would already have given an overlap edge. These statements remain valid for an infinite set by using finite chains. An unbounded overlap component has no finite tile.

Thus for any nondecreasing integer boundary f(t), a disjoint full-tile cover strictly on the side i>f(t) exists iff every overlap component has a finite hull [a,b] and a>f(b−a). The hull apex is the lowest and leftmost extremum, so nothing else within that tile can violate the boundary. Change > to ≥ for an allowed boundary contact. This is an equivalence on the **infinite** support family, not a rendering heuristic. Marked source paths can still share cold inputs; disjoint full cones are a strictly stronger requirement than disjoint orange ownership.

**The prime array already obstructs both strict variants in the prompt.** The actual orange cells (t,i)=(7,21),(8,24) are exactly on i=3t, so strict no-touch coverage under that line fails before asking for disjointness. Their top intervals are [21,28] and [24,32] (prime spans 83→127 and 101→149), both of height 2 in half-gap units. Overlap has positive length, so the obstruction survives allowing mere boundaries of tiles to touch. A disjoint assignment must put them in a single tile with base containing [21,32], and its required apex (11,21) is outside even the *closed* triple wedge. Merely allowing boundary contact does not repair it. There is an obstruction even to the **unit** wedge for disjoint full cones: by prime 1033 the connected hull [85,171] forces (86,85). If sharing one top endpoint is allowed and chains must overlap in at least two indices, the hull [393,787] by prime 6053 forces (394,393). The code checks both directly. These obstructions do not refute the cellwise Gilbreath conjecture, nor the sharp observed cellwise triple wedge: they refute using those full tiles without overlaps. The prior [larger-parent source census](https://github.com/eliottcassidy2000/math/blob/5a134146f325553c2c150c6b02e45236ee1e2a34/research/gilbreath_opposite_staircases_causal_source_exception_20261213.md) is about a different forward cover.

## Colors that retain arithmetic rather than fill the hull

For a nonnegative height h, keep its height band [2^κ,2^(κ+1)) (with separate 0 and 1), its parity and the signed residue in an odd modulus m. On each comparison retain an arrow from the numerically larger parent and its smaller-sibling price. If the arrow is known, the congruence of the child is just that of parent minus sibling. If both signed parent residues and the signed child residue are known and the parents differ on the m-channel, then at an odd m the residues distinguish the two possible comparisons: d and −d can coincide only at d=0. A zero-residue comparison remains unresolved without another modulus or a real order test. The same physical sign must satisfy each CRT channel, as in the [odd-modulus signed Collatz tables](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/collatz_a002061_covariance_20261204/README.md). This shares a sign contract with those tables, not the Collatz update law.

There is an exact geometric wedge decoder. For a residue u let |u|_m denote its distance to zero in the centered odd ring. The [ordinary 1/8 wedge](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/wedge_aliquot_quarter_clock_rh_bit_20261209/README.md) sorts two magnitudes and forgets their independent reflections. Here the unordered magnitudes plus **one relative reflection bit** recover the folded result |u−v|_m: use |a−b|_m on the same sheet and |a+b|_m on opposite sheets. Whenever both magnitudes are nonzero the bit is necessary, since equal folded outputs imply 2a=0 or 2b=0 modulo m. For example the wedge pair {1,2} mod 7 gives 1 or 3. This recovers one folded output, not the absolute height, and loses the marked direction needed to reuse it against a third cell.

For the infinite problem a finite autonomous palette cannot be the whole proof. If two different heights a<b received the same label, an exact local rule detecting output at least 2 would have to agree on comparisons with every fixed c. If b−a≥2 take c=a; if b=a+1 and a≥1 take c=a−1; if (a,b)=(0,1) take c=2. Each has opposite output classes. Thus under a cap M≥2 any universally exact daughter-color rule with a cold/orange decoder needs at least M+1 parent labels. This does not prohibit a finite proof on an arithmetically restricted subset, or one with external comparison and height certificates. It does show why a fixed palette on unrestricted integer tapes cannot certify the infinite dynamics alone.

A useful non-exact palette comes with a **sound certificate**: for each cell keep a lower bound L (including the least height in its certified residue/height band) and upper bound U. Reject incoming larger-parent arrows inconsistent with the tagged residues. For every remaining arrow bound the child by U(parent)−L(sibling), take their maximum, and round down to the largest height consistent with the child's certified band and residues. If it is at most one on the outer region, that is a genuine proof; if the mark has not been proved, it must be treated as unresolved, not guessed. Along the actual causal source path the sum of these nonnegative sibling prices is bounded by the input height minus the output height. This permits strict, non-overlapping *owned orange cells* with shared input certificates; do not fill their hulls. A prime-side theorem forcing enough such prices or ruling out zero-price signed traces uniformly is still missing.

## Knight step and square-sum checks

The shear (t,i)↦(i−t,t), measuring one endpoint against the backward light ray, takes the boundary i=3t to the infinite chain (2t,t). Consecutive sites are literally a knight displacement (2,1); the two observed touches become (14,7) and (16,8). The [old knight–Gaussian-square atlas](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/chess_transpose_39_right_triangle_20261205/README.md) gives (2+i)^2=3+4i: the directed step's squared legs are exactly the two slopes 3t,4t of the top intervals. This is a straight knight *ray*, not a knight tour. On the complete half-plane a knight graph does not encode cone closure: the same shear also admits steps in other directions, which cannot replace overlap ownership.

A tour gives a different reading. The [8×8 knight-tour archive](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/nine_tilings_knight_62_clifford_20261204/README.md) uses move probes as differences, with the lost constant on each cut component tested against the requested observable. The same exact observation holds for our height residues: signed differences along any marked knight path determine its residues up to the additive residue at its starting cell; one absolute anchor per component is necessary and sufficient for full readout. The signed sum around a closed tour must vanish modulo m. This can be used to scan marked colors without filling a triangle, but a knight move is not an adjacent-difference update and unsigned differences do not provide this decoder.

There are exact, separately typed square-sum connections:
* Top interval endpoints on the strict boundary would be 3t and 4t; their sum is 7t, square exactly when t=7u² for positive integer u. Thus (21,28) has square sum 49; (24,32) does not. The distinction is not visible if one replaces both endpoints by an unmarked hot bit.
* The second touch carries the actual square-sum edge 8–17 (sum 25, difference 9). In the square-sum graph it is the *new* available difference on admitting vertex 17. Admitting 15 first adds difference 14 via 1–15, and 16 is a square, hence adds **no** new available difference. These are applications of the [archived difference-growth law](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/research/metagraph-tiling-fibers-and-square-sum-difference-defect.md).
* The first touch's column 21 is an actual difference at n=23: 2–23 sums to 25, and 23 is its first possible top vertex. All three unoriented square-sum Hamilton paths on [23] use 2–23 (finite replay below). The archived missing *used* difference there is 14, even though it is ambiently available via 1–15. Do not conflate this with 7 and 21 as excluded values in the archived **tournament Hamilton-path count** problem.
* The odd prime multiplication quotient gives a further exact loss test. Nonzero t↦(3t,4t) can be recovered from ordered residues by subtraction. If only the folded unordered pair survives then t is recoverable up to common sign except modulo 5, where all nonzero t occupy one wedge report. Indeed a swap at primes other than 3 requires (4/3)^2=±1, so the only candidates are 7 and 5. At 7 the legs already agree up to sign; at 5 they swap by a nontrivial multiplier. At 3 one leg is zero and the other gives t up to sign. This is the same order-of-multiplication issue as the modular Collatz tables but with no dynamical extrapolation.

The [archived weighted detours on the square-sum graph with 24 vertices](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/nine_wedge_cube_e61_20261129/SQUARE-SUM.md) also give the *weighted* length progression 15,17,19,21 at its lowest tuning. Its three detours are edge-disjoint, with a shared marked endpoint allowed. That makes a concrete alternative to insisting all full input cones be disjoint: keep the update pieces disjoint on their own support and explicitly allow a shared boundary register. The length 21 in this weighted path construction is neither a Hamilton-path count nor the Gilbreath column number as an invariant.

## Replay

Generates the actual first 1,003 primes and their unshifted normalized half-gap cones, then checks the geometric obstructions and separately enumerates the three square-sum Hamilton paths at order 23.
```javascript
const prime=n=>n>1&&Array.from({length:Math.floor(Math.sqrt(n))-1},(_,j)=>j+2).every(q=>n%q);
const pp=[];for(let q=2;pp.length<1003;q++)if(prime(q))pp.push(q);
let a=Array.from({length:1000},(_,i)=>(pp[i+2]-pp[i+1])/2), hot=[];
for(let t=0;a.some(h=>h>=2);t++){
 for(let i=0;i<a.length;i++)if(a[i]>=2)hot.push([i,i+t,a[i]]);
 a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));
}
function groups(n, interior){
 const out=[];
 for(const [i,j] of hot.filter(x=>x[1]<=n).sort((x,y)=>x[0]-y[0]||y[1]-x[1])){
   const g=out.at(-1);
   if(!g || i>g[1]-interior)out.push([i,j]);
   else g[1]=Math.max(g[1],j);
 }
 return out;
}
const ck=(r,w)=>{if(!r)throw Error(JSON.stringify(w))};
ck(hot.some(x=>x.join()==="21,28,2")&&hot.some(x=>x.join()==="24,32,2"),"roof witnesses");
ck(groups(32,1).some(x=>x.join()==="21,32"),"strict-overlap merge");
ck(groups(171,0).some(x=>x.join()==="85,171"),"cell overlap");
ck(groups(787,1).some(x=>x.join()==="393,787"),"interior-only overlap");
const n=23,adj=Array.from({length:n+1},(_,i)=>Array.from({length:n},(_,j)=>j+1).filter(j=>i!==j&&Number.isInteger(Math.sqrt(i+j))));
let found=0;
function dfs(p,S){
 if(p.length===n){
  if(p[0]<p.at(-1)){found++;ck(p.some((v,i)=>i&&Math.abs(v-p[i-1])===21),p);}
  return;
 }
 for(const v of adj[p.at(-1)])if(!(S>>v&1))dfs(p.concat(v),S|(1<<v));
}
for(let i=1;i<=n;i++)dfs([i],1<<i);
ck(found===3,found);
for(const q of [3,5,7,11,13,17,19,23,29,31]){
 const abs=x=>Math.min(x%q,q-x%q);
 const keys=new Map;
 for(let t=0;t<q;t++){
  const k=[abs(3*t),abs(4*t)].sort((a,b)=>a-b).join(",");
  if(!keys.has(k))keys.set(k,[]);keys.get(k).push(t);
 }
 ck(keys.size===(q===5?2:(q+1)/2),q);
}
```

## What one added color channel buys on a fixed finite prefix

Use exactly the first 159 half-gaps, take their shrinking triangle through row 49, and supply an independently read residue of each true height modulo Q. Initialize U at the exact top gaps. At each subsequent pair a,b, allow a parent direction only when its signed difference of parent residues equals the child residue. Its candidate upper bound is the parent's U minus the sibling's least nonnegative residue (use the exact sibling at row zero). Take the max of allowed directions and round down to the child's residue. This upper-bounds the true height by induction, without being given the directions. No premise says that the required residue bank is proved on the infinite prime array; this is the cost of information in a finite input model.

| Channels | False orange reports overall | False orange on or outside i=3t |
|---|---:|---:|
| Parity only, Q=2 | 4587 | 2586 |
| Parity and mod 3, Q=6 | 6 | 0 |
| Parity and mod 5, Q=10 | 0 | 0 |

There are 365 genuinely orange cells in the positive rows of this shrinking prefix. The Q=6 certificate still reports the genuinely orange boundary cells; it does not certify a **strict** triple wedge. Mod 3 distinguishes the direction at 3413 comparisons, without giving the directions as side information. One false parity-only report is (t,i)=(8,21), with upper height 3 and true height 1. This is not the rectangular raster, whose right edge uses additional hidden inputs.

```javascript
const p=[];for(let i=2;p.length<162;i++)if(p.every(q=>q*q>i||i%q))p.push(i);
const A=Array.from({length:159},(_,i)=>(p[i+2]-p[i+1])/2), R=[A];
for(let t=1;t<=49;t++)R.push(R[t-1].slice(1).map((b,i)=>Math.abs(b-R[t-1][i])));
const out=[];
for(const Q of [2,6,10]){
 let U=A.slice(), falseAll=0,falseOutside=0,hot=0,signs=0;
 for(let t=1;t<R.length;t++){
  const parent=R[t-1].map(x=>x%Q), child=R[t].map(x=>x%Q);
  U=child.map((c,i)=>{
   const allowed1=(parent[i]-parent[i+1]+Q)%Q===c,
         allowed2=(parent[i+1]-parent[i]+Q)%Q===c;
   const x=allowed1?U[i]-(t===1?A[i+1]:parent[i+1]):-Infinity;
   const y=allowed2?U[i+1]-(t===1?A[i]:parent[i]):-Infinity;
   const h=Math.max(x,y), w=h-((h-c+Q)%Q);
   if(w<R[t][i])throw Error([Q,t,i,w]);
   if(allowed1!==allowed2)signs++;
   if(R[t][i]>=2)hot++;
   else if(w>=2){falseAll++;if(i<=3*t)falseOutside++;}
   return w;
  });
 }
 out.push([Q,hot,falseAll,falseOutside,signs]);
}
if(JSON.stringify(out)!==JSON.stringify([[2,365,4587,2586,0],[6,365,6,0,3413],[10,365,0,0,3486]]))throw Error(out);
```
