# Disjoint Gilbreath staircases: the exact seam color and the knight boundary

Put A(0,x)=(q_(x+1)−q_x)/2 with q_0=3 for the prime tape, and A(t+1,x)=|A(t,x+1)−A(t,x)|. Write I=[x,x+t+1) for a cell and X(I)=A(t,x). The arguments below apply to any nonnegative integer tape. Orange means X≥2. A finite top-attached triangle of base [a,b) contains every cell whose support is a nonempty subinterval of [a,b). The comparison boundary is defined at cell coordinates: x≥3t or strictly x>3t, with x>0 in both variants. No overlapping **cells** means no shared top gap. A separate result below treats triangles that cannot even touch along a top edge.

## 1. Exact infinite criterion

Make the orange support intervals into an interval graph, joining two when they share a top gap. Every connected component must lie in one tile: if adjacent orange supports belonged to distinct tiles, the shared gap would be in both. The component's span is itself an interval. Distinct component spans share no top gap, since any overlapping spans would share a gap already covered by an interval from each component. Thus the component spans are the unique minimal cover under inclusion of the footprint, and minimize total triangular area (merging adjacent nonempty spans strictly increases area). On the half-line, the only infinite-span obstruction is an unbounded component. Equivalently a finite-tile cover with no slope constraint exists iff there are arbitrarily late **clean seams**: cuts between successive top gaps that no orange interval straddles. (If orange activity is bounded, all sufficiently late seams are clean.) With a monotone wedge the other obstruction is a single component span whose deepest cell fails the boundary inequality. The same span criterion with interval touching counted as an edge applies if the closed triangles must not touch each other at all.

Strict clearance from x=3t already fails at the two real marked cells. More strongly, even **weak** clearance fails for a disjoint cover. Two real orange supports [21,29) and [22,30) share seven gaps. Their common tile must contain [21,30), whose deepest cell (21,8) has height **1** but lies outside x≥3t. A tiling obstruction need not be an orange violation. The marked pair (21,7),(24,8) itself forces [21,33), with height 1 at its illegal apex (21,11). In the archived 505-cell photo, literal computation gives 19 components, minimum disjoint area 4,174, and three bad component spans [21,36), [37,73), [85,166). The area is the unconstrained disjoint minimum; there is no weak triple-slope cover at all. Counting even shared base endpoints as contact gives four spans [2,3), [4,5), [6,11), [12,166); the last even fails the unit slope. These finite contradictions persist in the infinite prime diagram. They do not disprove pointwise x≥3t or Gilbreath.

## 2. Four height colors solve the seam certification problem exactly

At a seam k, start with the crossing seed [k−1,k+1). The only two families that need testing are [k−1,b), b≥k+1, and [a,k+1), a≤k−1: every other crossing cone has two smaller crossing parents, so binary closure fills the interior. On each ray, a step compares its previous crossing value p with the newly exposed **one-sided** center h (support [k,b) or [a,k), respectively). With the seed binary, the exact safety condition is
```
h ≤ 1+p,    and then p_new=(h+p) mod 2.
```
Thus the pure-side centers need only four colors: 0, 1, 2, and ≥3. Color 2 is a conditional pass; color ≥3 is an unconditional failure. Equivalently the running p bits can be supplied by a Pascal boundary scan encoded by the halved Collatz parity register; it is not necessary to reconstruct the full heights of orange neighbors. This is an iff certificate for a clean seam, not a source of infinitely many such seams. At a seam with seed already orange no flank colors can rescue it.

For the odd-table sidecar, let q=2m+1. Represent residues by signs with absolute indices 0,…,m, and keep the comparison sign on the observed difference edge. For height residues u,v, the modular multiplication label can be stored in the signed-transpose wedge and propagated against any marked multiplier r by signed linearity: `r|u_actual−v_actual| ≡ sign(u_actual−v_actual)(r u−r v) (mod q)`. Here the sign is read on the **actual integer heights**; it is not an inequality between residue representatives. This gives a consistent product transport, not an order test. In particular specifying residues at **every** compared cell and the comparison signs still need not settle the height-color gate. For the actual 208-gap prefix through 1291, the 53 successive fixed flank heights on the next sharp-boundary diagonal have sum 34. Append half-gap 35 instead of the true successor: its apex after these folds is 1 (the terminal integer is 1361, a prime but not the successor). Appending 35+2q instead yields 1+2q. Both give identical residues mod q and parities at every site on that part of the new diagonal, and the same comparison signs, since the running value always strictly exceeds the next center. This example extends to any finite bank of odd moduli using their least common multiple. It pinpoints why one must retain the height-2 gate, a valid magnitude bound, or information genuinely supplied by consecutive primes.

## 3. Knight routes along a slope-three contact line

The displacement from (21,7) to (24,8) is (3,1). In x≥3t there is exactly one two-move knight path between these contacts: via (23,6). The other two-move order goes via (22,9) outside. The legal intermediate has height 0 on the actual prime array; the knight route does not glue the orange cells. Both actual orange endpoints have height 2 and inherit from top gap 28 (113→127, half-height 7). Choosing the larger parent at each step, their backward direction words are RRRRRRR and LLLLRRRR, with total sibling loss 5 each. Reachability, retained height, and disjoint ownership are three different marks.

For a boundary-to-boundary displacement (3r,r) anywhere on this line, the exact shortest knight length is the least even integer ≥3r/2. Indeed each move increments x by at most 2 and flips chess color, while the endpoint displacement has even coordinate sum. For each block r=4 use one step (2,−1) followed by five (2,1) steps; add r mod 4 copies of the two-step route above. For the displayed contacts and forward x,t this construction remains at nonnegative depth. The count below concerns the linear half-plane x≥3t with no top floor restriction. All shortest routes for r=4m have x-increment +2 at every step. Their slack x−3t therefore evolves by +5 or −1, with m upsteps. The total is the Fuss–Catalan count `binom(6m,m)/(5m+1)`; among them `5 binom(6m−1,m−1)/(6m−1)` avoid every intermediate boundary contact for m≥1. These are paths, not tilings. To see the counts, reversing a nonnegative excursion and negating its steps gives +1/−5; the usual first decomposition for the original +5/−1 excursion gives C=1+z C^6 (the first +5 is followed by five successive downcrossings separated by excursions plus the root suffix). The first-return series is z C^5. Coefficients follow by Lagrange inversion. Positive x increments keep each path vertex-simple.

## 4. What transfers from square sums and archived routes

The [square-sum note](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/square_sum_23_theta_nested_f1_projective_gate_20261208.md) records the C5 repair at 15 and the forced end handoffs at 16 and 17. Its order-23 forbidden setting has both joins 7–2 and 2–14 vying for the same port, already used by 2–23. The exact common idea is an ownership constraint: at 23 two separately legal edges cannot share the remaining degree slot, and here two individually admissible supports cannot use the same top gap while retaining two tile owners. It is not a numeric equality or an isomorphism. Literal labels check this: 21–15, 7–9 and 8–17 are square-sum edges; neither original coordinate pair (21,7) nor (24,8) is. The strict one-intermediate knight test keeps a marked port, as do the [closed knight tour ghost checks](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/nim39_fraction_dynamics_20261210/KNIGHT.md), but they are a different graph and target. The [one-eighth multiplication table](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/ramanujan_collatz_eighth_wedge_20261130/README.md) supplies reflection and sign bookkeeping, the [staircase tournament](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-STAIRCASE-TOURNAMENT.md) supplies parity plus oriented comparison margins, and the [nested staircase audit](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-NESTED-STAIRCASES.md) supplies the contact data and the original overlapping optimization.

## Replay

The 505-cell reconstruction uses primes directly. Exhaustion checks 98,304 seam instances and verifies the knight ballot formulas by independent dynamic programming through m=30.
```js
function primes(n){const a=[];for(let i=3;i<=n;i+=2)if(!a.some(p=>p*p<=i&&i%p===0))a.push(i);return a}
function arr(g){const rows=[];while(g.length){rows.push(g);if(g.every(v=>v<=1))break;g=g.slice(1).map((v,i)=>Math.abs(v-g[i]));}return rows}
function blocks(o,touch=false){const z=[];for(const [a,b] of o.slice().sort((a,b)=>a[0]-b[0]||b[1]-a[1])){const v=z.at(-1);if(v&&(touch?a<=v[1]:a<v[1]))v[1]=Math.max(v[1],b);else z.push([a,b]);}return z}

const pp=primes(1500),g=pp.slice(1).map((p,i)=>(p-pp[i])/2),rows=[g];while(rows.at(-1).length>1){const a=rows.at(-1);rows.push(a.slice(1).map((v,i)=>Math.abs(v-a[i])))}
const photo=[];for(let t=0;t<50;t++)for(let x=0;x<159;x++)if(rows[t][x]>=2)photo.push([x,x+t+1]);const out=blocks(photo);
const assert=(b,s)=>{if(!b)throw Error(s)};
assert(photo.length===505&&out.length===19,"photo");
assert(JSON.stringify(blocks(photo,true))===JSON.stringify([[2,3],[4,5],[6,11],[12,166]]),"closed contact");
assert([false,true].every(strict=>out.filter(([a,b])=>strict?3*(b-a-1)>=a:3*(b-a-1)>a).length===3),"three illegal blocks");
const cs=[[21,29],[22,30],[23,31],[24,33]]; assert(cs.every(([a,b])=>rows[b-a-1][a]>=2),"orange contacts");
assert(rows[8][21]===1&&rows[6][23]===0,"binary bridges");
const e=Array.from({length:53},(_,j)=>rows[j][207-j]);assert(e.reduce((a,b)=>a+b,0)===34&&pp.includes(1361),"aligned fold");
let checks=0;
for(let w=0;w<4**7;w++){
 const b=Array.from({length:7},(_,i)=>(w>>(2*i))&3), rr=[b];while(rr.at(-1).length>1){const a=rr.at(-1);rr.push(a.slice(1).map((v,i)=>Math.abs(v-a[i])))}
 for(let k=1;k<7;k++){
  let truth=true;for(let a=0;a<k;a++)for(let z=k+1;z<=7;z++)truth&&=rr[z-a-1][a]<2;
  const seed=Math.abs(b[k-1]-b[k]);let ok=seed<2,p=seed;
  for(let z=k+2;z<=7&&ok;z++){const h=rr[z-k-1][k];ok=h<=1+p;p=(h+p)%2;}
  p=seed;for(let a=k-2;a>=0&&ok;a--){const h=rr[k-a-1][a];ok=h<=1+p;p=(h+p)%2;}
  assert(truth===ok,"seam");checks++;
 }
}
function tour(m){let dp=new Map([[0,[1n,1n]]]);for(let j=1;j<=6*m;j++){const q=new Map();for(const [h,[a,b]] of dp)for(const s of [5,-1])if(h+s>=0){let [u,v]=q.get(h+s)||[0n,0n];q.set(h+s,[u+a,v+(h+s>0||j===6*m?b:0n)]);}dp=q;}return dp.get(0);}
function bin(n,k){let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);return a;}
for(let m=1;m<=30;m++){const [a,b]=tour(m);assert(a===bin(6*m,m)/BigInt(5*m+1)&&b===5n*bin(6*m-1,m-1)/BigInt(6*m-1),"knight");}
console.log({out,checks});

```
