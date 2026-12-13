# Gilbreath: forced disjoint hulls, a four-color cut test, and the signed odd wedge

**Proved:** exact disjoint-tiling criterion for finite and infinite orange sets, an actual-prime counterexample to the disjoint triple-slope variant, a two-edge cut criterion, and the sharp precision loss from folding residues independently. **Open:** the orange-free triple-slope region itself and Gilbreath. The counterexample needs no claim about either open question.

## 1. The infinite disjoint cover is a partition of the input axis

Use zero-based (x,t), with top row the unshifted half-gaps between odd primes, starting with (5−3)/2=1. The input span of a cell is the inclusive integer interval [x,x+t]. Its full staircase comprises the cells whose spans are subintervals of that interval. Mark orange when height is at least 2. For t≥1 the shift by −1 in [Chase–Hunter–Tao §1.1](https://arxiv.org/html/2607.08712v1#S1.SS1) makes no difference. Geometric convention: “no overlap” means no common cell; permitting edge contact between the unit-square drawings is different from requiring positive clearance. Both variants already fail below. A wall is specified by which cells are allowed, and the entire tile must lie on its allowed side.

Form the interval overlap graph of the orange input spans, joining two spans if they have a common top-row cell. Every connected component must be put into a single tile: the two initially chosen tiles for adjacent spans would share that top cell, and one repeats along a finite path. For a finite-hull component its union is the entire hull as an integer interval, so distinct component hulls themselves share no cell. Therefore:

- A finite-tile disjoint cover exists iff each component hull is finite and its full triangular tile is wall-legal. In that case the component hulls are the unique minimum-area cover (with no empty-purpose pieces). This includes infinitely many components. The height/area formula is (t+1)(t+2)/2 for a span of depth t; any actual enlargement or merger strictly raises area.
- On a hereditary allowed side, legal hull apex is enough. In particular x≥s t, x>0, is hereditary for s≥0 because subintervals only move the left endpoint right and decrease the depth. For any fixed s>0, an unbounded component already has a finite witness to infeasibility: connect an interval with left endpoint a to one with right endpoint >a+a/s by a finite path.
- If even contact between closed cell squares is prohibited, also join spans at distance one. Singletons next to one another are therefore different under this stricter convention. Likewise if wall equality is prohibited, replace the weak inequality by a strict one; our counterexample already fails the weak inequality.

For actual primes, (21,7) and (24,8) both have half-height 2. Their input spans [21,28] and [24,32] share five top cells. The least possible containing tile has apex (21,11), and 21<33. In fact the first failing prefix for the cell-disjoint cover is through top site 29: (22,7), of half-height 3, already forces [21,29] with (21,7). Through site 28 the canonical cover is legal. For the marked pair alone an additive wall relaxation x+b≥3t needs b≥12. This is not a claim that the forced apex itself is orange. In particular, the finite picture cannot settle the unmodified outer-boundary conjecture.

## 2. What the orange colors should distinguish

Write X_t(x) for the exact height. Cut immediately before top input b. A cell crosses it iff x<b≤x+t. The cut separates disjoint components precisely when every crossing cell is binary, and this has a one-dimensional exact test, valid for an infinite tape as well as a finite prefix.

Start with |X_0(b−1)−X_0(b)|≤1. If the crossing portion of row t is binary, all interior crossing children in the next row are binary automatically (both parents cross). There are at most two exposed children. At the right edge compare h=X_t(b) with e=X_t(b−1). At the left edge compare h=X_t(b−t−1) with e=X_t(b−t). Omit a child if its span is unavailable. Here e is a crossing-parent bit. The child survives exactly when h≤1+e. Thus with the first crossing failure as stopping rule the four colors {0,1,2,≥3} are enough: 0/1 never veto, 2 vetoes only at a 0, and ≥3 always vetoes. The crossing bits can be computed by Pascal/Lucas XOR from top parity; no assumption on an eventual binary region is used. This cuts the geometric condition down to two measured flanks, not a proof that the prime flanks pass.

There is a sharp odd-table distinction for recovering those colors. Write F_m(h)=min(h mod m, (−h) mod m), the centered magnitude, i.e. the one-column observer after forgetting the input sign in the [signed one-eighth wedge](../05-knowledge/results/micro_macro_descent_atlas_20261205/THE-EIGHTH-WEDGE-AND-THE-CUBIC-COLLATZ-COORDINATE.md). With the parity bit, a single odd modulus M recovers every 0≤h≤M and fails at M+1. With several pairwise coprime odd moduli m_i>1, if they are folded **independently**, the first cap allowing two indistinguishable heights is
```
min (A+B)  over allocations of the entire moduli to two products A,B.
```
Indeed for h<h' of the same parity, put α=(h'+h)/2 and β=(h'−h)/2; then α≥β>0. For each modulus, equality of folded observations is equivalent to m_i|α or m_i|β. Thus h'=α+β≥A+B for some allocation. Conversely set (α,β)=(max(A,B),min(A,B)). Keeping one *common* sign across the residues instead gives the fold at M=product m_i by CRT, with no collision through M. Signs can be synchronized within blocks first; the same formula then applies to products of the blocks. For 3 and 7 the first independent alias is 4 and 10. For a color-changing alias, 3 and 5 cannot distinguish height 2 from 8 (both even, identical folds), whereas a common sign at modulus 15 can. Colors attached only to orange cells therefore still need a sign/precision convention. A fixed finite chart cannot replace actual height bounds: 2 and 2+2M have the same data even with a common sign. This is the same loss of a marked phase as in the wedge's Collatz observer, not a transfer of the Collatz dynamics to this array.

## 3. The two marked cells meet two older structures

**Knight move in the allowed chamber.** Defect w=x−3t. For unit knight moves its absolute changes are 1,5,7 (5 twice among antipodal directions); each move also changes checkerboard parity. The two possible two-move routes from (21,7) to (24,8) are through (22,9) and (23,6). The first incurs w=−5, the second w=5. Thus the unique shortest route staying in the closed chamber runs through column 23. The same identity holds between (3t,t) and (3(t+1),t+1) for t≥1. This is a genuine marked link, but does not repair the overlapping cones. As in the [October knight ring ledger](../04-computation/experiments/chessboard_weave_20261006_knight_rings.py), keep crossing data rather than counting visits.

**Square-sum ports.** In the growth graph on 1,…,n, birth n=21 has ports 4 and 15, n=22 ports 3 and 14, n=23 ports 2 and 13, and n=24 ports 1 and 12. These are parallel port rows from the same square levels 25,36: reflection x↦25−x and x↦36−x. Only 23 among these four births produces a Hamilton path. At 15 the ports are 1 and 10 (16,25); 16 and 17 each add a single port (9 and 8 respectively, from 25); both extend a Hamilton path. So the shared structural warning is exact: knowing the two locally legal ports and their common arithmetic template does not determine global feasibility. Square-sum needs endpoint capacity and forbids a premature proper cycle; the disjoint cover needs the component hull to fit the wall. See the archived [endpoint/ear ledger](../05-knowledge/results/square_sum_ports_20261023/README.md). This is not an equivalence between the two existence problems.

## Replay

```js
function rows(a){const o=[a];while(a.length>1){a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));o.push(a)}return o}
function direct(R,b){return R.every((r,t)=>r.every((v,x)=>!(x<b&&b<=x+t)||v<=1))}
function gate(R,b){if(R[1][b-1]>1)return false;for(let t=1;t<R.length-1;t++){
 const r=R[t],s=b-t-1;
 if(b<r.length&&r[b]>1+r[b-1])return false;
 if(s>=0&&r[s]>1+r[s+1])return false;
 }return true}
let tests=0;
for(let n=2;n<=7;n++)for(let j=0;j<4**n;j++){
 const R=rows(Array.from({length:n},(_,i)=>(j>>(2*i))&3));
 for(let b=1;b<n;b++){if(direct(R,b)!==gate(R,b))throw Error("gate");tests++}
}
if(tests!==123792)throw Error("count");
const P=[];for(let k=2;P.length<40;k++)if(P.every(p=>p*p>k||k%p))P.push(k);
const R=rows(P.slice(2).map((p,i)=>(p-P[i+1])/2));
if(R[7][21]!==2||R[7][22]!==3||R[8][24]!==2)throw Error("prime marks");
function hull(m){
 const H=[];
 for(let x=0;x<=m;x++)for(let t=m-x;t>=0;t--)if(R[t][x]>=2){
  if(H.length&&x<=H.at(-1)[1])H.at(-1)[1]=Math.max(H.at(-1)[1],x+t);
  else H.push([x,x+t]);
 }
 return H;
}
const fail=m=>hull(m).filter(([a,b])=>a===0||a<3*(b-a));
if(fail(28).length||JSON.stringify(fail(29))!=="[[21,29]]")throw Error("first wall crossing");
const fold=(x,m)=>Math.min(x%m,m-x%m);
for(const f of [[3],[7],[3,7],[7,9],[3,5,7],[3,5,7,11],[5,9,13]]){
 const M=f.reduce((x,y)=>x*y);let want=Infinity;
 for(let z=0;z<2**f.length;z++){const A=f.reduce((a,m,i)=>z>>i&1?a*m:a,1);want=Math.min(want,A+M/A)}
 const seen=new Set();let got;
 for(let x=0;x<=M+1;x++){const k=[x%2,...f.map(m=>fold(x,m))].join(",");if(seen.has(k)){got=x;break}seen.add(k)}
 if(got!==want)throw Error("residue");
}
```

**Next target:** derive actual-prime separations for a choice of cuts with bounded gap relative to distance from the left edge. For x≥3t a disjoint hull [a,c] needs c−a≤floor(a/3). The original picture can keep overlap or drop full input triangles; it cannot give a disjoint fixed-wall proof in the stated normalization.
