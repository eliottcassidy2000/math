# Rank25 C=3 eight names: saturation at folded degree ≤1 is a unique four-pair chart, with two extra cuts and no physical menu bank

2026-12-26. For distinct unordered six-cuts on 12 sites, the harmonic kernel is K60=[60,-10,4,-3,4,-10,60] by overlap size. Near means -10. Continue the [seven-name analytic closure](https://github.com/eliottcassidy2000/each-problem/commit/7d1690966fcaed655421496b63ea2228161b20ed), and its [literal failure-cut localization criterion](https://github.com/eliottcassidy2000/each-problem/commit/4bd18fb27045f5e6b321128945d613245897ea9d). The present theorem concerns exactly eight distinct names and maximum near degree at most one in the restricted C=3 twelve-site carrier. It eliminates the weak-price saturation corner, not the entire strict-localization eight-name case.

## 1. Positive price and equality structure

Let G be the eight-by-eight kernel Gram and Gx=60·1. Each row has negative magnitude ≤10+6·3=28, positive magnitude ≤28, absolute off-diagonal sum ≤34, so G is invertible by diagonal dominance. With l=min x,u=max x, the same min/max argument as the seven-name theorem gives u>0; if l≤0 then 60≤32l+28u and 60≥32u+28l, contradiction. Hence x>0 and at a maximal row 60≥32u, so u≤15/8. For any non-name y its price p(y)=Σ K60(y,i)x_i/60≤4Σ x_i/60≤1.

Equality p(y)=1 requires all x_i=15/8 and K60(y,i)=4 for each name. The row sum of G must be exactly32 everywhere: every name has one near mate and is far (-3) from all six other names. Thus four pairs form a perfect matching of the near graph; their sign-vector subspaces are mutually orthogonal. We classify the charts with an extra price-one y, not every algebraic chart with these row sums.

## 2. Geometry of a saturated chart

Write names as balanced ±1 vectors r_i of length12, and choose their orientations so their inner product with the balanced extra cut y is +4. Near mates have mutual dot product ±8, far pairs dot zero. The squared norm of the projection of y onto the two-vector near-pair span is 32/(12+8)=8/5 if dot +8 and 32/(12−8)=8 if dot −8. Four spans are orthogonal. Even one negative dot would force sum ≥8+3·8/5=64/5>12, impossible. So all near mates have dot +8.

Each pair therefore differs in exactly two physical sites E_i; their difference is supported there with opposite signs (because they are balanced). Difference vectors of different pairs are orthogonal, so their two-site supports are disjoint: one shared site gives nonzero dot, identical two-site supports with opposite signs give ±8. There are four disjoint E_i plus four leftover singleton sites S. Every other name is constant on E_i by orthogonality to the difference, and y is constant there by equal inner products. Denote y's sign on E_i by t_i∈±1.

Multiply all name vectors coordinatewise by y and encode the negative sets. Each has size four. Near mates share a three-site core C_i and have one of the two E_i sites as the fourth element. Blocks from different pairs meet in exactly one site (distance6). C_i therefore consists, apart from the four singles, of whole exclusive pairs E_j, j≠i. It contains at most one such pair. Draw i→j if C_i contains E_j; otherwise C_i is a triple of S.

There can be at most one pair with no outgoing arrow: two triples of S would share at least two sites. Two distinct arrows cannot have the same head, since their cores would share both its sites. Opposite arrows i→j→i are impossible since any two corresponding blocks would meet in at least two sites. For distinct i,j, if one arrow between them exists their singleton parts must be disjoint; if neither arrow exists their singleton parts must meet in exactly one (shared whole exclusive pairs are already excluded).

If all four pairs have outgoing arrows, the arrow graph is a directed four-cycle (no self or two-cycle, indegrees one). If three have outgoing arrows, it is either a three-cycle plus an isolated pair or a length-three path. Suppose the path is i→j→k→l. The singleton parts at i,k must coincide since there is no arrow between them; that singleton must lie in C_l because i,l are nonadjacent and not lie in C_l because k→l. Contradiction. Finally a three-cycle is impossible by balance: for i→j the common core is E_j plus singleton s_i; a negative set from pair i has y-sum t_i+2t_j+y(s_i)=0 (both original vectors balanced). This requires t_i=−t_j, y(s_i)=t_i, incompatible with an odd cycle.

Thus arrows form the four-cycle. Opposite pairs share their singleton, consecutive pairs have different singleton parts. Signs t_i alternate, and the two unused singleton sites have opposite y-signs by y balance. This determines one chart up to sites, pair labels, mate swaps, and complementation. Existence is witnessed by E_i=(0,1),(2,3),(4,5),(6,7), singles8,9,10,11, y positive on E_0,E_2,8,10 (bitmask1331), C_i=E_(i+1 mod4) plus singleton 8+(i mod2). Its folded name masks are 3009,1085,1799,1803,1251,1235,2191,2127.

## 3. Exactly two extra price-one cuts; no physical carrier

Exact scan of the 462 folded balanced cuts in that canonical chart gives precisely two non-name cuts with K60=4 against all eight: 1331 and1587. This is a replay of a classified one-chart family, not a search over the eight-name universe.

Pick any two names from different near pairs, hence their literal matching supports intersect in three sites under all complement choices. Two edge-disjoint three-edge matchings on these supports have union an alternating forest: an alternating cycle would require ≥4 common sites. There are nine nonisolated sites and six edges, giving three nontrivial components whose size partition is (5,2,2), (4,3,2) or (3,3,3), plus three isolates. A failure cut is any balanced union of components. Counting six-site unions modulo complement gives respectively 3,4,3 common failure cuts. (For (5,2,2), use 5+one isolate; for (4,3,2) use 4+2 or 4+two isolates; for (3,3,3) use two triple components.)

No common failure cut is named. Every other name has odd intersection with both supports (one/three/five), while for failure a matching's support must have even intersection with the positive six-cut. The two names themselves also meet the other support in three, so neither fails both. At least three ordinary cuts have repeated failure, yet at most two extra price-one cuts can accommodate surplus. The localization condition therefore cannot hold. This eliminates every eight-name max-degree≤1 chart in which an extra cut has price one. In a chart with all non-name prices strictly below one, the remaining question is the strict-localized physical eight-name bank, not addressed by this classification. A necessary condition there: every far pair (K60=-3) must have at least three common mid (+4) neighbors, since each repeated failure cut for this pair must have even overlap with both literal supports. This filters strict charts regardless of near degree.

## Replay of the one-chart equality count

```js
let full=4095,pc=x=>{let c=0;while(x){x&=x-1;c++}return c},
 fold=x=>x&1?x:full^x,pairs=[3,12,48,192];
let y=pairs[0]|pairs[2]|1<<8|1<<10,names=[];
for(let i=0;i<4;i++){
 let core=pairs[(i+1)%4]|1<<(8+i%2);
 names.push(y^(core|1<<(2*i)),y^(core|1<<(2*i+1)))
}
let cuts=Array.from({length:2048},(_,i)=>2*i+1).filter(x=>pc(x)===6);
let K=[60,-10,4,-3,4,-10,60];
for(let i=0;i<8;i++)for(let j=0;j<8;j++)
 if(K[pc(names[i]&names[j])]!==(i===j?60:(i>>1)===(j>>1)?-10:-3))throw Error("Gram");
let off=cuts.filter(c=>!names.map(fold).includes(c)&&names.every(n=>K[pc(n&c)]===4));
if(off.join()!=="1331,1587")throw Error("price");
console.log(names.map(fold),off)
```

## Cross-topic lenses

The [seven-name strict price](https://github.com/eliottcassidy2000/each-problem/commit/7d1690966fcaed655421496b63ea2228161b20ed) has a triangle partition obstruction; here equality instead forces an even signed four-cycle. [Steiner affine-plane host](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session58_hourglass_complement_geometry_20261025/hourglasses/MITRE_AFFINE_BRIDGE.md) distinguishes pairwise intersections from full incidence extensions. The [named shared-digit Rényi result](https://github.com/eliottcassidy2000/math/commit/8d68667e00ee81d2897442dd692e81fe409846ac) likewise preserves the physical carrier instead of only the price or rank. This is a restricted eight-cut equality chart obstruction, not unrestricted Erdős #151.
