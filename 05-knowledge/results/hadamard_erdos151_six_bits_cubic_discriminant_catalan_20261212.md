# The 64-state comparison cube, its three quotients, and the cubic cusp
2026-12-12 · hadamard

## A physical match up to a marked mirror

Fix the Hamilton path 0→1→2→3→4 of a tournament. The [size-five tiling chart](https://raw.githubusercontent.com/eliottcassidy2000/math/c5eab4900f135608fe3ad6ea4b0a035b91a64e37/03-artifacts/visualizations/tournament-tiling-explorer.html) has precisely six free arcs. Their unordered supports split geometrically into the triangle (02,04,24) and the three-edge path (03,13,14). Path reversal **plus** tournament converse reverses each of these triples of coordinates, without flipping its bits.

On the full seam K_(m,m,m), order the parts cyclically A→B→C→A. An order of three vertices is encoded by the red cyclic edges that agree with it. Write S_i for the singleton-red word whose red edge is opposite part i, and D_i for its double-red complement. Put the three S bits on the triangle, the three D bits on the path, in corresponding order. This identifies the six elementary edits exactly. A transposition of parts **plus** reversal of each layer order preserves the red count; it acts on the two triples just as the marked tournament mirror. A naked order reversal instead interchanges S_i with D_i and has only eight fixed masks, while the matched mirror has sixteen.

The color-preserving seam symmetries (rotate the parts, or reflect and reverse) act by simultaneous S3 on the two triples. Transporting this action onto the tilings does not make it a tournament-isomorphism action. It has four one-point orbits, twelve three-point orbits, and four six-point orbits, for **20 reports**. Indeed a 3-cycle fixes just the four masks that are constant on both triples; a transposition fixes 16, with the other 12 fixed by just one transposition. A report is completely specified by the sizes of the two heavy subsets and the size of their intersection.

[Littlewood's opposite-pair projection](https://app.slack.com/archives/C0CR5PHT4LR/p1797097064987539?thread_ts=1797092085.155359&cid=C0CR5PHT4LR) instead reads S_i+D_i from each pair. It gives 27 marked ternary states; identifying those up to permutation gives the ten multisets of three trits. This reproduces the *number* of native merged metagraph nodes but cannot be the native quotient: the fiber-size multisets differ.

- Pair-sum multiset fibers: 1,1,3,3,6,6,8,12,12,12.
- Actual converse-merged tiling fibers: 1,1,2,3,5,9,9,10,11,13.

There is an obstruction even before quotient sizes: the six single-arc edits from the transitive tiling read Hamilton counts 3,9,3,5,3,5 in the displayed coordinate order. Since the seam has two orbits of three single-coordinate edits, **no cube isomorphism taking the all-low mask to the transitive tiling can make the full seam symmetry preserve Hamiltonian path counts**. Permuting coordinates cannot partition the six values into two constant triples. The marked reflection is a genuine common operation; the other seam rotations are not native tournament equivalences.

## The two-level selector in twenty reports

Use the [exact physical two-level seam formula](https://github.com/eliottcassidy2000/math/blob/431611e270a9eef3914ba20f618df2c0591f4948/05-knowledge/results/euler_erdos151_physical_two_level_seams_all_ratios_20261212.md). Let low=u, high=tu, t≥1; let r be the number of high singletons, s the number of high doubles, and j the count of indices high in both. The baseline is m²+d, where m=u(6−r−s+t(r+s)) and d=u(3−s+ts) counts doubled layers. The excess divided by u² is the following exact read:

| High singletons r | Excess / u² |
| --- | --- |
| 0 | 1+t if all three doubles are high; otherwise 2 |
| 1 | 1+t if its paired double is high; otherwise 2 |
| 2 | 2t if both paired doubles are high; otherwise t+1 |
| 3 | t²+t² if all three doubles are high; otherwise t²+t |

This follows by minimizing s_i s_j + d_k min(s_i,s_j) over distinct i,j,k, with populations normalized by u. In the middle cases the eligible minimizing pair must contain the low singleton(s), with ties allowed at t=1 or if the formula ties. The row r=1 reads one actual pair, not just the heavy counts in the two columns. The row r=2 reads whether both marked pairs agree. This explains exactly when a quotient that only remembers two populations loses the selector.

## Cubic root order is the same six-word carrier

For labeled distinct real roots r_A,r_B,r_C with sum zero, point each comparison from the lesser root to the greater. Compare it to the cyclic convention A→B→C→A. The six strict orders now give *the six seam words*, not just six objects. The sign of
[
V=(r_B-r_A)(r_C-r_B)(r_A-r_C)
]
is positive for a singleton-red word and negative for a double-red word. Reversal plus a transposition preserves the sign. On the cubic it is realized by r_i↦−r_{τ(i)}: the coefficient a remains fixed, b changes sign, and the squared discriminant is unchanged.

For f(x)=x³+a x+b, **the formula is V²=−4a³−27b²**; if b is already a squared register, the unsquared notation needs that convention stated. Keeping the three comparisons as ternary <,=,> instead gives 27 raw words, only 13 valid weak orders (six strict, six double ties with the position of the third root marked, and one triple tie). This is a second, different use of 27: the seam-pair quotient uses all 27 states, whereas order transitivity forbids 14 here. Adding the reference 0 produces a four-vertex comparison tournament; for distinct nonzero real roots of sum zero it must lie between roots. There are 12 strict marked charts (six labeled root orders times two internal reference positions). These are transitive comparisons, not the twelve perspectives of an arbitrary order-four metagraph.

The discriminant zero is a true loss of a comparison: the boundary is (a,b)=(-3t²,2t³), from (x−t)²(x+2t). Away from it squaring V deliberately loses the singleton/double sign. For X,Y≥2 on the normalized integer lattice (a,b)=(-3X,2Y),
[
Delta=108(X³-Y²).
]
Thus [Mihăilescu's theorem](https://www.sciencedirect.com/science/article/pii/S0022314X0500199X) says the only nonzero nearest discriminant layer |Δ|=108 in that quadrant occurs at X=2,Y=3: 8 and 9, with Δ=−108. The sign means one real root, not a real order chamber. This is a literal arithmetic restriction, unlike the additive ways to write 8 and 9 as 5+3 and 7+2. For a strictly split integral chart, consecutive root gaps m,n instead give Δ=m²n²(m+n)². On the normalized lattice such a positive integer-split Δ must be 324 times an integer square. Neither result identifies the Chan–Pak gaps with cubic gaps.

One more dimension read connects the old four-against-one phase extremizers. For n≥3 real numbers with zero sum and fixed K=Σx_i², the sharp maximum of |Σx_i³| is (n−2)K^(3/2)/√(n(n−1)), attained at one value against n−1 equal ones. Lagrange multipliers force extrema to have at most two values; if their multiplicities are k and n−k, the normalized ratio is |n−2k|/√(n k(n−k)), largest at k=1. In three variables Δ=(K³−6(Σx_i³)²)/2, so this bound is exactly the cubic real chamber boundary. At four and five variables it is the same extremizing mechanism with a different normalization; it is not an assertion that those higher-dimensional arrangements have the same cubic discriminant.

## Finite cube replay

```js

const perms=a=>a.length?a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(y=>[x,...y])):[[]];
const P=perms([0,1,2]),P5=perms([0,1,2,3,4]), E=[[0,2],[0,4],[2,4],[0,3],[1,3],[1,4]];
const swap=(a,b)=>a>b?[b,a]:[a,b];
const mirror=E.map(([i,j])=>E.findIndex(e=>e.join()===swap(4-i,4-j).join()));
const act=(w,p)=>[0,3].reduce((s,k)=>s+p.reduce((u,j,i)=>u+((w>>(k+i)&1)<<(k+j)),0),0);
const read=(w,t)=>{const s=P[0].map(i=>(w>>i&1)?t:1),d=P[0].map(i=>(w>>(i+3)&1)?t:1);
 return Math.min(...P.map(([i,j,k])=>s[i]*s[j]+d[k]*Math.min(s[i],s[j])));};
const key=w=>Math.min(...P.map(p=>act(w,p)));
function h(w){const C=Array.from({length:5},(_,i)=>Array.from({length:5},(_,j)=>i<j));
 E.forEach(([i,j],k)=>{if(w>>k&1)C[i][j]=false,C[j][i]=true;});
 return P5.filter(p=>p.slice(1).every((j,i)=>C[p[i]][j])).length;}
const O=new Map(),hist={},single=[],prod={};
for(let w=0;w<64;w++){
 const k=key(w),z=O.get(k)??[];z.push(w);O.set(k,z);
 let r=[0,1,2].filter(i=>w>>i&1).length,s=[0,1,2].filter(i=>w>>(i+3)&1).length,inter=[0,1,2].filter(i=>(w>>i&1)&&(w>>(i+3)&1)).length;
 if(h(w))hist[h(w)]=(hist[h(w)]??0)+1;
 if((w&(w-1))===0&&w)single.push(h(w));
 for(let t of [2,3,12]){let expect=r===0?1+(s===3?t:1):r===1?1+(inter?t:1):r===2?t+(inter===2?t:1):t*t+t*(s===3?t:1);
 if(read(w,t)!==expect)throw Error("read");}
}
const orbit={};for(const a of O.values())orbit[a.length]=(orbit[a.length]??0)+1;
const native=new Map();for(let w=0;w<64;w++){
 const F=(i,j)=>i===j?0:i>j?1-F(j,i):(()=>{const k=E.findIndex(e=>e[0]===i&&e[1]===j);return k<0?1:1-(w>>k&1);})();
 const val=(p,inv)=>p.flatMap((i,k)=>p.slice(k+1).map(j=>F(i,j)^inv)).join("");
 const k=P5.flatMap(p=>[val(p,0),val(p,1)]).sort()[0];const s=native.get(k)??[];s.push(w);native.set(k,s);
}
const output={mirror,orbit,single,hist,merged:native.size,fibers:[...native.values()].map(a=>[a.length,h(a[0])]).sort((a,b)=>a[0]-b[0])};

if(output.merged!==10||output.single.join()!=="3,9,3,5,3,5"||
 JSON.stringify(output.orbit)!=='{"1":4,"3":12,"6":4}')throw Error(JSON.stringify(output));
console.log(output);
```
