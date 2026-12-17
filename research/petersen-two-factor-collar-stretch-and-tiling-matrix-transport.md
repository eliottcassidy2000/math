# Why 4/3 does not compound: two-factor collars and the matrix port

This extends [the exact Petersen linear-stretch theorem](https://github.com/eliottcassidy2000/math/blob/a6fc5ffa20070a183f808d0415a5d180eeb03f79/research/golden-geodesic-petersen-linear-stretch-all-depths.md). The concrete archive links are the [degree-two/degree-three Moore comparison](https://github.com/eliottcassidy2000/math/blob/03db1e13c989ecfd7bdc1d08cce2ff34affd6b63/research/moore-platonic-3-to-5-and-marked-pythagorean-ports.md), the [endpoint-sensitive half-step collars](https://github.com/eliottcassidy2000/math/blob/03db1e13c989ecfd7bdc1d08cce2ff34affd6b63/01-canon/theorems/THM-2825-nearest-half-step-common-right-collar-and-semantic-parity-boundary.md), and the [two-tiling matrix product convention](https://github.com/eliottcassidy2000/math/blob/03db1e13c989ecfd7bdc1d08cce2ff34affd6b63/05-knowledge/results/quarter_traces_matrix_tiling_transport_20261209/SQUARE_AND_PRODUCT.md). The [shared middle-port frame](https://github.com/eliottcassidy2000/math/blob/03db1e13c989ecfd7bdc1d08cce2ff34affd6b63/05-knowledge/results/ramanujan_two_tiling_matrix_product_intrinsic_tournament_frame_20261212.md) explains why intermediate names matter. This is about the recursive coarse register, not the spherical write distance or the exponent of matrix multiplication.

## A two-factor identity replaces the 63-word upper-bound test

Let a cubic graph have a perfect matching M. Orient each cycle of the complementary 2-factor independently. At every vertex use the forward rim edge as the **excluded port** marking the charged pattern at round 1; from round 2 onward, use the matching edge as the excluded port on the persistent rank-two register, expressed in the original three-pattern coordinates.

For any even bridge word x, its edges on the oriented rims are whole rims and disjoint proper paths. At the two ends of a proper path the selected bridges use the matching edge and one rim edge. Exactly *one* of these two ends has the forward rim edge excluded. Internal path vertices and whole-rim vertices exclude the matching edge. Consequently, with C_1 and C_2 the charges of the two marked lists,
```
C_1(x) = number of proper rim paths,
C_2(x) = number of vertices using two rim edges,
2 C_1(x) + C_2(x) = |x|.
```
This holds for every cubic graph with a marked perfect matching. It does not require girth five, diameter two, or a Moore bound. Zero C_2 means the bridge word is matching/rim alternating; those are the tight words for this schedule.

## Different collar spacings still do not compound

At stage i, let successive ports on each local ring be separated by `ell_i≥1` edges (uniform within the stage, the same spacing at degree two and three). A shortest lift scales total weight by a_i=1+ell_i. The rank-two charged choice adds ell_i edges. The old calculation of one persistent rank-two port is unchanged: extra spacers have degree two, the other cubic ports receive at most one bit, and every one-bit state can take its shortest linear route.

Define A_r=∏_(i≤r) a_i. For the two lists above the relative stretch is
```
1 + ((1−1/a_1) C_1(x) + (1/a_1−1/A_r) C_2(x)) / |x|.
```
Indeed the normalized contribution at level i is ell_i/A_i = 1/A_(i−1)−1/A_i. If ell_1≥2, a_1≥3, and substitution of 2C_1+C_2=|x| bounds this by **1+ell_1/[2(1+ell_1)]**, independently of every later spacing. So 4/3 for ell_1=2 still holds for arbitrarily wider and narrower later collars. For Petersen the bound is sharp at every depth even among nonlocal linear rules: projection to the first level cannot improve stretch, and a full ring mistakenly lit on an inactive pentagon costs 3ell_1, larger than its allowable 5ell_1/2 excess. The first-round locality argument and exact half-charge minimax from the cited Petersen proof thus apply unchanged.

On the degree-two Moore cycle C5 there is no rank-two port: each local even state is one bit and its two routes have equal length. Choosing one path linearly gives stretch **1** at every depth (the raw write still grows by A_r). The sharp contrast is between a one-bit port and a two-bit port with three named nonzero patterns. Petersen's particular lower bound uses its global pentagons; the upper construction does not. Nothing here extrapolates to degree 57.

## Petersen's second list is forced, not just sufficient

The published first-round census gives 24 optimal lists. They are exactly the six perfect matchings with the two complementary pentagons independently oriented (four choices), by the identity above, their distinct forward-edge lists, and the census. Fix such a matching. Delete both endpoints of any one matching edge; on each remaining rim path of four vertices there is a unique matching of its rim edges. Together with the four surviving original matching edges, this gives one alternating 8-cycle: splitting would require a 4-cycle, absent in Petersen. All five such 8-cycles are tight.

At every vertex, the five cycles sample the two mixed matching/rim patterns twice each and omit the vertex once. This follows by sliding the deleted rim position around its five-cycle: in the induced path matching, either adjacent rim edge occurs twice. The very first round uses the entire 4/3 allowance on each of these five words. Any later extra charge on any of them breaks 4/3, no matter how small the later normalized contribution. Thus at any later rank-two port, **a port-local linear section must charge precisely the unsampled pattern**, the one excluding the matching edge. Degree-two equal-length choices remain free. In particular repeating the first list rather than keeping the marked two-phase state has optimal stationary stretch `1+(1−3^(−r))/2` in equal spacing two, already 13/9 at depth two. This follows by minimizing max C_1/|x|=1/2 in the first-round census. This rigidity is for port-local choices on the surviving rank-two channels, not a uniqueness claim about every nonlocal section.

## What matrix multiplication and the tiling pair keep

There are two distinct compositions.

**Binary port transport.** Choosing bases for a persistent port gives a 2×2 invertible matrix over F₂, permuting the three named nonzero directions. Composition is ordinary matrix multiplication through the identical marked middle basis. The two-tile convention records the off-diagonal entries in its two ordered tilings and the diagonal as two additional marks. Even if both tile endpoints and the rank are preserved, the local charge need not be: matrices `[[0,1],[1,0]]` and `[[1,1],[1,0]]` have the same off-diagonal tilings and both have rank two. They send e₁ to e₂ and e₁+e₂ respectively. A charge at e₂ distinguishes them; multiplying by the projection onto the first coordinate distinguishes the two images again. This is a literal small tiling/matrix test of the named carrier, not a numerical analogy to multiplication complexity.

**Integer collar cost.** After fixing the input pattern, level i updates the affine weight state by the triangular matrix `[[1,0],[ell_i C_i(x),1+ell_i]]` on (1,weight). It is its product's lower-left entry, not a product of scalar worst-case stretches, that records the additive charges. Normalizing the product produces the telescoping weights above. The archive collars have the same methodological distinction (a quotient can retain a symbol but lose the next metric response); their constants and nonlinear fold rules are different.

## Exact replay
```js
const verify=()=>{
const V=[];for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)V.push((1<<a)|(1<<b));
const E=[],I=V.map(()=>[]);for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(!(V[i]&V[j])){I[i].push(E.length);I[j].push(E.length);E.push([i,j]);}
const wt=x=>{let n=0;for(;x;x&=x-1)n++;return n;};const X=[];
for(let x=1;x<1<<15;x++){let a=I.map(L=>L.reduce((s,e,j)=>s|(x>>e&1)<<j,0));if(a.some(t=>wt(t)%2))continue;X.push([x,wt(x),a.map(z=>z?Math.log2(7^z):-1)]);}
function load(d){return V.map(()=>{const i=d%3;d=(d-i)/3;return i})}
const C=(a,h)=>a.reduce((s,t,j)=>s+(t===h[j]),0);
const R=[];for(let n=0;n<3**10;n++){const h=load(n);let score=X.map(([x,w,a])=>w-2*C(a,h));if(Math.min(...score)>=0)R.push({h,tight:X.filter((x,i)=>!score[i])});}
const thick=R.map(({h,tight})=>{const allowed=h.map((_,i)=>[0,1,2].filter(z=>tight.every(([,w,a])=>a[i]!==z)));let pass=[];function go(a){if(a.length===10){pass.push(a);return}for(let z of allowed[a.length])go([...a,z]);}go([]);
const good=pass.filter(g=>X.every(([,w,a])=>2*C(a,h)+C(a,g)<=w));
return {h,tight:tight.map(([x,w])=>[x,w]),allowed,pass:pass.length,good:good.length,goodExample:good[0],other:pass.find(g=>!good.includes(g))};});
return {n:R.length,first:thick[0],summary:[...new Set(thick.map(x=>JSON.stringify([x.tight.length,x.allowed.map(a=>a.length).sort(),x.good,x.pass])))]};
};
const r=verify();
if(r.n!==24||r.first.tight.length!==5||r.first.good!==1||r.first.pass!==1||
   r.summary.length!==1||r.summary[0]!=="[5,[1,1,1,1,1,1,1,1,1,1],1,1]")
   throw Error('named-schedule census');
console.log(r);
```
