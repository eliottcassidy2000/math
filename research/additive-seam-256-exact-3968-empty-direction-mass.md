# The unrestricted 256-row additive seam has exact minimum 3968

Let f:F₂⁸→(F₂⁸)* be arbitrary, and call xy bad if (f(x)+f(y))(x+y)=0. There are at least **3968** bad unordered pairs, and the three-bit inverse/trace pullback attains this value. This closes the previous 256-row bracket. The proof combines the [128-row exact minimum and rigid masks](additive-seam-128-exact-960-direction-fiber-clique-caps.md), the [gap from 960 to at least 976](https://github.com/eliottcassidy2000/math/blob/75e9fa56a88ba8905382d7ce04968c9f4176ec59/research/additive-seam-128-post-optimum-gap-and-256-floor.md), and [Cauchy's empty-direction and physical-period methods](https://github.com/eliottcassidy2000/math/blob/9fe8953faf958c594d4587bde420f9830d71384f/research/additive_seam_exact_128_sum_free_empty_directions.md). The new step is to majorize empty-direction intersection mass using the actual even directional budgets at the last four totals. It requires no cap classification of the small empty sets.

## Incidence and translation periods

Suppose the total M is below 3968. An optimal 128-half has the rigid eight-fiber mask, and the cross-cost theorem would give 960+2048+960=3968. Thus every affine half has at least H=976 failures. For a nonzero direction d let m_d count its bad pairs, let L=∑_x f(x) be the direction-parity covector, and let E={d≠0:m_d=0}. Then m_d≡L(d) mod2. The total M is even by summing the row contributions on the full space.

For each pair of parallel halves write its combined count as 2H+2a_n for the nonzero normal n. The binary multiset with a_n copies of n has length A=(127M−255·1952)/2; its direction word has weight W_d=∑_(n(d)=1) a_n. Walsh inversion gives
`m_d=M−3904−W_d/32.`
This implies m_d≤M−3904 and every empty d has weight W₀=32(M−3904). Since 3W₀−2A=122976−31M>0 for M≤3966, E is sum-free: the sum of two length-A words of weight W₀ has weight at most 2(A−W₀)<W₀.

For clarity, the physical occupied-direction lower bound from Cauchy's incidence argument is
`2m_d≥4004−M   (m_d>0).`
Indeed choose a bad edge uv in direction d and let D_u,D_v be the bad degrees of its endpoints. The 127 two-planes through uv each contain another bad edge; such an edge either touches an endpoint or is parallel, and each determines its two-plane uniquely. This gives D_u+D_v+m_d≥130. Also the 127 affine hyperplanes avoiding both endpoints each have at least H bad edges. Their total bad count is 32(M−D_u−D_v+m_d): disjoint parallel pairs are counted 64 times, disjoint nonparallel pairs 32 times, and endpoint pairs zero. For the nonparallel count the two edge directions and the displacement from u to the first point of the disjoint edge are independent, since otherwise one endpoint would equal u or v. Consequently M−D_u−D_v+m_d≥ceil(127H/32)=3874. Adding proves the occupied bound.

For each occupied d put r_d=|E∩(E+d)|. Whenever e and e+d are empty, the four comparisons of these two directions on an affine d,e-plane are good, so its two d-comparisons agree by plane parity. Thus the set of endpoints of bad d-pairs, of cardinality 2m_d, is invariant under the span of all e counted by r_d. In particular
`r_d ≤ 2^ν₂(2m_d),    ∑_(d occupied) r_d = |E|(|E|−1).`
The equality counts ordered distinct pairs in E; sum-freeness makes their nonzero differences occupied.

## Zero directional parity

Suppose L=0. If |E|>80, the [Davydov–Tombak binary cap theorem](https://www.mathnet.ru/php/archive.phtml?jrnid=ppi&option_lang=eng&paperid=669&wshow=paper), in [Lev's nonzero-coset form](https://math.haifa.ac.il/seva/Papers/SFF5n.pdf#page=2), places E in an affine nonzero half. All 127 nonzero directions of the parallel linear half are occupied, and in each r_d≥2|E|−128≥34. The period bound forces m_d≥32 on all 127, so M≥4064. We may therefore assume e=|E|≤80 and write q=255−e for the number of occupied directions.

* If M≤3958 then all positive even m_d are at least 24. Thus e≥255−floor(3958/24)=91, impossible.
* If M is 3960 or 3962, all positive even counts lie from 22 through 58. For these values 2^ν₂(2m)≤4+6(m−22). Hence ∑r_d≤6M−128q≤1372, using q≥175. But e≥255−floor(3962/22)=75, so e(e−1)≥5550.
* If M is 3964 or 3966, positive even counts are 20 through 62. Throughout that range 2^ν₂(2m)≤8+5(m−20). Hence e(e−1)≤5M−92q≤19830−92(255−e). Here e≥255−floor(3966/20)=57. The difference of the two sides is at least e²−93e+3630, positive for 57≤e≤80.

All cases contradict either the count or the physical period bound.

## Nonzero directional parity

If L≠0, all 128 odd directions are occupied and E lies in the seven-dimensional kernel of L. Here e≤64 by sum-freeness. If M≤3962 every odd count is at least 21 and every positive even count at least 22, so at most floor((3962−128·21)/22)=57 even directions are occupied, making e≥70.

For M=3964 or 3966, positive odd counts are at least 19 and even counts at least 20. The even total is at most 3966−128·19=1534, so among the 127 nonzero kernel directions e≥51. The empty-pair intersections occur only on even directions. Apply the second linear majorant above to the 127−e occupied even directions. This yields
`e(e−1) ≤ 5·1534−92(127−e). `
But e²−93e+4014>0 for 51≤e≤64, a final contradiction.

The F₈ inverse/trace pullback has eight 32-row fibers and exactly 8·binom(32,2)=3968 failures. Thus the minimum is exact. We do **not** classify every minimizer at 256 rows here. By averaging 256-point affine flats the higher-rank density floor is now 3968/binom(256,2)=31/255.

The finite-field witness, the small-dimensional period caps, and the gap at the previous rank are separate ingredients. Arithmetic support counts alone do not give the physical translation periods used in the final exclusions.

### Exact replay

```js
const assert=b=>{if(!b)throw Error('failed')};
const div=x=>{let a=1;while(x%2===0){x/=2;a*=2;}return a;};
let majors=0,cases=0;
for(let m=20;m<=62;m+=2){assert(div(2*m)<=8+5*(m-20));majors++;}
for(let m=22;m<=58;m+=2){assert(div(2*m)<=4+6*(m-22));majors++;}
for(let e=57;e<=80;e++){assert(e*(e-1)>5*3966-92*(255-e));cases++;}
for(let e=51;e<=64;e++){assert(e*(e-1)>5*1534-92*(127-e));cases++;}
for(let M=3920;M<=3966;M+=2)assert(122976-31*M>0);
assert(Math.ceil(127*976/32)===3874);
assert(255-Math.floor(3958/24)===91&&255-Math.floor(3962/22)===75);
assert(6*3962-128*175===1372&&127-Math.floor((3962-128*21)/22)===70);
assert(127-Math.floor(1534/20)===51);
function mul(x,y){let z=0;while(y){if(y&1)z^=x;y>>=1;x<<=1;if(x&8)x^=11;}return z;}
function tr(x){const w=mul(x,x);return x^w^mul(w,w);}
const inv=Array.from({length:8},(_,x)=>x?Array.from({length:8},(_,y)=>y).find(y=>mul(x,y)===1):0);
let bad=0;for(let a=0;a<256;a++)for(let b=a+1;b<256;b++){
const x=a&7,y=b&7,q=tr(mul(inv[x]^inv[y],x^y));assert(q===Number(x!==y));bad+=1-q;
}
assert(bad===3968);console.log({majors,cases,optimalWitness:bad});
```
