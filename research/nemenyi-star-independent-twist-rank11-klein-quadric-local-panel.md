# The independent-twist rank-12 star has a Klein quadric of rank-11 escapes

2026-12-22. Starting from [the exact unique top-space census](https://github.com/eliottcassidy2000/math/blob/2c8619875bbcb03d8f9b5ca9d19ac9bfb5b4e18b/research/heraclitus-erdos-star-independent-twist-unique-rank12-projection.md), retain the original 34 coordinates, ten shear forms and Weil form, and R=S^perp of dimension25. Write W for the unique admissible 12-space. The following is an exact local census, not a global rank-11 census.

**There are exactly 140 admissible 11-spaces V outside W with dim(V∩W)=10.** The 35 external quotient directions are the points of the Klein quadric Q+(5,2), equivalently the 35 lines of PG(3,2). Each has four distinct lifts. Their attachment to the 4095 hyperplanes of W is highly concentrated: exactly 15 of these hyperplanes see any of the external spaces, each seeing 28. Every external V has dim(V∩S)=5, compared with 6 or 7 for the contained hyperplanes.

## Quotient calculation and completeness

Choose a complement Q to W in R by greedily retaining independent vectors from the source's ordered UT basis. The quotient coordinates are binary masks in 13 bits. For each nonzero x in Q define J_x: W -> F2^22 by the two directional readings (F(x,w),F(w,x)), with F valued in F2^11. Denote its rank r_x and kernel H_x. If V has dimension11, intersection H=V∩W of dimension10, then V=H+<x+w> and H⊂H_x. Conversely this is joint-null iff F(x+w,x+w)=0, since F vanishes identically on W×W. Thus only r_x≤2 can contribute.

Complete census over 8191 x:
- rank 2: 35
- rank 4: 40
- rank 5: 186
- rank 6: 702
- rank 7: 1524
- rank 8: 1984
- rank 9: 1464
- rank 10: 1680
- rank 11: 576

Each of the 35 rank-two x has F(x+w,x+w)=0 for all 4096 choices of w, so H=H_x and there are |W/H|=4 lifts. No rank0 or rank1 nonzero direction. Different x and different cosets of H produce different V. Complement basis (decimal 34-bit masks): 5570035714, 9797894152, 9672065056, 12952010816, 11752439936, 14227080192, 15099496448, 12348035072, 16047415296, 11945394176, 13967065088, 276955136, 15980822528.

## A structural, not numerological, 35

Use the following four functionals on the ordered W basis, as 12-bit masks: B=(32,128,384,3584). Map the six basis wedges (01,02,03,12,13,23) to 13-bit quotient masks (4416,1792,128,64,32,3200). These six masks are independent. For all 63 nonzero sums of the six, the row space of J_x is precisely the image of the alternating 4x4 matrix of the corresponding wedge, using B to read the four coordinates: direct replay confirms this even for rank4. There are 35 rank2, 28 rank4 in this six-space; outside it no rank2. Consequently the external directions are exactly the nonzero decomposable wedges, satisfying p01 p23 + p02 p13 + p03 p12=0. This is the Klein quadric, not merely a matching number.

Each rank-two image is a distinct 2-plane L in the 4-functional space B. The attachment H_x is its annihilator in W. Hyperplanes U⊂W adjacent to V in the rank11 Grassmann graph (intersection dimension10) correspond to nonzero functionals in L, three per line. In PG(3,2) each point lies on seven lines, yielding 15 active hyperplanes with 7×4=28 neighbors outside W. Other 4080 have none. Two external spaces over the same line meet in H_x (dimension10); over distinct lines their intersection is H_x∩H_y because their quotient lines differ. Meeting lines yield dimension9, skew lines dimension8. Each external bundle therefore forms K4, and its rank11 one-step neighborhood is exactly its three bundle-mates and three active W hyperplanes within this local panel. The direction graph is the line-intersection graph of PG(3,2): 18 meeting directions, 16 skew. This yields first exact incidence refinement of the top-space neighborhood; global rank11 may have additional neighbors.

A direct calculation of the intersection with S shows each H_x meets S in dimension5 and adding any of its four lifts leaves it dimension5. Hence the external family lies in a socle stratum absent from the top-space downset. The [canonical continuation law](https://github.com/eliottcassidy2000/math/blob/1733e9401a644a4fd84906d5e3d0072d4fa3ff/research/shannon-polarized-rational-kernel-canonical-completion-all-rungs.md) gives 140 Lag(6)·2^66 = 50853135512175101255614464000 new marked first-two rational chains, disjoint from the 4095 contained rank11 projections. Total in this panel = 1538307349243296812982337536000; each chain has rational completion, not necessarily a Jacobian. This is not the total chain count.

## Three earlier mechanisms

- [March 14 Segre–Veronese tournament projective session S71n](https://github.com/eliottcassidy2000/math/commit/4f0f036f836a94f5594a7260ed8c157c2b1ed858) explicitly proposed viewing marked two-flats via Plücker relations. Here the 35 incidence planes really do satisfy the characteristic-two Plücker equation in a six-dimensional quotient, not an analogy.
- [March 14 S89b Paley seven-cycle design](https://github.com/eliottcassidy2000/math/commit/93bc4e28126504e70c6f9ca4f5d069708016446b) partitions 14 named three-cycles into two seven-block Fano systems. In this panel the seven lines through a fixed point are the Fano plane of tangent directions, and the three incident hyperplanes of each line give the same seven-point incidence mechanism one dimension higher; the directed Paley arcs are not identified with quotient directions.
- [July 1 merged metagraph blue/black fiber handshake S75](https://github.com/eliottcassidy2000/math/commit/de86e4ea54d9bd8c4d7d641f97090709cf0729d6) keeps literal edges and separates an interface stratum from internal vertices. Here the 15 active hyperplanes are a literal interface distinguished by 28 edges each, with total 420 boundary edges equal to 140×3. The 4080 other hyperplanes are isolated from the exterior, not from each other. This is an exact analogue of fiber accounting, not an isomorphism of the tournaments.

## Replay

The following JS body (run in a function) returns the complete rank census and all rank-two directions, and reproduces the directional diagonal tests:
```js

const RT={"blocks":[{"mask":3,"deck":1,"d":2,"B":[[0,0],[1,12]],"M":[[1,12],[0,0]]},{"mask":5,"deck":1,"d":2,"B":[[0,0],[1,20]],"M":[[1,20],[0,0]]},{"mask":6,"deck":1,"d":2,"B":[[0,0],[1,36]],"M":[[1,36],[0,0]]},{"mask":7,"deck":0,"d":2,"B":[[24,13],[12,41]],"M":[[12,41],[24,13]]},{"mask":7,"deck":1,"d":2,"B":[[48,36],[37,41]],"M":[[37,41],[48,36]]},{"mask":9,"deck":1,"d":2,"B":[[3,0],[1,4]],"M":[[1,4],[3,0]]},{"mask":10,"deck":1,"d":2,"B":[[3,0],[1,4]],"M":[[1,4],[3,0]]},{"mask":11,"deck":0,"d":2,"B":[[8,13],[12,9]],"M":[[12,9],[8,13]]},{"mask":11,"deck":1,"d":2,"B":[[0,4],[5,10]],"M":[[5,10],[0,4]]},{"mask":12,"deck":1,"d":2,"B":[[3,0],[1,4]],"M":[[1,4],[3,0]]},{"mask":13,"deck":0,"d":2,"B":[[16,21],[20,17]],"M":[[20,17],[16,21]]},{"mask":13,"deck":1,"d":2,"B":[[0,4],[5,18]],"M":[[5,18],[0,4]]},{"mask":14,"deck":0,"d":2,"B":[[32,37],[36,33]],"M":[[36,33],[32,37]]},{"mask":14,"deck":1,"d":2,"B":[[0,4],[5,34]],"M":[[5,34],[0,4]]},{"mask":15,"deck":0,"d":2,"B":[[24,9],[8,41]],"M":[[8,41],[24,9]]},{"mask":15,"deck":1,"d":4,"B":[[3,0,0,0],[1,28,13,21],[1,12,45,37],[1,20,36,52]],"M":[[1,4,4,4],[3,24,9,17],[3,8,41,33],[3,16,32,48]]}]},ST=["3234008847","5570179634","9807069480","15104288768","7247872449","11281629828","14237729792","13270778704","12516020224","8553496576"].map(BigInt),UT=["7247757313","5570035714","11274289156","9797894152","13153337360","9672065056","12952010816","11752439936","142606592","478151168","14227080192","15099496448","12348035072","16047415296","11945394176","13967065088","947978240","276955136","8321761280","15980822528","7718567936","14237564928","1019215872","8539602944","12515803136"].map(BigInt);
const W=[21,449,644,114689,7340036,10915845,117440517,168199173,1074009088,2469980165,4885899268,9449302017].map(BigInt);
let off=[],n=0;for(let b of RT.blocks){off.push(n);n+=b.d}
function F(x,y){let t=0;for(let i=0;i<RT.blocks.length;i++){let b=RT.blocks[i],d=b.d,a=Number(x>>BigInt(off[i])&((1n<<BigInt(d))-1n)),c=Number(y>>BigInt(off[i])&((1n<<BigInt(d))-1n));for(let j=0;j<d;j++)for(let k=0;k<d;k++)if((a>>j&1)&&(c>>k&1))t^=b.B[j][k]^(j===k?0:((b.mask<<6)|1024))}return t}
function add(P,x){while(x){let j=x.toString(2).length;if(P.has(j))x^=P.get(j);else{P.set(j,x);return true}}return false}
let P=new Map();for(let w of W)add(P,w);let Q=[];for(let u of UT)if(add(P,u))Q.push(u);
let hist={},detail={},records=[];function rank(A){let p=new Int32Array(12),r=0;for(let x of A){while(x){let j=31-Math.clz32(x);if(p[j])x^=p[j];else{p[j]=x;r++;break}}}return r}
let L=Q.map(x=>W.map(w=>F(x,w))),R=Q.map(x=>W.map(w=>F(w,x)));
for(let i=1;i<(1<<Q.length);i++){let x=0n,l=Array(12).fill(0),r=Array(12).fill(0);for(let j=0;j<Q.length;j++)if(i>>j&1){x^=Q[j];for(let k=0;k<12;k++){l[k]^=L[j][k];r[k]^=R[j][k]}}
let rows=[];for(let k=0;k<11;k++){rows.push(l.reduce((a,v,j)=>a|((v>>k&1)<<j),0),r.reduce((a,v,j)=>a|((v>>k&1)<<j),0))}
let d=rank(rows);hist[d]=(hist[d]??0)+1;if(d<=2){let diag=F(x,x),sol=0;for(let j=0;j<4096;j++){let v=diag;for(let k=0;k<12;k++)if(j>>k&1)v^=l[k]^r[k];if(v===0)sol++}let key=d+":"+sol;detail[key]=(detail[key]??0)+1;records.push({i,x:String(x),d,sol,rows})}}
return {dim:Q.length,rank:P.size,Q:Q.map(String),hist,detail,records};
```

For the Klein map verification, combine the six explicit quotient masks and calculate the row space of J_x as above. Form the alternating four-by-four matrix with upper-triangle entries from the corresponding six-bit mask, replace each row by its linear combination of B, and row-reduce the two lists; they agree for all 63. For socle checks use binary elimination on the original ST vectors, the ten-dimensional nullspace of each J_x and one representative for each of its four syndrome classes. The new spaces are distinct without canonical enumeration of the ambient Grassmannian.

Next: classify rank11 with intersection dimension9 or lower; the local quotient argument ceases to be a single-direction test, but the Klein six-space suggests a new barrier using projected rank-two planes.

## Optimal uniform reversible walk on the local rank-11 panel

The independently obtained [Klein neighbor census](https://github.com/eliottcassidy2000/math/blob/49d7cdc5192c07cfd79a4c2c42e58574055f3834/research/gauss-star-twisted-top-klein-quadric-rank-eleven-neighbors.md) agrees with the counts above. The new payoff of the incidence dictionary is an exact fastest-walk result, parallel to [the dual-polar petal bottleneck](https://github.com/eliottcassidy2000/math/blob/1ddf321bf3a4cb3a5fc16ca1fad655fb116a8299/research/riemann-star-dual-polar-petal-exact-spectral-gap-and-uniform-optimum.md), but on this different graph.

Partition the 4235 vertices into inactive clique B (4080), active clique A (15), exterior C (140, 35 K4 bundles). The 4095 A+B vertices form a clique. Each C vertex attaches to precisely the 3 points of its line in A; each A vertex attaches to 28 C vertices. C has no edges to B and no edges between bundles. For uniform stationary distribution, reversible stochastic P supported on these edges and self-loops, the optimal **absolute spectral gap is exactly 847/31308 = 0.027053788169158…**. This is on the local panel, not the full as-yet-unknown rank11 graph.

Proof of upper bound: set f=0 on B, 1 on A, 2 on C and subtract its mean μ=295/4235. Its sum of squared deviations is D=575−295²/4235=2348100/4235. Each varying edge has squared jump 1 and must touch A. Therefore the unnormalized energy sum over unordered edges is at most Σ_{a∈A}1=15 for every feasible P. Rayleigh quotient gives gap≤15/D=847/31308=g. The absolute gap cannot be larger.

Attainment: put x=545/31308 on every A-C edge, z=59/469620 on every A-B edge. Put zero on A-A and A self-loops; 28x+4080z=1. On B×B, including self-loops, put (1−15z)/4080, on each C bundle's K4 including self-loops put (1−3x)/4. This symmetric nonnegative stochastic matrix makes f−μ a (1−g)-eigenvector by the equations 4080z=g μ·4080/15 and 3x=g(2−μ). The remaining eigenvalues are as follows.

- On the 3-dimensional constant-on-shores quotient: 1, 1−g, −g (direct trace, 15z+3x=2g).
- B zero-sum and within-bundle zero-sum: 0, multiplicity 4079+105.
- Line-constant C vectors annihilated by the point-line incidence N: 1−3x, multiplicity20. Indeed NN^T=6I+J (seven lines through a point, one through two distinct points).
- For the 14 nonconstant point modes, each gives two eigenvalues solving λ²−(1−3x)λ−24x²=0. The positive root ≈0.95538918, negative root ≈−0.00761225. Both have magnitude <1−g. One exact check: substitution of 1−g into the polynomial gives positive numerator 16540395406633152 with denominator 31308^4, and 24x²< (1−g)^2. Also 0≤1−3x<1−g.

The multiplicities total 3+4184+20+28=4235. Hence the upper bound is attained and the sole slow mode is precisely the three-shore potential. The marked boundary budget is sharper than the rank or number-of-projections count alone: the 15-dimensional interface vertex count (not a vector-space dimension) is what caps the flow, despite there being 140 distinct exterior projections.
