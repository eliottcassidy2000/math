# Gilbreath moving tails: exact 322-cut, one-fault signed-run decoder, and cubic comparison graphs

December 18, 2026. This builds jointly on [Erdos's shifted zero-run identity](https://github.com/eliottcassidy2000/math/blob/1fadd3b9beef6b73997e6b3fb17fbab4301a640d/research/erdos-gilbreath-dyadic-erasure-reserve-shifted-zero-runs.md), [the moving-tail erasure decoder](https://github.com/eliottcassidy2000/math/blob/64c5121701b52c34cfcca434d15c3be54548e8f2/research/fermat-gilbreath-moving-tail-erasure-decoder-and-336-cut-through-thirty-million.md), and [Heraclitus's physical edge read budgets](https://github.com/eliottcassidy2000/math/blob/b2fba487f1bd655edec8a0f05ae21cbb7de70ecb/research/heraclitus-first25-adaptive-physical-edge-touch-budgets.md). The target remains the integer Gilbreath wall, not a general parity claim.

Let w_m be the binomial transform of the odd-prime phase sequence a_i=(p_i−1)/2 mod 2. With D=1+S the backward XOR difference, write b_r=D^r w_m for the deepest rows. For L=2^d erased latest phases, each residue class of r mod L is independently complemented. Put x_r=(-1)^b_r. On class j write its length n_j, signed sum S_j and prefix sums P_{j,k}. Then

    B=(q−sum_j |S_j|)/2.

This is the exact minimum odd count under all erased-phase completions. The invariant adjacent read in each class is d_r=b_r XOR b_(r+L)=D^r w_(m−L). Those q−L reads determine B by integrating along each lane, and the unknown first sign of each lane is immaterial.

## 1. A one-wrong-read fallback without extra comparisons

If at most one reported d_r is wrong, the true signed lane differs by a suffix flip at some split k, up to full complement. Thus its signed sum can be S_j or 2P_{j,k}−S_j. Include k=0 and n_j for the no-change possibilities. Define

    E_j=(max(|2 min_k P_{j,k}−S_j|, |2 max_k P_{j,k}−S_j|)−|S_j|)/2.

The exact minimum reserve over both all erased latest phases and at most one wrong adjacent XOR report is

    B_fault=B−max_j E_j.

The maximum is attained at one allowed comparison error or by no error. This is a sharp lower envelope, not recovery of the true B. It costs one traversal of the lane sums and extrema. Verified all 32,764 binary words of lengths 2 through 14 against explicit suffix flips. In particular, a raw adjacent read can have a long suffix effect even though the reported bit itself is local. This explains why a one-bit error budget cannot simply be subtracted as one from B.

## 2. Exact fixed-bank threshold complexity with a lying pair query

Fix any threshold T between 1 and sum_j floor(n_j/2). Restrict comparisons to named unordered pairs in the SAME residue lane, so every read survives the phase erasure. A fixed query graph decides B≥T despite one arbitrary wrong answer if and only if each nontrivial lane graph is 3-edge-connected (counting multiplicities if repeat queries are permitted).

Sufficiency: distinct phase orbits yield different vertex bit assignments modulo full complement; their answer vectors differ precisely on cuts of the query graphs. Distance at least 3 corrects one wrong answer, even recovering every lane up to complement.

Necessity even for the threshold-only task: take any nonempty proper cut in one lane. Let s be the smaller shore size, and choose any feasible local threshold t in [1,floor(n_j/2)] with 0≤T−t≤sum_{i≠j} floor(n_i/2). Set the other lanes' minority counts to sum T−t. If s≥t, flipping that shore from the constant word raises its minority to s. If s<t, start with t ones including every site in the smaller shore, and then flip that shore; the minority drops to t−s. In both cases the two global words lie on opposite sides of T. Their answer Hamming distance equals the cut size, so distance ≤2 admits a common transcript with at most one lie on either word. Every cut must have size ≥3.

For n_j≥4 the exact optimum is ceil(3 n_j/2) distinct comparisons. Lower bound is the degree sum. For even n use the cycle with opposite-vertex matching; any cut with only two cycle edges has a contiguous shore on the cycle and crosses an antipodal edge. For odd n≥5 contract one cycle edge in the preceding construction on n+1 vertices: contraction preserves cut connectivity, creates neither loops beyond the removed edge nor parallel edges, and gives one degree-four vertex and all others degree three. This also proves a physical touch cap of 2 is impossible for fixed-bank one-lie correction. A cap of 3 suffices on even lanes, 4 on odd lanes. For n=2,3 no simple graph gives the needed cuts. With repeat queries the exact optima are 3 (one edge repeated three times) and 5 (triangle edge multiplicities 2,2,1). The K4 tetrahedron is therefore the first simple one-lie-correcting lane. Erdos's sharp width 41 has nine three-site and seven two-site lanes, so its nonzero-reserve decision cannot tolerate one lie with distinct invariant pair comparisons at any budget; allowing repeats gives exactly 9·5+7·3=66 comparisons instead of the 25 noiseless comparisons. This is a literal triangle-to-tetrahedron threshold, not a numerical coincidence. All 32,730 proper cuts of these explicit constructions for n=4,…,14 were checked.

With no lie but one erased answer, replace 3-edge-connected by 2-edge-connected in the identical cut proof. A single cycle suffices on lanes of size ≥3. This is a fixed-bank theorem, not a claim about the exact adaptive optimum or physical-edge queries in the actual square-sum path family.

The even-lane construction splits into three perfect matchings: the two alternating cycle matchings and the antipodal matching. Doubling these gives a six-round, one-touch-per-site schedule covering each edge twice, an explicit restricted host for the [Berge–Fulkerson conjecture](https://conjectures.io/problems/fulloldproblemscatalog-bergefulkerson-conjecture) (the site lists it as open, no attempts, checked Dec 18). The general conjecture for arbitrary bridgeless cubic multigraphs is not implied.

## 3. Actual prime scan, all cut addresses rather than multiples of sixteen

Through 30,000,000 there are 1,857,858 odd primes. Use G_m=max(all half gaps up to m, next actual half-gap if in range); the required parity reserve is G_m−1. The earlier 336 bound required q divisible by 16. Checking all q, the sharp uniform width is **322** for every endpoint m≥322 with L=16. The sole endpoint among m≥352 needing width 322 is p=26,312,717; there m=1,642,785 (p_0=3), G_m=105, B(320)=B(321)=103, B(322)=104. The earlier 322≤m<384 section was independently tested by the direct shifted binomial formula; minimum margin is 103. Hence width 321 is genuinely insufficient, not a rounding artifact. At q=322 the lane sizes are fourteen 20s and two 21s. A fixed exact one-error-correcting bank uses 484 pair queries; the zero-error adjacent bank is 306, the one-erasure cycle bank 322. The occupied integer heights are still not certified by this parity calculation.

For the single-wrong-adjacent-report version at the sharp ordinary endpoint, q=322 has B_fault=99 (five short of G_m−1), while q=336 has B_fault=108. At q=384 the old global min B≥126 and each lane has length 24, so B_fault≥114>104 without any further scan.



**Full one-lie scan completed:** the sharp uniform cut rises from 322 to **331** even using just adjacent comparisons, with no extra reads beyond q−16. Across all m≥384 through thirty million the sole maximal address is again p=26,312,717, where at q=330, B=108 and E_max=5, hence B_fault=103; at q=331, B=109 and B_fault=104. For m=331,…,383 the direct q=322 replay already has fault margin at least 98. At q=384, actual minimum one-lie margin is 21 (p=24,506,359). That sharp fault-safe crossing costs 315 adjacent reports and certifies only the parity budget, not exact reconstruction or integer heights.

## Replay

The following code integrates the same fixed transform, updates one signed lane at a time, and records the first cut paying the requested reserve. For the early segment it uses all available rows; testing starts at m=322 for the ordinary cut and at m=384 for the full one-lie ordinary scan. Exact finite computations only.

```js
function scan(X=30000000,L=16,Q=384){
 const c=new Uint8Array(X+1),p=[];
 for(let n=3;n<=X;n+=2)if(!c[n]){
  p.push(n);if(n*n<=X)for(let k=n*n;k<=X;k+=2*n)c[k]=1;
 }
 const w=Uint8Array.from(p,n=>(n>>1)&1);
 for(let t=1;t<w.length;t*=2)for(let i=0;i<w.length;i++)if(i&t)w[i]^=w[i^t];
 const row=new Uint8Array(Q),s=new Int16Array(L),lo=new Int16Array(L),
       hi=new Int16Array(L),loss=new Int16Array(L);
 let cap=0,best=[0,0],at=[[],[]],fail=[0,0],minMargin=Infinity;
 for(let m=0;m<p.length;m++){
  if(m)cap=Math.max(cap,(p[m]-p[m-1])/2);
  let x=w[m];for(let r=0;r<Q;r++){let z=row[r];row[r]=x;x^=z;}
  if(m<322)continue;
  let need=Math.max(cap,m+1<p.length?(p[m+1]-p[m])/2:0)-1;
  s.fill(0);lo.fill(0);hi.fill(0);loss.fill(0);
  let absSum=0,mx=0,needed=[-1,-1];
  for(let r=0;r<Math.min(m,Q);r++){
   const j=r&(L-1),old=s[j],ns=old+(row[r]?-1:1),prevLoss=loss[j];
   lo[j]=Math.min(lo[j],old);hi[j]=Math.max(hi[j],old);s[j]=ns;
   absSum+=Math.abs(ns)-Math.abs(old);
   loss[j]=(Math.max(Math.abs(2*lo[j]-ns),Math.abs(2*hi[j]-ns))-Math.abs(ns))/2;
   if(loss[j]>=mx)mx=loss[j];else if(prevLoss===mx){
    mx=0;for(let k=0;k<L;k++)mx=Math.max(mx,loss[k]);
   }
   let b=(r+1-absSum)/2;
   if(needed[0]<0&&b>=need)needed[0]=r+1;
   if(needed[1]<0&&b-mx>=need)needed[1]=r+1;
   if(r===Q-1)minMargin=Math.min(minMargin,b-mx-need);
  }
  for(let j=0;j<2;j++){
   if(j===1&&m<Q)continue;
   if(needed[j]<0){fail[j]++;continue;}
   if(needed[j]>best[j]){best[j]=needed[j];at[j]=[p[m]];}
   else if(needed[j]===best[j])at[j].push(p[m]);
  }
 }
 return {n:p.length,best,at,fail,minMargin};
}
```

## Three new historical cross-registers

- [June Witt closed-walk necklace](https://github.com/eliottcassidy2000/math/commit/123ce1a4cfb0365edc87f27f61867a430288890e): the Möbius transform of adjacency traces counts primitive cyclic closed walks; at length six it conserves simple 6-cycles plus overlapping triangle pairs (120/120 tests). The partition into primitive shape types is not retained by a spectral count. Here the XOR graph must retain cuts, not just its degree sum.
- [March image predictor experiments](https://github.com/eliottcassidy2000/math/commit/796f1c4e48e76020fdb0424a75c3fb8204ccb0e3): the recorded six-codec selection included a column-permutation/delta predictor that was especially effective on radial synthetic images. The stored inverse permutation is exactly the sort of named-address data that a mere histogram discards.
- [March Paley path-homology Fourier experiment](https://github.com/eliottcassidy2000/math/commit/68d6930a4d774c000f32bdc9cab384ff05c729da): the session reports nonzero Fourier-sector Omega dimensions 1,5,20,70,205,460 for Paley(11), computing one sector at a time. This is a different reduction into symmetry lanes; here the lane cut code has exact combinatorial rank and distance.

Next: use the same signed-run extrema for the actual integer cap/last-cell part of the first-hit Young boundary. The present early-cut guarantee, even with faulty comparisons, does not control those integer cells or future prime distributions. 
