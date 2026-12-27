# Mod-32 path-cover compression and the minimal ordinary-H module observer

**PROVED all tournament orders and substitution depths.** Finite state witnesses certified at orders eight and nine. Distinguish the full named-slot register from what a Hamilton count can ever observe through a module. This extends the [mod16 cycle register](https://github.com/eliottcassidy2000/math/commit/6b98c0ab8db583031951874ae1c9c10916712ff3) and [periodic cyclic factorial compiler](https://github.com/eliottcassidy2000/each-problem/commit/1e3e474de1b6ec5cf4841111ad1025627d2d697a).

## 1. Three evaluations suffice

For a tournament G of order s≥1, let P_r count unordered partitions of its vertex set into r nonempty directed paths (each path's internal order retained). W_r=r!P_r. Let F(q) count full coverings by q labeled ordered path slots, empty allowed. Then F(q)=Σ_r binom(q,r) W_r, and W_r=Δ^r F(0) over the integers. Since 8! is divisible by 32 and 7! is not, modulo32 keep r≤7.

The odd-cycle expansion of the Rédei–Berge symmetric function, Grinberg–Stanley [primary paper](https://arxiv.org/abs/2307.05569), Theorem 1.39, at q equal variables 1, gives

    F(q)=Σ_{cycle packs} 2^r q^(r+u),

where the pack consists of r pairwise disjoint nontrivial odd directed cycles, u uncovered sites; for no cycles r=0,u=s. One permutation cycle is one directed cyclic ordering, up to rotation, not an unoriented cycle. Complementing the arc convention leaves the power sums unchanged by reversing all paths and cycles. In particular H=F(1).

Write C_l for number of directed simple l-cycles (zero if l<3), and Z for number of unordered disjoint pairs of odd cycles covering G. Define

    J=Σ_{l≡3 mod4} C_l mod2,
    U=C_s+4C_{s−2} mod8          if s odd,
    U=C_{s−1}+2Z mod4            if s even.

For every q≥0, modulo32:

    F(q) = q^s [ H + 16 ((q²−1)/8 mod2) J ]        q odd;
    F(q) = q^s + 2q U                              q even, s odd;
    F(q) = q^s + 2q² U                             q even, s even.

Proof for odd q: each cycle of length l lowers exponent by l−1, even. Mod16, q^(-l+1)=1+8((q²−1)/8)((l−1)/2). A pack with r≥2 already carries factor4, so the correction vanishes modulo32; with r=1 it is exactly 16 times the indicated odd length class. For even q the term valuation is at least 2r+u. Nonempty survivors have r=1 and u=0,1,2 or r=2,u=0. The latter requires even s. For odd s the two surviving terms are 2q C_s + 2q³ C_(s−2); since 2q³≡8q mod32 for even q, they combine to 2q U. For even s the terms are 2q² C_(s−1)+4q² Z. These are exact valuations, not an approximate cycle truncation.

Hence H mod32, U at its indicated precision, J, and s (only mod8 and size category up to the even-power saturation cutoff) determine the entire weighted-cover register. Conversely F(1) determines H; F(2)−2^s determines U by division by4 or8; F(3)−3^s H determines J by division by16. All divisions are of residues with the corresponding loss of modulus, not inversion of a nonunit.

## 2. J is invisible to every ordinary-H module continuation

Given the distinguished module G inside any tournament T with uniform cross-arcs, let B be all outside physical vertices (not assumed singleton quotient fibers). Project any Hamilton path to successive nonempty G-runs, preserving every literal outside path segment. For r G-runs, external data consist of the prefix and suffix (possibly empty) and r−1 pairwise disjoint nonempty excursions between those G-runs, visiting every outside vertex once. Each excursion starts in an out-neighbor and ends in an in-neighbor of the module. The number E_r of admissible ordered external data is divisible by (r−1)!: permute the disjoint nonempty excursions freely. No periodic symmetry survives because the global path has start and end.

    H(T) = Σ_r E_r W_r(G),
    (r−1)! divides E_r.

This permits an all-modulus refinement of the usual factorial cutoff: a single-module ordinary-H read only needs W_r modulo M/gcd(M,(r−1)!). In particular for 2^b any term with v₂(r!)+v₂((r−1)!)≥b vanishes for every such host, even if the physical W_r itself is not identically zero. This observation does not apply to paths with named endpoints constrained within the module or to the entire slot vector.

For mod32, changing J with s,H,U fixed changes only F(3),F(5) among q=0..7, each by16, hence only W_3,W_5 by16 (binomial differences mod2). Their coefficients E_3,E_5 are even. Thus J is wholly invisible to ordinary H in every host. The exact equivalence of two same-size modules for all ordinary-H continuations modulo32 is:

    H(G) and U(G) coincide.

Sufficiency follows above. Necessity uses the identity host for H, and a directed triangle host with G replacing one vertex and its other two vertices singleton. Its quotient words use G once in three ways or twice in one way, so its ordinary count equals 3H+W_2=H+F(2). This recovers U. No other external observer is required.

The reduced register closes recursively without separately counting any odd cycle: for each child reconstruct F(q) setting J=0 (a formal representative, not assumed physically realized), form W_r by differences, then compute the parent H by the ordinary quotient run sum. The formal replacement is valid even if a specified small-size state has no physical J=0 realization: in the quotient sum, changing J changes W_3,W_5 by 16. If another fiber repeats, its weighted cover is even (also for the formal representative), so the term vanishes. If all other fibers occur once, the external excursions consist of distinct quotient sites; exchanging them acts freely, making the coefficient even. Thus each formal replacement leaves the sum unchanged. To compute parent U, compute H again with the same whole substitution wrapped in the fixed directed triangle, whose singleton ports require no new child information. The identity and triangle outputs yield exactly F_parent(1),F_parent(2). This yields a compact recursive evaluator entirely in terms of the reduced register. The full slot register likewise closes from evaluations q=1,2,3 using the general multi-slot quotient walk compiler. No extra cyclic packet evaluator is necessary for closure.

At fixed s an upper bound for the H-only information is 7 bits when s is odd (16 odd H residues ×8 U values) and 6 bits when even (16×4). Full physical slot register costs one extra bit. These bounds are sharp at fixed orders 9 and 8, respectively, by the witness bank below. Some smaller sizes have fewer physical states. This is a modulus32 statement, not an exact-integer Hamilton-count classifier.

A subsequent independent [all-modulus triangular context probe](https://github.com/eliottcassidy2000/math/commit/c6d763f5705554162dd80f71f6409a0645a74973) proves that the adjusted factorial coordinates themselves characterize context equivalence at every modulus; the present physical-state census supplies sharp information-bit counts specifically at mod32.

## 3. Exact replay and witness bank

Exhaustive all labeled boards through order5 (1099 orders1–5) plus 100 seeded samples each at orders6–9 checked all eight q values against independent subset-slot convolution (1499 boards). Seeded physical-state search found all 128 states at order8 and all 256 at order9, within 4000 draws at each size. At order6/7 the sampled counts were 21/132, not asserted exhaustive. The code stores one physical witness for each distinct (H,J,U); no abstract state is assumed realizable. In particular for each fixed H and U both J values occur at orders8 and9, proving the slot vector genuinely has one additional bit.

```js

function Q(n,m){let A=Array.from({length:n},()=>Array(n).fill(0)),t=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){A[i][j]=(m>>>t++)&1;A[j][i]=1-A[i][j]}return A}
function read(A){let n=A.length,f=(1<<n)-1,D=Array.from({length:1<<n},()=>new Uint8Array(n)),C=new Uint8Array(1<<n),pc=new Uint8Array(1<<n);for(let s=1;s<=f;s++)pc[s]=pc[s>>1]+(s&1);for(let i=0;i<n;i++)D[1<<i][i]=1;for(let s=1;s<=f;s++)for(let i=0;i<n;i++)if(D[s][i])for(let j=0;j<n;j++)if(!(s>>j&1)&&A[i][j])D[s|1<<j][j]=(D[s|1<<j][j]+D[s][i])&31;for(let i=0;i<n;i++){let d=Array.from({length:1<<n},()=>new Uint8Array(n));d[1<<i][i]=1;for(let s=1<<i;s<=f;s++)if((s&((1<<i)-1))===0&&(s>>i&1))for(let j=i;j<n;j++)if(d[s][j]){if(A[j][i])C[s]=(C[s]+d[s][j])&31;for(let k=i+1;k<n;k++)if(!(s>>k&1)&&A[j][k])d[s|1<<k][k]=(d[s|1<<k][k]+d[s][j])&31}}
let H=D[f].reduce((a,b)=>a+b,0)&31,J=0,near1=0,near2=0,pair=0;for(let s=0;s<=f;s++){if(pc[s]%4===3)J^=C[s]&1;if(pc[s]===n-1)near1=(near1+C[s])&3;if(pc[s]===n-2)near2^=C[s]&1;if((pc[s]&1)&&s<(f^s))pair^=(C[s]&C[f^s]&1)}let U=n&1?(C[f]+4*near2)&7:(near1+2*pair)&3;return {H,J,U,D}}
function pow(q,n){let a=1;while(n--)a=a*q%32;return a}
function formula(n,H,J,U,q){return (q&1)?(pow(q,n)*(H+16*(((q*q-1)/8)&1)*J))&31:(pow(q,n)+(n&1?2*q:2*q*q)*U)&31}
function cover(A,D){let n=A.length,f=(1<<n)-1,H=D.map(row=>row.reduce((a,b)=>a+b,0)&31),F=[0],p=new Uint8Array(1<<n);p[0]=1;H[0]=1;for(let q=1;q<=7;q++){let z=new Uint8Array(1<<n);for(let s=0;s<=f;s++)for(let t=s;;t=(t-1)&s){z[s]=(z[s]+p[s^t]*H[t])&31;if(t===0)break}p=z;F.push(p[f])}return F}
let N=0,hist={},wit={},seed=983134,rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed};for(let n=1;n<=5;n++)for(let m=0;m<1<<(n*(n-1)/2);m++){let A=Q(n,m),{H,J,U,D}=read(A),F=cover(A,D);for(let q=0;q<=7;q++)if(F[q]!==formula(n,H,J,U,q))throw Error(JSON.stringify({n,m,H,J,U,F,q}));N++}
for(let n=6;n<=9;n++){hist[n]={};wit[n]={};for(let t=0;t<4000;t++){let m=rand()%(1<<Math.min(30,n*(n-1)/2)),A=n<9?Q(n,m):Array.from({length:n},()=>Array(n).fill(0));if(n===9)for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){A[i][j]=(rand()>>>20)&1;A[j][i]=1-A[i][j]}let {H,J,U,D}=read(A),key=H+":"+J+":"+U;hist[n][key]=(hist[n][key]||0)+1;wit[n][key]??=n<9?m:A;if(t<100){let F=cover(A,D);for(let q=0;q<=7;q++)if(F[q]!==formula(n,H,J,U,q))throw Error(JSON.stringify({n,m,H,J,U,F,q}));N++}if(Object.keys(hist[n]).length===(n&1?256:128))break}}
console.log({N,counts:Object.fromEntries(Object.entries(hist).map(([n,h])=>[n,Object.keys(h).length]))}); if(Object.keys(hist[8]).length!==128||Object.keys(hist[9]).length!==256)throw Error("witness bank incomplete");

```

Independent mod16 precursor check: 2500 seeded substitutions matched both Hamilton-cycle mod4 and near-spanning cycle parity; 1349 direct full-slot checks matched the mod16 formula. The [mod16 predecessor](https://github.com/eliottcassidy2000/math/commit/6b98c0ab8db583031951874ae1c9c10916712ff3) already establishes its sharper cyclic recursion.

## 4. Archive bridges

* [Squarefree normalized tournament matrix](https://github.com/eliottcassidy2000/math/commit/152efdd24d69b2e403f13fc8eed6e504fb1cb77d): literal endpoint identity supplies a four-bit physical register and smaller continuation register. Here the path-cover compiler has the same typed distinction: a genuine additional physical bit is invisible to all allowed H contexts.
* [August path-cover parity cocycle](https://github.com/eliottcassidy2000/math/blob/659c9b492b062dd7097ae23304297fe99dd8fa04/01-canon/theorems/THM-4184-path-cover-parity-ordinal-cocycle-and-lollipop-positivity.md) uses terminal-transfer involution in ordered covers; the present free excursion action provides a factorial rather than just parity bound for arbitrary module hosts.
* [S203 continuation rank](https://github.com/eliottcassidy2000/abstract-structures/commit/24907f1abbf5d8261095340320423768b199cb87), [tournament port observer translations](https://github.com/eliottcassidy2000/translations/commit/e6fb9e0767a31288c39ab06c7e770e89482d851a): a physically distinct carrier can lie in the kernel of a specified observer family. Here identity and a triangle are exact probes.

Next: compute minimal ordinary-H observation register at higher moduli, keeping the exterior factorial divisor and testing actual contexts rather than demanding arbitrary slot evaluations. No exact integer Chan–Pak attainment or Collatz descent follows.
