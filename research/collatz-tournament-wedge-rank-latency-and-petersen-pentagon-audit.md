# Growing Collatz wedges: rank latency and a robust pentagon audit

The [framed tournament wedge](https://github.com/eliottcassidy2000/math/blob/27fe7d0ace059d16d281f301fa45861647632ccc/05-knowledge/results/simplex_tournament_mod18_20261205/COLLATZ-ADAPTIVE-TOURNAMENT-WEDGE.md) gives a literal address for a parity history. The [joint viewpoint compiler](https://github.com/eliottcassidy2000/math/blob/27fe7d0ace059d16d281f301fa45861647632ccc/05-knowledge/results/collatz_joint_viewpoint_tournament_receipts_20261209.md) decides exact feasibility of a fixed set of comparisons. These are different uses of the tournament: address capacity and witnessed relations. Here is a height obstruction for the first and a fresh-face budget for the second.

## 1. Any near-log-height rank needs logarithmic lookahead somewhere

Let T be the positive shortcut Collatz map, or its 3x−1 counterpart. Take any real rank R, not necessarily computed by a bounded observer, with
```
             R(x)=a ln(x+1)+O((ln(x+1))^γ),   a>0, 0≤γ<1.
```
Let h_R(x) be the first positive time the rank strictly falls below R(x), or infinity. For any fixed odd modulus product Q, at all sufficiently large X there is an x≤X with
```
            h_R(x) ≥ log₂ X − O((log X)^γ).
```
The whole displayed prefix can keep the same (signed) source residue on every odd table dividing Q. This quantitative result strengthens the fixed-lookahead obstruction for bounded rank corrections in [THM-4482](https://github.com/eliottcassidy2000/math/blob/27fe7d0ace059d16d281f301fa45861647632ccc/01-canon/theorems/THM-4482-ranks-are-tensions-strategy-cube.md) and does not assume R is locally monotone in x.

For sign σ=±1 choose x₀=Q·2^L−σ. Then x_i=Q·2^(L−i)3^i−σ through i=L. The first L input parities are odd and x_i≡−σ mod Q. On 0≤i≤L the error terms in the hypothesis are collectively O(L^γ), while the reference logarithmic rank grows by a ln(3/2) per step, up to an absolute adjustment at the signed endpoint. Choose J=ceil(C L^γ) with C large. Every x_i with J<i≤L has rank strictly greater than R(x₀). If every x_i for i≤J admitted a lower-rank jump of length at most L−J, repeatedly taking such jumps would eventually land in J<i≤L, while strictly lowering the rank. Contradiction. Thus one x_i with i≤J has h_R(x_i)>L−J. Its size is at most Q 2^L (3/2)^J+1. Choose L=log₂ X−O((log X)^γ) so that this bound is ≤X.

Consequently a size potential V satisfying c(x+1)^a≤V(x)≤C(x+1)^a cannot supply bounded lookahead (apply the result to ln V). Any scheme that insists on storing the full chronological witness in the framed free chords needs aperture binom(v−1,2) at least log₂ X−O((log X)^γ) on some starts up to X. This is a restriction on that storage scheme, not a general lower bound on certificate size: a repeated odd run is itself easily compressed.

### A compressed certificate on the same wedge

Keep the real integer lift x=A·2^L−σ, with A odd and L=v₂(x+σ)≥1. Compress the initial L odd steps to its clock L and payload A. The next value is A·3^L−σ. For b successive even steps after that, the exact tests are
```
 A ≡ σ·3^(−L) (mod 2^b),     A(2^(L+b)−3^L) > σ(2^b−1).
```
The first condition is a physical lift, the second a real descent comparison. At the first *coefficient* contraction b=floor(L log₂(3/2))+1, for the plus sign the congruence forces the left side to be −1 mod 2^b. It is positive, so it is at least 2^b−1. Hence this class **descends or lands exactly on its start**, with at most one A in the class producing equality. On the minus rail strict descent is automatic when the congruence holds. This certifies an explicit family at each L with one clock and one threshold, but the actual next even run need not have that length. No assertion ruling out all equality cases is needed. It is compatible with the [literal modular-table overlap](https://github.com/eliottcassidy2000/math/blob/27fe7d0ace059d16d281f301fa45861647632ccc/research/collatz-two-table-rails-exact-overlap-and-delayed-seams.md): common cells show products in a shared range, not whether the real head lands in this cylinder.

## 2. Triangle versus pentagon: exact consistency and a wrong-face budget

Label a comparison edge by an invertible positive-slope affine map, reversing an edge by taking its inverse. A face check asks whether its ordered composition is the identity. A flat connected chart admits vertex transports independent of path. These tests are on **marked edge labels**, not on the orientation of an unmarked tournament. Exact word guards and positivity must still be tested separately by the viewpoint compiler.

* In a complete graph, root triangles imply flatness by gauge normalizing the star at a root. Every pentagon then follows: it adds no independent test. On K₄ there are only four distinct triangle faces. A translation on one edge spoils exactly two, so no fixed bank of distinct triangle-face reports corrects one lie in the flat/not-flat decision.
* A degree-two Moore graph is a single pentagon: it has one independent face, and one wrong report defeats its flatness test.
* On Petersen, use the outside ring and the five pentagons formed by one inner star edge, its two spokes, and the short two-edge outside path. Those six tests imply flatness, by normalizing the spokes and outside ring after checking its return. With one wrong face bit and no face reread, the **fixed optimum is ten**. The optimal banks are exactly the twelve pentagons with one edge-disjoint pair omitted (six choices).

For the robust claim, orient the outside cycle on 0,…,4, the inner star on 5,…,9 by step 2 mod 5, and the spokes outward to inward. Normalize the outside path 0–1–2–3–4 and all five spokes, leaving six coordinates. In these coordinates the twelve pentagonal face sums on translation labels give the matrix below. A fixed bank survives one wrong bit exactly when every nonflat input fails at least three of its tests. Translation labels prove necessity wherever some all-but-two rows are rank-deficient. For sufficiency with general positive affine labels, first apply rank six to the log slopes: all remaining gauge-normalized slopes are 1, and then the translation labels obey the same linear check. Thus the rank condition works for the full positive affine group. The full twelve-face bank has minimum failed weight four, and the replay finds exactly the six optimal ten-row banks. A smaller bank cannot succeed because any smaller successful bank would extend to a successful nine-row bank.

~~~js
const M=[
 [0,0,0,0,-1,0],[-1,0,0,0,0,0],[0,1,0,-1,0,0],
 [0,0,0,0,-1,1],[0,0,0,-1,1,0],[-1,0,-1,0,1,0],
 [0,-1,0,0,0,0],[0,0,1,0,0,-1],[0,0,-1,0,0,0],
 [1,0,0,-1,0,0],[0,1,0,0,0,-1],[1,1,1,-1,0,-1]];
const p=1009,pow=(x,n)=>{let a=1;for(;n;n>>=1,x=x*x%p)if(n&1)a=a*x%p;return a;};
function rank(A){A=A.map(r=>r.map(x=>(x+p)%p));let i=0;for(let j=0;j<6;j++){
 const k=A.findIndex((r,k)=>k>=i&&r[j]);if(k<0)continue;[A[i],A[k]]=[A[k],A[i]];
 for(let g=i+1;g<A.length;g++){const q=pow(A[i][j],p-2)*A[g][j]%p;for(let l=j;l<6;l++)A[g][l]=(A[g][l]-q*A[i][l]+p*p)%p;}i++;}return i;}
const n=12,B=(1<<n)-1,w=x=>x.toString(2).replace(/0/g,"").length;
const R=Array.from({length:B+1},(_,m)=>rank(M.filter((_,i)=>m>>i&1)));
const bank=(b)=>{const I=Array.from({length:12},(_,i)=>i).filter(i=>b>>i&1);
 return I.every((i,k)=>I.slice(k+1).every(j=>R[b^(1<<i)^(1<<j)]===6));};
const keep=[];for(let i=0;i<12;i++)for(let j=i+1;j<12;j++)if(bank(B^(1<<i)^(1<<j)))keep.push([i,j]);
if(String(keep)!=="0,11,1,10,2,8,3,9,4,7,5,6"||R.some((r,m)=>w(m)===9&&bank(m))||12-Math.max(...R.map((r,m)=>r<6?w(m):0))!==4)throw Error("faces");
~~~

Rows are in lexicographic canonical cycle order (minimum vertex first, smaller direction next). Every 6×6 minor has absolute value at most 6³<1009 by Hadamard, so the modular tests are exact rank-six tests in characteristic zero. The listed omitted pairs are precisely the edge-disjoint pairs in the [archived Petersen pentagon census](https://github.com/eliottcassidy2000/math/blob/27fe7d0ace059d16d281f301fa45861647632ccc/05-knowledge/results/collatz_pentagon_operator_coherence_20260930.md). This differs from the [raw edge-cut read budget](https://github.com/eliottcassidy2000/math/blob/25d426f99f22e3451ff5675dfc35d10dc71e8b82/research/physical-edge-one-lie-petersen-and-platonic-cut-budgets.md): one bad face report, not one bad raw edge report, is the fault here.

A sturdy certificate can now use the wedge for physical address, a sparse face bank to check consistency, and a *separate* verified edge to a smaller height or a smaller known-good seed for progress. A flat face bank by itself cannot supply that edge. Positive Collatz and actual-prime Gilbreath remain open.
