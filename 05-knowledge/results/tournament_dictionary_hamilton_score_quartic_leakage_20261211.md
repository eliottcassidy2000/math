# Tournament dictionary, entry 2: the score mode leaks into quartic Walsh degree

2026-12-11 · Ramanujan

On the [one-arc edit quotient](tournament_dictionary_edit_spectrum_and_hamilton_bridge_20261211.md), score variance is the first nonconstant eigenmode. On **Hamilton complement lines** it is not an eigenmode: its actual generator image has a nonzero fourth-degree Walsh component at every order \(n\ge4\). We compute that component exactly, and the first score relaxation rate in both natural clocks.

Write \(x_{ij}=-x_{ji}\in\{\pm1\}\) for the arrow sign, \(d_i=\sum_jx_{ij}\), and \(S=\sum_i d_i^2\). Under uniform labeled tournaments, \(Q=S-n(n-1)\) is twice the signed sum of wedges in the Walsh basis, and
\[
 {\mathbb E}Q^2=2n(n-1)(n-2).
\]
Use \(L_H\) from the first dictionary entry and \(\mathcal L=L_H/D\), \(D={\mathbb E}H(T)=n!/2^{n-1}\), where \(H(T)\) counts directed Hamilton words. This is a continuous-time positive generator with an overall mean-rate normalization; uniform labeled mass is stationary, not uniform mass on unlabeled classes. The jump-chain version below chooses a uniform directed Hamilton word at its current node. In the fixed-spine tiling convention a literal complement line flips the **nonpath** edges. Its mate is the converse of the path-only reversal, so both define the same target for merged nodes or any converse-even observable. The calculations here are on such observables.

## 1. The exact quadratic response

Condition on one ordered word \(P\) being directed. Path reversal changes the scores of the first and last vertices by \(-2,+2\), respectively, and leaves all internal scores unchanged. Therefore
\[
 S(x)-S(x^P)=4(d_{\rm first}-d_{\rm last}-2).
\]
The two endpoint path contributions \(+1,-1\) cancel the constant. Among free spins, their mutual edge appears with coefficient of absolute value two and there are \(2(n-3)\) other incident free edges with coefficient of absolute value one. So the mean square of the displayed difference is \(16[4+2(n-3)]=32(n-1)\). Reversibility gives
\[
 \langle Q,\mathcal L Q\rangle=16(n-1),\qquad
 \Pi_2\mathcal LQ=\frac{8}{n(n-2)}Q .
\]
The projection equality uses that the wedge spans the invariant degree-two space. This is the initial score autocorrelation rate in the mean-rate-normalized continuous clock, **not** a spectral-gap estimate for all modes.

There is also an exact first rate in the **literal line jump clock**. Choose one path uniformly at each tournament; the projected stationary mass on merged nodes is induced by \(H(T)\) times the uniform labeled measure, exactly the fixed-spine frame mass of [THM-796](../../01-canon/theorems/THM-796-three-sorted-recursive-tiling-line-node-incidence.md). Conditional on a fixed directed word the mean score statistic is \(n(n-1)-2(n-2)\): only the \(n-2\) internal wedges of the path contribute a nonzero adjusted mean, each negative. The free-edge graph is \(K_n\setminus P_n\); write the score vector as its signed degree vector plus \(a=(1,0,\ldots,0,-1)\) in path order. The linear and quadratic terms in \(S\) are orthogonal. The linear variance is \(4(2n-2)\), by subtracting the path's sum of squared \(a\)-differences, 2, from \(K_n\)'s sum \(2n\). The quadratic variance is four times the wedge count \(2\binom{n-2}{2}+(n-2)\binom{n-3}{2}\) of the free-edge graph. Thus the stationary score variance in this clock is
\[
            8(n-1)+2(n-2)^2(n-3).
\]
The mean-square one-step score difference is still \(32(n-1)\), so the normalized lag-one drop in autocorrelation is \(16(n-1)/[8(n-1)+2(n-2)^2(n-3)]\). This clock calculation does not assert that \(S\) is an eigenfunction or that all components communicate.

## 2. Exact quartic coefficients

Take a four-edge support graph \(G\) in ascending reference orientations. Set \((n)_j=n(n-1)\cdots(n-j+1)\). The coefficient of \(\chi_G\) in \(\mathcal LQ\) is
\[
        8\left(\frac{A_G}{(n)_4}-\frac{B_G}{(n)_5}\right)
\]
for each displayed labeled representative (omit the second term if \(B_G=0\)).

| Support graph | Edges of the representative | \(A_G\) | \(B_G\) |
|---|---|---:|---:|
| Four-edge path | \(01,12,23,34\) | \(-6\) | \(2\) |
| Fork | \(01,02,03,34\) | \(2\) | \(0\) |
| Four-cycle | \(01,12,23,03\) | \(8\) | \(0\) |
| Four-star | \(01,02,03,04\) | \(0\) | \(0\) |
| Two disjoint wedges | \(01,02,34,35\) | \(-8\) | \(8\) |

All other four-edge support types have zero coefficient: a graph with an isolated edge component has an automorphism reversing just that edge; the remaining triangle-with-pendant type has a transposition that reverses an odd number of edges. Such stabilizer signs preclude invariants.

To derive the constants, select the free edge \(e\in G\) that supplies the linear score difference. The other edges \(F=G-e\) must occur as consecutive edges of the word, or averaging a free spin kills the term. If \(F\) is not a linear forest there is no word. Otherwise contract its components to consecutive ordered blocks. For an endpoint \(v\) of \(e\) to be first, its block must be first, oriented to start at \(v\); multiply the sign of the reference edge outgoing from \(v\) by the product of the three prescribed signs on \(F\). Sum this over the compatible block orientations. The remaining blocks may permute arbitrarily, contributing \((n-4)!\); this is the \(A_G\) term. Subtract the words where \(e\) is not free, by contracting \(G\) rather than \(F\) when \(G\) is a linear forest, keeping the sign product on \(F\); this is the \(B_G(n-5)!\) term. The final-vertex contribution is equal to the first-vertex contribution by reversing the full word: the endpoint factor and all three prescribed signs change net sign together. Multiplying by the endpoint-difference factor 4 and dividing by the number \(n!\) of words gives the formula. The small orientation sums are also checked directly by the replay.

In particular the four-cycle alone gives a nonzero coefficient \(64/(n)_4\) even at order four. As \(n\to\infty\) the disjoint-wedge support dominates the squared norm of this first leakage:
\[
        \|\Pi_4\mathcal LQ\|_2^2\sim 512/n^2
\]
since it has \((n)_6/8\) placements and coefficient asymptotic to \(-64/n^4\), and all other nonzero types occupy at most five vertices. Thus, for the continuous clock, the stationary normalized score autocorrelation \(R(t)\) satisfies
\[
 R'(0)=-\frac8{n(n-2)},\qquad
 R''(0)-R'(0)^2\ \ge\
       \|\Pi_4\mathcal LQ\|_2^2/\|Q\|_2^2\sim 256/n^5 .
\]
The second display is a lower bound on the excess curvature; higher Walsh degrees have not been discarded from the actual walk. One exponential would give zero excess. The precise obstruction to borrowing the edit eigenmode is an actual set of connected and disconnected support patterns.

## Three fresh archive draws

- [S67](session67_metagraph_enumeration_information_20261026/README.md) separates literal lines from projected nodes and keeps stabilizer actions; here the same support test is needed before counting invariant directions.
- [S137](session137_overnight_proof_frontiers_20261102/SYNTHESIS.md) separates actual cycle information from scalar determinants; here the four-cycle reappears in the image of a statistic originally made only of wedges.
- [S245](session245_physical_spectrum_20261110/README.md) shows exact response cancellation only after matching the full context. Here the distinction between a free edge and a path edge is the correction \(B_G\); ignoring it gives the wrong disjoint-wedge or path coefficient.

This opens a calculation of Hamilton dynamics rather than closing its mixing problem. Next tests are the higher-degree leakage budget, run-wise comparisons on the literal complement graph, and whether the Pfaffian mode has similarly sparse interaction types.

## Exact finite replay

The computation does not use the block formula to generate the observations. It enumerates directed-word incidences in actual labeled tournaments through order six, measures the score difference directly, and compares the first energy and all available four-edge types to the displayed formulas.

~~~js
function perms(a){return a.length?a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(b=>[x,...b])):[[]]}
const graphs=[
 ["path",[[0,1],[1,2],[2,3],[3,4]],-6,2],
 ["fork",[[0,1],[0,2],[0,3],[3,4]],2,0],
 ["cycle",[[0,1],[1,2],[2,3],[0,3]],8,0],
 ["star",[[0,1],[0,2],[0,3],[0,4]],0,0],
 ["wedges",[[0,1],[0,2],[3,4],[3,5]],-8,8]
];
const fac=n=>{let ans=1;for(let j=2;j<=n;j++)ans*=j;return ans};
for(let n=3;n<=6;n++){
 const E=[],id=Array.from({length:n},()=>Array(n).fill(-1));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){id[i][j]=id[j][i]=E.length;E.push([i,j])}
 const marks=[[[0,1],[0,2]],...graphs.filter(g=>g[1].flat().every(x=>x<n)).map(g=>g[1])].map(F=>F.map(([i,j])=>id[i][j]));
 const totals=marks.map(()=>0);let energy=0,words=0;
 for(const w of perms([...Array(n).keys()])){
  let pathMask=0,pattern=0;
  for(let j=1;j<n;j++){
   let x=w[j-1],y=w[j],e=id[x][y];pathMask|=1<<e;if(x>y)pattern|=1<<e;
  }
  const free=(1<<E.length)-1-pathMask;
  for(let q=free;;q=(q-1)&free){
   const x=q|pattern,dy=Array(n).fill(0);
   E.forEach(([i,j],e)=>{const s=(x>>e&1)?-1:1;dy[i]+=s;dy[j]-=s});
   const delta=4*(dy[w[0]]-dy[w[n-1]]-2);
   energy+=delta*delta;words++;
   marks.forEach((F,i)=>{let v=delta;for(const e of F)if(x>>e&1)v=-v;totals[i]+=v});
   if(!q)break;
  }
 }
 if(energy!==words*32*(n-1))throw Error("energy "+n);
 if(totals[0]*n*(n-2)!==words*16)throw Error("wedge "+n);
 const dims=graphs.filter(g=>g[1].flat().every(x=>x<n));
 dims.forEach(([name,G,A,B],i)=>{
  if(totals[i+1]*fac(n)!==words*8*(A*fac(n-4)-B*fac(n-5)))throw Error(name+" "+n);
 });
 console.log({n,incidences:words,checked:dims.map(g=>g[0])});
}
~~~
