# Why the second Chan–Pak gap is not just the first gap enlarged

**PROVED:** a direct shared path decomposition for the witnesses at 9 and 23; a compact structural exclusion of 21 and a complete six-vertex strong spectrum by two local cuts; an all-order two-block construction; arithmetic-cylinder synchronization for \(x,3x,27x\); a sharp ramification-cost invariant for the rank-one integral comparison sector. **FINITE-EXACT:** earliest scale synchronization times for the searched powers of three. **OPEN:** complete Chan–Pak, Collatz, and absolute shtukas.

Inherit [THM-1370 and its priority correction](../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md), [four-ending circulation](prime_endings_circulation_wheel_ghost_parity_20261209.md), [19/23 return trees](chanpak_optimal_return_trees_around_21_20261205/README.md), [23 comparison-row selectors](chanpak_23_comparison_row_20261204/README.md), [7/21 moving carry](chanpak_7_21_clock_carry_20261207/README.md), [canonical 7-to-21 Moore completion](moore_57_heptagon_21_residual_cuts_20261127/README.md), and the [joint-frame and cross-count results](three_way_rotation_mixed_trace_collatz_receipts_chanpak_intervals_20261209.md). Neither the Moore covering nor the conjecture of Chan–Pak is being inferred from the arithmetic coincidence \(21=3\cdot7\).

## 1. The same seven-way kernel really occurs at 9 and 23

Let \(P,Q\) be tournaments on disjoint sites, \(P\ne\varnothing\), and join \(P\to Q\). Add two marked vertices \(v,w\), with
\[
 v\to w,\qquad w\to P,\qquad Q\to w,\qquad P,Q\to v .
\]
So \(v\) has the sole out-neighbor \(w\). The new tournament is strong, even when \(P,Q\) are merely transitive: every ordinary site reaches \(w\) via \(v\), and from \(w\) one reaches \(P\), hence \(Q\), and \(v\).

If \(P,Q\) are transitive of sizes \(r\ge1,s\ge0\), there is a literal bijection
\[
 \operatorname{Ham}(T)\ \longleftrightarrow\
 \{\text{two distinguished paths}\}\ \sqcup\
 (\mathcal P(P)\setminus\{\varnothing\})\times
 (\mathcal P(Q\cup\{\star\})\setminus\{\varnothing\}).
\]
To see it, every spanning path either ends in \(v\), or has the consecutive block \(vw\). In both cases the stretches before and after the indicated seam increase on \(P\oplus Q\).
- If \(vw\) is not at the end, its suffix must contain a vertex of \(P\). Select its nonempty \(P\)-part and the \(Q\)-part of the prefix, and put \(\star\) in the second set. The special terminal path is all of \(P\oplus Q\), then \(v,w\).
- If the path ends in \(v\), write it as prefix, \(w\), suffix, \(v\). The suffix needs a nonempty \(P\)-part; if the prefix is nonempty it must end in \(Q\), so its \(Q\)-part is a nonempty set. This is the same pair of sets without \(\star\). The special empty-prefix path is \(w\), all of \(P\oplus Q\), then \(v\).

Hence \(H=2+(2^r-1)(2^{s+1}-1)\). **Fix \(r=3\).** With \(s=0\) the seven open choices and one second-port choice give **\(7+2=9\)** on five vertices. Add one actual \(Q\) vertex; the second port gains three nonempty states, giving **\(3\cdot7+2=23\)** on six vertices. The two exceptional paths are not multiplied. At \(s=2\) the same construction gives \(7\cdot7+2=51\), while 49 itself is attainable elsewhere, an immediate check against declaring an infinite tower of exclusions. Similarly 63 is attainable (see THM-1370). This is a physical micro/macro map, not just a comparison of two count identities.

The same derivation works for arbitrary \(P,Q\). Write \(h_P=H(P)\) and \(L_P\) for the count of ordered two-path covers allowing an empty slot; set both readings to 1 on the empty tournament. Splitting pre/post in the two ordered blocks gives
\[
                H=2h_Ph_Q+(L_P-h_P)(2L_Q-h_Q).
\]
The two exceptional *types* now each contribute \(h_Ph_Q\); the \(P\)-suffix nonempty condition gives \(L_P-h_P\), and the two \(Q\)-rules give \(L_Q\) and \(L_Q-h_Q\). Thus the transfer applies to nontransitive blocks but carries a second coordinate, not just the Hamilton count. With transitive \(P,Q\) the inverse for a target in this family is exactly a factorization of \(H-2\) into two numbers one below powers of two (one may be 1). This family alone misses most targets.

## 2. Why the value 21 has no other six-vertex escape

The [Moon–Busch floor](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v13i1n3/pdf) at strong orders 4 through 7 is \(5,9,15,25\). For order at least 7 the exponential lower bound already rules out 21; by order 5 the lower bound rules out 7. Order five's maximum is 15 by the small census. On disconnected strong-component condensations counts multiply, so \(21=3\cdot7\) can only be rescued by the impossible strong 7 or a strong 21. The delicate part is consequently strong order six, not the wider interval between two global floors. Here is a short proof using degree and an endpoint cut instead of a six-order exhaustive table.

**The balanced case.** If no vertex has an in- or out-degree of one, all scores are 2 or 3, with three of each. Deleting any vertex leaves a strong five-board: otherwise both the initial and terminal strong components of the deletion would have at least three vertices, since no vertex of the original can have fewer than two neighbors on the needed side. This is impossible on five vertices. Therefore there are at least six directed five-cycles (Camion on the six distinct deletions). There are eight triangles, from \(20-\sum_i\binom{d_i}{2}=8\). The [Rédei–Berge odd-cycle formula](https://arxiv.org/abs/2307.05569) then gives \(H\ge1+2(8+6)=29\), already enough.

The exact balanced values are even more separated: **41,43,45**. Split by score into \(L=\{d_i=2\}\) and \(U=\{d_i=3\}\). The \(3\times3\) binary contact matrix from \(L\) to \(U\) has row sums \((1,1,1)\) or \((0,1,2)\) as the lower triple is cyclic or transitive, and column sums \((1,1,1)\) or \((2,1,0)\) as the upper triple is cyclic or transitive. Thus the cyclic/cyclic case is a permutation matrix (six possible; two matching types modulo rotations, both count 45). Mixed cases have three matrices each and count 43. The transitive/transitive case has a unique matrix and count 41. The endpoint recurrence below gives the counts on these four small patterns. It is a literal two-triple comparison, unlike assigning the number three just because it divides 21.

**The defect case.** Converse if needed so \(v\) has exactly one out-neighbor \(w\). On the four remaining vertices \(R\), choose \(W=N^+(w)\cap R\). The six-board is strong iff \(W\) meets the source SCC of \(R\): every \(R\)-vertex can reach \(v,w\), and \(w\) must be able to reach every \(R\)-vertex. Put \(h=H(R)\), \(s_j=\#\) full paths starting at \(j\); \(C_{ij}\) counts nonempty two-path covers with first end \(i\), second start \(j\), and \(c_j=\sum_i C_{ij}\). Then
\[
 H=h+\sum_{j\in W}2(s_j+c_j)-\sum_{i,j\in W} C_{ij}.
\]
Proof: the ending-in-\(v\) type lets \(w\) start or sit internally, but never end immediately before \(v\). An internal \(w\) requires \(i\notin W,j\in W\). In the other type \(vw\) is consecutive; if the suffix is empty it contributes \(h\), if the prefix is empty it contributes \(\sum_{j\in W}s_j\), and otherwise it contributes \(\sum_{i,j:\,j\in W}C_{ij}\). The restrictions are genuine mixed comparisons.

For reproducibility, order the four representatives by a forward spine with reverse-bit masks \(0,2,16,4\), scanning all pairs lexicographically from bit 0. The second has a cyclic source triple, the third a cyclic sink triple, and the last is strong. For each \(R\) the four columns below are the possibilities for \(|W|=1,2,3,4\); take the source-SCC restriction before evaluating the displayed quadratic.

| \(R\) | one | two | three | four |
|---|---|---|---|---|
| transitive | 17 | 15,19,23 | 15,19,23 | 17 |
| cycle then sink | 15 | 17,25 | 23,33 | 27 |
| source then cycle | 27 | 29 | 29 | 27 |
| strong | 15,17,19,23 | 23,25,29,31,33 | 31,33,37 | 37 |

Each table entry needs just the four starting counts and the two-run \(4\times4\) matrix. Their exact recurrence is in the replay. Together with the score split this recovers the entire strong-six spectrum and excludes 21. The macro gap's tight neighbors **19 and 23 are both strong order six**, whereas the micro neighbors 5 and 9 can be read across orders 4 and 5. On transitive \(R=(0<1<2<3)\), \(W=\{0,2\}\) gives 19 and \(W=\{0,1,2\}\) gives 23 by one actual reversal. Adding vertex 1 to \(W\) gives a response of 8 before mixed corrections and loses 4 to the two existing contacts. The physical response is +4, not two unit steps. The older [return-tree analysis](chanpak_optimal_return_trees_around_21_20261205/README.md) studies different near-gap moves and their path holonomy; the cut here makes one simple jump transparent.

## 3. Collatz: when a scale change really preserves the same future

Use shortcut \(T\). For \(x\equiv3\bmod4\), \(T^2(x)=(9x+5)/4\) and \(T^2(3x)=(9x+1)/4\). The triple always drops below its *own* seed in two steps, but the two outputs are distinct neighbors. On \(128k+7\) the original seed first drops at time 7, reaching \(81k+5\); the triple \(384k+21\) drops at time 2 to \(288k+16\). Moreover on arbitrarily long all-odd initial branches \(x\equiv-1\bmod2^m\), multiplication by 3 still gives the two-step descent while the original grows through the first \(m\) steps. These facts are not proofs for the original seeds: relative scale and shared future must be checked separately.

The exact whole-cylinder shared-future test is stronger. If the two words reach a common output on a dyadic progression of \(x\) starting from \(x\) and \(3^j x\), their affine slopes and intercepts must agree, so they have the same time \(t\), odd counts differing by \(j\) (the \(x\)-word has more), and **identical integer carries**, not merely congruent carries. Conversely any such pair of words yields a genuine joint cylinder: the congruence giving an integral final output is precisely the legal parity class, and equality of affine formulas forces both congruences for the corresponding scaled input. No independent search through two residue trees is necessary.

The first \(j=1\) example is
\[
       11100 \ \leftrightarrow\ 10001,\qquad C=19,\quad t=5,
       \qquad T^5(32k+23)=T^5(96k+69)=27k+20 .
\]
The equality is \(9+6+4=3+16\) in the two carry expansions. The common output drops below the smaller seed throughout \(k\ge0\), so here the macro channel is valid for an induction using the same future, not just a surrogate. The \(x=23\) witness is a coincidence of labels with the tournament seam; the proof is the shared carry, not the label. All words of length at most four have distinct carries, so no earlier cross-count equality is possible.

At time nine there is a **three-way** compatible scale comparison for \(x=512k+79\): the words for \(x,3x,27x\) are \(111100100,\ 100101100,\ 100000001\) with odd counts \(5,4,2\), all at carry \(259\). They give the same lower output \(243k+38\). The intermediate scale \(9x\) does **not** match: its word has carry 283 and gives \(2187k+338\). This is a genuine sparse set of synchronized scales, not a contiguous ternary gluing law. Finite replay gives earliest times \(5,9,9,14,14,17,17\) for \(j=1,\ldots,7\), searching all odd dyadic residues at those depths; these are not an all-\(j\) pattern. Next target: construct or exclude a family forcing arbitrary \(j\) in one corridor, then ask whether it reaches the positive-integer addresses missed by the earlier receipts.

## 4. Integral comparison: a sharp fractional cost before rounding

In the rank-one coefficient sector of the [mixed-trace result](three_way_rotation_mixed_trace_collatz_receipts_chanpak_intervals_20261209.md), take \(N_i=u_i\lambda_i\) nilpotent, weights \(w_{ij}=v_p(\lambda_i(u_j))\), dropping zero contacts, and let \(\nu\) be the minimum directed cycle mean. Say \(\nu=+\infty\) if there is no cycle. Scaling every \(N_i\) by a scalar of valuation \(b\) adds \(b\) to every contact weight (choose \(u_i\) fixed and scale each \(\lambda_i\)). The same-frame integral lattice exists **exactly when \(b+\nu\ge0\)**, by the cycle criterion and its constructive potentials. Thus the exact real cost to repair by nonnegative common scaling is \(\max(0,-\nu)\); over a field of ramification index \(e\) the minimum permitted cost is its upward rounding to \((1/e)\mathbb Z\).

More precisely define the joint norm by \(\inf\max_i\|N_i\|\) over ultrametric norms on the common finite-dimensional space, with \(|p|=p^{-1}\). It equals \(p^{-\nu}\). A cycle of length \(k\) gives a rank-one product with unique nonzero eigenvalue its cyclic trace, so every norm bounds the product by the \(k\)-th power of the maximum norm. Conversely choose a ramified extension whose value group contains \(\nu\), use the common stable lattice of the normalized family there, and restrict its gauge norm to the original field. If there are no cycles, arbitrarily strong rescalings are allowed by potentials and the infimum is zero (not attained unless all operators are zero). The previous critical-minor argument, applied at minimum mean regardless of its sign, ensures that the denominator of a finite \(\nu\) divides the length of some critical cycle of length **at most the rank of the space**.

For a clean sharp example take the rank-\(d\) coordinate cycle \(E_{12},E_{23},\ldots,E_{d-1,d},p^{-1}E_{d1}\). Every proper subset admits a common lattice without rescaling, but the full cycle costs \(1/d\). Over \(\mathbb Q_p\) a **uniform** repair costs the whole integer 1; adjoining a root of \(X^d-p\) gives the exact fractional repair. If distinct rates \(b_i\) are allowed instead, the full region is the system of inequalities \(\sum_{i\in C}b_i\ge-\sum_{ij\in C}w_{ij}\) on the directed cycles; changing chart individually cannot avoid this constraint. The underlying archimedean concern remains: rational integral global traces and their height budgets are not erased by locally passing to ramified fields. This is a sharp depth/cost test for candidate coefficient data on [Scholze's geometric base](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=85), not a construction of absolute shtuka descent.

**What transfers.** In the tournament problem the two exceptional paths survive a ternary enlargement instead of tripling. In Collatz the additive carry must survive a scale change exactly rather than modulo a convenient base. In the arithmetic test the residual fractional cost survives a change of lattice and can only be altered by a genuine new arithmetic precision. An effective next move in all three is to keep that residual in the interface: try to preserve a primitive unit response on the path-packet boundary, a true synchronized cylinder rather than an orbit of related numbers, or a genuinely bounded mixed-trace section rather than a separate local normal form.

## Exact replay (each snippet is a JavaScript function body)

One-out-neighbor cuts (including a direct count check):
```js
function make(n,flip){let a=Array(n).fill(0),m=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,m++)if(flip>>m&1)a[j]|=1<<i;else a[i]|=1<<j;return a}
function counts(a){let n=a.length, f=(1<<n)-1,dp=Array.from({length:f+1},()=>Array(n).fill(0)),ds=Array.from({length:f+1},()=>Array(n).fill(0));for(let i=0;i<n;i++)dp[1<<i][i]=ds[1<<i][i]=1;for(let m=1;m<=f;m++)for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(!(m>>j&1)){if(a[i]>>j&1)dp[m|1<<j][j]+=dp[m][i];if(a[j]>>i&1)ds[m|1<<j][j]+=ds[m][i];}
let C=Array.from({length:n},()=>Array(n).fill(0)),h=dp[f].reduce((s,x)=>s+x);
for(let m=1;m<f;m++)for(let i=0;i<n;i++)for(let j=0;j<n;j++)C[i][j]+=dp[m][i]*ds[f^m][j];return {h,s:ds[f],C}}
function scan(mask){const a=make(4,mask),{h,s,C}=counts(a);let vec=s.map((x,j)=>2*x+2*C.reduce((sum,r)=>sum+r[j],0)),W=Array.from({length:5},()=>new Set()),witness={};for(let U=1;U<16;U++){
let seen=U;for(let k=0;k<4;k++)for(let j=0;j<4;j++)if(seen>>j&1)seen|=a[j];if(seen!==15)continue;
let h2=h,k=0;for(let i=0;i<4;i++)if(U>>i&1){k++;h2+=vec[i];for(let j=0;j<4;j++)if(U>>j&1)h2-=C[i][j];}
const full=[...a.map(row=>row|16),32,U]; // rows R beat v=4; v->w=5; w->R mask U, w loses v.
for(let i=0;i<4;i++)if(!(U>>i&1))full[i]|=32;
if(counts(full).h!==h2)throw Error("bad");
W[k].add(h2);(witness[h2]??=[]).push(U);
}
return {mask,h,s,C,vec,W:W.map(x=>[...x].sort((a,b)=>a-b)),witness}}
return [0,2,16,4].map(scan);
```

Balanced six-boards:
```js
function make(n,flip){let a=Array(n).fill(0),m=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,m++)if(flip>>m&1)a[j]|=1<<i;else a[i]|=1<<j;return a}
function counts(a){let n=a.length, f=(1<<n)-1,dp=Array.from({length:f+1},()=>Array(n).fill(0)),ds=Array.from({length:f+1},()=>Array(n).fill(0));for(let i=0;i<n;i++)dp[1<<i][i]=ds[1<<i][i]=1;for(let m=1;m<=f;m++)for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(!(m>>j&1)){if(a[i]>>j&1)dp[m|1<<j][j]+=dp[m][i];if(a[j]>>i&1)ds[m|1<<j][j]+=ds[m][i];}
let C=Array.from({length:n},()=>Array(n).fill(0)),h=dp[f].reduce((s,x)=>s+x);
for(let m=1;m<f;m++)for(let i=0;i<n;i++)for(let j=0;j<n;j++)C[i][j]+=dp[m][i]*ds[f^m][j];return {h,s:ds[f],C}}

function find(L,H){let ml=L?2:0,mh=H?2:0, a=[...make(3,ml),...make(3,mh).map(x=>x<<3)];const out={};
for(let t=0;t<512;t++){let b=[...a];for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(t>>(3*i+j)&1)b[i]|=1<<(3+j);else b[3+j]|=1<<i;let ds=b.map(x=>x.toString(2).replace(/0/g,"").length);if(ds.join("")!=="222333")continue;const h=counts(b).h;(out[h]??=[]).push(t);}
return out;} 
return [[true,true],[true,false],[false,true],[false,false]].map(([l,h])=>find(l,h));
```

Cross-scale Collatz receipts:
```js
let first={},times=[],T=x=>x%2?(3*x+1)/2:x/2;
for(let t=1;t<=18;t++){let n=2**t,C=Array(8).fill(0);for(let x=1;x<n;x+=2){let ys=Array.from({length:8},(_,i)=>x*3**i),alts=ys.map(n=>{let o=0;for(let j=0;j<t;j++){o+=n%2;n=T(n)}return {n,o}});for(let i=1;i<8;i++)if(alts[0].n===alts[i].n&&alts[0].o===alts[i].o+i){if(!first[i])first[i]=[t,x,alts[0]];C[i]++}}times.push([t,C]);}
return {first,times};
```
