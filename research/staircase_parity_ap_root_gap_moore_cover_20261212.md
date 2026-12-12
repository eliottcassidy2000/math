# A marked center, two staircase layers, and a uniform equal-power obstruction

**Proved.** A square L-border is an equivariant pair of staircase layers, with a single marked fixed cell. The corresponding centered arithmetic block has a different invariant after weighting: its unique positive balancing center in degree \(p\ge3\) stays in an explicitly bounded interval immediately below a noninteger offset. In particular **no positive rational arithmetic progression can realize the consecutive \(p\)-versus-\((p-1)\) balance in degree \(p\ge3\)**. Genuine distinct-base non-AP balances exist in degrees 3 through 7. Separately, the parity double cover gives an exact, but not planar-dual, bridge from \(K_5\) to a subdivision of \(K_{3,3}\).

**Literature and scope.** [Felten and Müller-Stach, Theorem 1 and Proposition 4](https://ems.press/content/serial-article-files/45539?nt=1) prove the full nonexistence statement for *all* integer block widths in degrees \(p\ge3\), and bound any hypothetical integral center with the same leading offset below. Their proof combines those analytic bounds with divisibility of the odd power sums and a final 2-adic valuation contradiction. The monic observation below transfers their full exclusion to positive rational step sizes as well. The calculation here is a short bound for the actual **real** root, records its next coefficient explicitly, and keeps the graph comparison and finite non-AP witness separate.

## 1. The L-border is two layers, with one center that cannot be paired

In positive coordinates grow the square from side \(m\) to side \(m+1\). The added L has two \(m\)-cell legs exchanged by transpose, plus a fixed corner. Growing the staircase through the antidiagonals \(i+j=m+1\) and \(i+j=m+2\) adds layers of lengths \(m\) and \(m+1\). Under transpose the odd-length layer has a single fixed cell and every other cell belongs to a swapped pair. Thus the two added sets are equivariantly bijective: match the corner to the fixed cell, order the \(m\) pairs lexicographically by their upper representatives, and send each such representative to the corresponding upper representative. Equivalently \((m+1)^2-m^2=T_{m+1}-T_{m-1}=2m+1\) with \(T_u=u(u+1)/2\).

This compares representations of the *added cells*, not adjacency or products. The fixed cell alternates its layer as \(m\) changes parity, so a marked step of size two keeps the same type. In the arithmetic model put weights at \(-m,\ldots,m\) about center \(b\), with the whole negative side including the center on the left. The reflection pairs \(j,-j\); the center has no partner. Define \(S_j=\sum_{i=1}^m i^j\). The difference of weighted sums in degree \(p\) is
\[
 D_p(b,m)=b^p-2\sum_{\substack{1\le j\le p\\ j\ {\rm odd}}}\binom pj b^{p-j}S_j.
\]
Only odd moments survive the pair subtraction. For a positive rational step \(d\) normalize the center by dividing by \(d\). The resulting equation is the same monic integer polynomial, so any rational center in normalized coordinates must be integral. In degree 1 the start is \(m^2\), and in degree 2 it is \(2m^2+m\), both multiplied by \(d\) in original coordinates. These recover \(1+2=3\), \(4+5+6=7+8\), \(3^2+4^2=5^2\), and \(10^2+11^2+12^2=13^2+14^2\).

## 2. An explicit root gap in every degree

Write \(B=pm(m+1)\) and
\[
 \eta=\frac{(p-1)(p-2)}{12p}=\frac{p-3}{12}+\frac1{6p}.
\]
After division by \(b^{p-1}\), the equation for \(b>0\) becomes
\[
 b-B=\sum_{\substack{j\ge3\\ j\ {\rm odd}}}2\binom pj S_j b^{1-j}.
\]
The left side increases strictly and the right side decreases strictly; at \(b=B\) the right side is positive and it tends to zero at infinity. Thus there is a unique positive root \(b=B+\delta\). The first term of the right side at \(B\) is \(\eta\), since \(S_3=S_1^2\). For \(b\ge B\) the ratio between consecutive nonzero terms is bounded by
\[
 \frac{p^2 m^2}{(j+1)(j+2)b^2}\le u:=\frac1{20(m+1)^2}.
\]
Here use \(S_{j+2}\le m^2 S_j\). This gives \(\delta\le\eta/(1-u)\). More sharply **\(0<\delta<\eta\)**: for \(p=3,4\) there is just the first term, which strictly decreases. For \(p\ge5\), at \(b=B+\eta\) the right side is at most \(\eta(1+\eta/B)^{-2}/(1-u)<\eta\). The strict inequality follows from \(2\eta/B\ge(2/25)/(m+1)^2\) and \(u/(1-u)\le(4/79)/(m+1)^2\). Thus the graph crosses before \(\delta=\eta\).

The first term gives the matching lower estimate \(\delta\ge\eta(1+\delta/B)^{-2}\ge\eta(1-2\delta/B)\). Therefore
\[
 0<\eta-\delta < \frac{2\eta^2}{B}\le \frac{p}{72m(m+1)}<\frac{p}{60m(m+1)}.
\]
This sharpens the qualitative large-\(m\) obstruction in the [concurrent centered-block note](https://github.com/eliottcassidy2000/abstract-structures/commit/0e91f74a5d5aa6a7c6fd7dc64c15008cb3eca117) in an explicit direction:

* For \(3\le p\le14\), \(\eta<1\), so the root is always between \(B\) and \(B+1\).
* For **every \(p\ge3\)** the distance from \(\eta\) to the integer immediately below it is at least \(1/(6p)\). If \(m\ge p/3\), the bound above is at most \(3/(20p)<1/(6p)\). Hence \(b\) cannot be integral. In particular \(m=p-1\), the exact term-count ladder with exponent \(p\), never balances at positive rational equal spacing.
* If \(p\not\equiv3\bmod12\), that downward distance is at least \(1/12\). The smaller sufficient condition \(m(m+1)\ge p/5\) already excludes a rational balance.


For fixed \(p\) one can also determine the next coefficient. Put \(K=m(m+1)\). The degree-five term uses \(S_5=K^2(2K-1)/12\), and all degree-seven and higher terms are \(O_p(K^{-2})\) after dividing by \(b^{p-1}\). Since \(\delta=\eta+O_p(K^{-1})\), expansion of the degree-three and degree-five contributions yields
\[
 \delta
 =\eta+\frac{\binom p5/(3p^4)-2\eta^2/p}{K}+O_p(K^{-2})
 =\eta-\frac{(p-1)(p-2)(2p^2-4p-1)}{180p^3K}+O_p(K^{-2}).
\]
As usual \(\binom p5=0\) for \(p<5\). The coefficient is negative for every \(p\ge3\).

The elementary estimate alone does not exclude all small \(m\) at arbitrary large \(p\); the cited theorem does. An exact integer replay of the complement \(m<p/3\) for \(3\le p\le100\) finds no root in its 1,617 parameter pairs; this is finite evidence only.

## 3. Distinct bases do balance after moving off the AP

The entries in each row are disjoint and positive; raise every entry to the listed power and compare the two sums. These were found by matching subset sums, not inferred from reflection, and their scaled copies give identities in the same degree.

| \(p\) | \(p\) left bases | \(p-1\) right bases | common sum |
|---:|---|---|---:|
| 3 | 1, 3, 17 | 13, 14 | 4941 |
| 4 | 1, 2, 5, 24 | 11, 17, 22 | 332418 |
| 5 | 1, 2, 3, 12, 33 | 5, 20, 26, 30 | 39384501 |
| 6 | 1, 3, 7, 16, 18, 26 | 2, 9, 11, 22, 25 | 359823595 |
| 7 | 1, 2, 7, 11, 21, 24, 27 | 3, 6, 16, 18, 22, 28 | 16868224011 |

These neither assert an all-exponent family nor give a generating rule in the exponent. Already the quartic of the concurrent note achieves a smaller maximum base.

## 4. A literal parity map from cliques and Moore rings

A graph's parity double cover gives each \(v\) two copies \(v_L,v_R\) and sends an edge \(u-v\) to both cross-sheet edges. A walk switches sheets at every step. Thus an even cycle lifts to two copies and an odd cycle \(C_{2r+1}\) lifts to a connected even \(C_{4r+2}\). The odd base is degree-two Moore at diameter \(r\); the lift is short of the degree-two Moore bound by exactly one. The [older marked ternary cover and Berggren address dictionary](https://github.com/eliottcassidy2000/math/blob/1f5915af62a45bb088971e49bff84a6009b18877/05-knowledge/results/nested_bucket_ternary_moore_cover_berggren_20261208.md) makes the contrast literal: an odd three-sheet connected cover preserves the Moore property, and its three branch addresses are not three graph neighbors.

For \(K_n\) the parity cover has all edges \(i_L-j_R\) except the matching \(i=j\). At \(n=4\) this is the cube: label the even vertices of the three-cube and give their respective antipodes the same labels in the odd part. At \(n=5\), use left branch labels \(0,1,2\) and right branch labels \(0,3,4\). All \(K_{3,3}\) branch edges are present except \(0_L-0_R\); replace it by \(0_L-1_R-3_L-0_R\). The intermediate vertices are distinct and not branches, so this is an explicit subdivision. The threshold is sharp, since smaller covers embed in the cube. This is a relation by a parity lift and subgraph, **not** a planar duality. Applied to tournament shadows it ignores orientations. Even when arcs are retained, bipartiteness of the lift does not preserve a tournament's odd directed cycles at the same length.

This lift also does not transfer a Hadwiger–Nelson lower bound: aside from being bipartite, the \(K_5\) cover contains \(K_{2,3}\), which cannot be a unit-distance graph on distinct plane points (two unit circles have at most two common points). For a directed functional graph such as Collatz one can label each edge by a bit and switch sheets by that bit. A closed orbit lifts to one doubled orbit iff the sum of its edge bits is odd; this follows just by composing the sheet changes. The bit choice matters: on \(1\to4\to2\to1\), the odd-source bit doubles the orbit, while the even-source bit splits it. This detects a parity of a *known* orbit, not the existence of a descent or the termination of all trajectories.

## Replay

All scan decisions are BigInt. The bounded subset-sum searches use exact JavaScript integer arithmetic in the displayed ranges (the largest search sum is less than \(2^{53}\)).

```js
// q=P above, m=short block length; start a=b-m
function diff(p,m,b){const q=BigInt(p);let z=b**q;for(let j=1n;j<=BigInt(m);j++)z+=(b-j)**q-(b+j)**q;return z;}
let small=0, roots=[];
for(let p=3;p<=100;p++)for(let m=1;3*m<p;m++){
 const B=BigInt(p*m*(m+1));let b=B+1n;
 while(true){const z=diff(p,m,b);if(z===0n)roots.push([p,m,Number(b-BigInt(m))]);if(z>=0n)break;b++;}
 small++;
}
function find(p,N){
 const pw=Array.from({length:N+1},(_,a)=>a**p), all=[];
 function combos(k,next,s,z,f){
   if(!k)return f(s,z);
   for(let i=next;i<=N-k+1;i++)if(combos(k-1,i+1,s+pw[i],[...z,i],f))return true;
   return false;
 }
 const map=new Map;
 combos(p-1,1,0,[],(s,z)=>{const a=map.get(s);if(a)a.push(z);else map.set(s,[z]);return false;});
 let out;
 combos(p,1,0,[],(s,z)=>{for(const v of map.get(s)??[])if(v.every(j=>!z.includes(j))){out=[z,v,s];return true;}return false;});
 return out;
}
print({small,roots,examples:[find(3,25),find(4,32),find(5,42),find(6,26),find(7,28)]});
```

## Addendum: the degree-eight rung and its two exact minima

The earlier [diagonal minima ledger through degree seven](https://github.com/eliottcassidy2000/math/blob/1f5915af62a45bb088971e49bff84a6009b18877/05-knowledge/results/equal_powers_diagonal_minima_and_tangent_quartics_20261209.md) finds smaller witnesses in those degrees and a rational quartic family. Its all-distinct lane extends one rung:
\[
 2^8+5^8+9^8+11^8+15^8+16^8+22^8+24^8
 =1^8+6^8+7^8+14^8+17^8+18^8+25^8
 =172066842116 .
\]
The maximum base **25** and the common sum **172066842116** are both global minima among positive distinct bases for this \(8\)-versus-\(7\) problem. The exhaustive check finds no disjoint pairing with all bases at most 24 and exactly two with bases at most 25; the displayed one has the smaller sum, uniquely up to order. Since \(26^8=208827064576\) is greater than that sum, no candidate with larger base can beat it. Every candidate considered uses 15 distinct labels, and hence in particular these computations do not address the repetitions-allowed minimum. A separate exact chart through maximum base 27 found no all-distinct \(9\)-versus-\(8\) identity there; this is a lower bound on that maximum base, not a degree-nine nonexistence result.

```js
function diag(p,N,{min=false,mod=1,res=0}={}){
 const pw=Array.from({length:N+1},(_,a)=>a**p),idx=new Map();
 if(!Number.isSafeInteger(p*pw[N]))throw Error("unsafe");
 const visit=(k,i,s,mask,f)=>{if(k===0)return f(s,mask);for(let j=i;j<=N-k+1;j++)if(visit(k-1,j+1,s+pw[j],mask|(1<<(j-1)),f))return true;return false;};
 visit(p-1,1,0,0,(s,m)=>{if(s%mod!==res)return false;const x=idx.get(s);if(x===undefined)idx.set(s,m);else if(typeof x==="number")idx.set(s,[x,m]);else x.push(m);return false;});
 const unpack=m=>Array.from({length:N},(_,i)=>i+1).filter(i=>m&(1<<(i-1)));
 let ans=null,count=0,ties=0;
 visit(p,1,0,0,(s,m)=>{let x=idx.get(s);if(x===undefined)return false;if(typeof x==="number")x=[x];for(const t of x)if(!(t&m)){count++;if(!ans||s<ans[2]){ans=[unpack(m),unpack(t),s];ties=1;}else if(s===ans[2])ties++;if(!min)return true;}return false;});
 return {p,N,mod,res,count,ties,ans};
}
const low=diag(8,24,{min:true}), high=diag(8,25,{min:true});
if(low.count!==0||high.count!==2||high.ties!==1||high.ans[2]!==172066842116||26**8<=high.ans[2])throw Error("degree 8");
for(let r=0;r<11;r++)if(diag(9,27,{mod:11,res:r}).ans)throw Error("degree 9");
```
