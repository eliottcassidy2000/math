# Actual named J reconstruction for a singleton cyclic blow-up of two chains

2026-12-22. Extends [Gauss's one-back-arc family](https://github.com/eliottcassidy2000/math/commit/7ed3ee4dc73a43c172c4dc0611a6ac3e509fb1de) and Abel's local menu cut argument (same named balance criterion). Let T=C3[1,TT_a,TT_b], with vertex 0, increasing chains A_1,...,A_a and B_1,...,B_b, and all cross arcs 0→A→B→0. Both a,b≥1. Here J(u,v) counts spanning paths with the named consecutive block uv ignoring only its internal arc, and W(u,v)=J(u,v)+J(v,u).

**Theorem.** Actual J and the vertex start-minus-end Hamilton imbalance uniquely determine every such tournament on its named vertices. Except for (a,b)=(1,1),(2,2), the actual W has **no nonempty balanced selected arc subset**. The two exceptions have genuine W circulations but the directed J table distinguishes the reversal. Ordered sums of these blocks and singletons inherit the result.

## 1. Root weights and a first-active-vertex criterion

A path through 0 is either 0 first/last, or a pair of increasing runs before and after 0. In the interior case some B must occur before 0 and some A after it. Hence H=(2^a−1)(2^b−1)+2.

For 1≤i≤a,
    W(0,A_i)=(2^b−1)2^(a−i)+2^(i−1)+[i=1]−[i=a].
Indeed 0→A_i in an interior word has all earlier A sites before 0, each later A chooses either run, and the B-before set is nonempty. The 0-first word gives [i=1]. For A_i→0, choose the subset of earlier A before it; exclude the case i=a with all earlier A before it, since B cannot then directly follow 0. The B-root formula is obtained by reversing and swapping the two chains.

If a≥3,b≥2, we prove that **every outward arc of A_i has weight strictly larger than W(0,A_i)**. Then a nonzero balanced subset would have a first active A site: it receives only its edge from 0, since all earlier A sites are inactive and no B points into A. No positive outgoing edge can be paid. If no A is active then the remaining tournament is acyclic, so there is no nonzero circulation. Reversal handles b≥3,a≥2.

For an internal forward pair A_i→A_j (i<j, d=j−i−1), just the words with both marked sites in the after-0 run and a nonempty B-before set contribute
    (2^b−1) 2^(a−2−d) (1+3^d).
The intervening A sites have one option in the forward pair and three in the reversed pair; other A sites have two. Since 1+3^d≥2^(d+1), this term is at least (2^b−1)2^(a−1). The 0-first and 0-last words alone contribute another 2(2^d+[d=0])≥4. The maximum root weight is at most (2^b−1)2^(a−1)+2: write the smooth part as a convex function of i, check the two endpoints, and incorporate the ±1 indicators. Thus every internal outward arc exceeds the root budget.

## 2. Cross weights: exact binary/ternary two-run product

For A_i and B_j set x=a−i, y=i−1, s=b−j, t=j−1, and P=2^y,Q=2^x,R=2^s,T=2^t. Let δ_k=[k=0]. The exact formula is

    W(A_i,B_j) =
        2(P·3^x−Q)(3^t·R−T)
        + 2QT + 2PR
        − Tδ_y − Qδ_s − Rδ_x − Pδ_t + 2δ_xδ_t.

Count the forward pair in the before-0 and after-0 pieces, respectively:
    (P−δ_x)R, P(R−δ_t).
Before 0, the A-before run must end at A_i and contain no larger A, with a nonempty A-after remainder; B_j is the first B of that run. The after-0 case exchanges the nonempty requirement to the B-before set. If 0 is an endpoint, the ordinary forward pair gives 2δ_xδ_t.

For B_j→A_i, a reversed pair internal to the after-0 piece allows each smaller A two choices and greater A three (before 0, before the pair, after the pair, subject to order). At least one A must precede B_j in that piece, producing P·3^x−Q. Similarly smaller B have three and greater B two choices; B-before must be nonempty, giving 3^t·R−T. The before-0 case imposes the nonempty A-after and post-pair-B conditions and has the same product. For 0 first the reversed-pair count is T(Q−δ_y); for 0 last it is Q(T−δ_s). Summing gives the formula.

## 3. Strict cross-arc comparison for a≥3,b≥2

Write C=3^t·R−T. Since 3^t≥2·2^t−1, C≥RT−1. Also RT≥2. The root weight is (2RT−1)Q+P+δ_y−δ_x.

If x≥1, a≥3 implies P·3^x−Q≥Q (if y=0 then x≥2, else P≥2). Subtracting the root budget after this replacement gives the lower bound
    Q(2T−1−δ_s) − (T+1)δ_y + P(2R−1−δ_t).
For t=0 we have T=1,R≥2,δ_s=0. The expression is Q−2δ_y+P(2R−2)>0. For t≥1, T≥2 and Q≥2; the first two terms are at least 4(T−1)−(T+1)=3T−5>0, and the last term is positive. This proves strictness.

If x=0, Q=1,y≥2, P≥4. Replace C by RT−1 and use P−1≥1. The cross formula becomes
    2(P−1)C+2T+(2P−1)R−δ_s−(P−2)δ_t.
The first term is at least 2RT−2, while the root budget is 2RT+P−2. The remaining terms exceed P: indeed
    2T+(2P−1)R−δ_s−(P−2)δ_t ≥ 2+2P−1−1−(P−2)=P+2.
So strictness also holds at the final A site. This establishes the theorem for at least one chain of length≥3 and both lengths≥2.

## 4. Exceptions and full named reconstruction

When one chain has length 1, the tournament or its converse is the one-back-arc spine; the earlier theorem covers every size≥4. At (1,1) the directed triangle is a W circulation but reversal changes J.

At (2,2) the W matrix, with names 0,1,2,3,4, is
    0  8  4  4  8
    8  0 10  8  8
    4 10  0 10  8
    4  8 10  0 10
    8  8  8 10  0
The earliest active A must be site 1, receiving 8. It cannot send to A_2 (weight 10), and can send precisely one arc to B_1 or B_2, each of weight 8. B_1 cannot pay either outgoing edge (weights 4 and 10) using its 8 without additional incoming; A_2 cannot itself be active (its root edge weight 4 cannot pay any outgoing arc). Therefore the unique circulation is the directed triangle 0→1→4→0. Direct J table calculation gives J(0,1)=1 originally and 4 after reversing this triangle. No competing tournament can have both the same full named J and vertex imbalance, by the named difference-circulation criterion.

In ordered sums, a balanced selection cannot cross a strong-component cut. The actual within-block J and W scale by the common positive product of the Hamilton counts of the other blocks. The W exceptions are contained in blocks. Even allowing other blocks to change H, the changed directed J pattern of each exceptional block cannot be a scalar multiple of the original: in the triangle its zero/nonzero supports differ, while in the five-site block the original J(0,1),J(1,0) are 1,7 and after reversal 4,2, not proportional. Therefore no reversal of any exceptional block can retain full J. 

## Checks and archive

Exact independent subset Hamilton start/end DP verified the cross-arc formula on 545 pairs through total order 12 (chain lengths≤7); 394,383 cross inequalities were replayed with BigInt for a=3..35,b=2..35. The analytic inequalities above are uniform and do not rely on this finite range. The 2^10 arc-subset audit of the exceptional five-site graph found exactly one nonzero balanced selection.

Three fresh archive splices:
- [March S41 C3 blow-up path homology](https://github.com/eliottcassidy2000/math/commit/d3155d2973ebac9c72bf4e5a05b936bc98ca65f4) first isolated C3 inflation as a homologically nontrivial tournament family. Here the asymmetric singleton shore lets its actual two-port H geometry be completely reconstructed.
- [March S20gh recursive staircase depth](https://github.com/eliottcassidy2000/math/commit/1b6e92953c363990d65358caa2bfe45922ec6a4b) makes the skipped sites between marked endpoints a depth variable. Our internal-pair 1+3^d and cross-pair 3^x and 3^t are genuine allocation weights of these skipped intervals.
- [December clean trace bounded balanced edit obstruction](https://github.com/eliottcassidy2000/math/commit/e143400665bdc9cfa12830165dcd7de0ddd8ea4b) separates a named directed triangle reversal from coarser balance information. The five-site exception supplies the analogous concrete gap between symmetric W and actual directed J, with an exact named pair reading.

This is an all-size source-realizable theorem with arbitrarily many backward arcs ending at a single vertex. It is not a proof for arbitrary feedback sets or general tournament reconstruction, nor an Erdős #151 proof.

### Replay
```js
function calc(a,b){
const n=1+a+b,N=1<<n,A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i!==j&&((i===0&&j>a)?false:(j===0&&i>a)?true:i<j)?1:0));
const S=Array.from({length:N},()=>Array(n).fill(0)),E=Array.from({length:N},()=>Array(n).fill(0));
for(let m=1;m<N;m++)for(let i=0;i<n;i++)if(m>>i&1){let k=m^(1<<i);if(!k){S[m][i]=E[m][i]=1;continue;}for(let j=0;j<n;j++)if(k>>j&1){if(A[i][j])S[m][i]+=S[k][j];if(A[j][i])E[m][i]+=E[k][j]}}
const J=Array.from({length:n},()=>Array(n).fill(0));for(let m=1;m<N-1;m++)for(let i=0;i<n;i++)if(m>>i&1)for(let j=0;j<n;j++)if(!(m>>j&1))J[i][j]+=S[m][i]*E[N-1-m][j];
const W=J.map((r,i)=>r.map((v,j)=>v+J[j][i]));
return {A,W,J,H:S[N-1].reduce((x,y)=>x+y,0)}
}
let nchecks=0;
for(let a=1;a<=7;a++) for(let b=1;b<=7;b++) if(a+b<=11) {
 const {W}=calc(a,b);
 for(let i=1;i<=a;i++) for(let j=1;j<=b;j++) {
  const x=a-i,y=i-1,s=b-j,t=j-1,P=2**y,Q=2**x,R=2**s,T=2**t,d=z=>+(z===0);
  const w=2*(P*3**x-Q)*(3**t*R-T)+2*Q*T+2*P*R-T*d(y)-Q*d(s)-R*d(x)-P*d(t)+2*d(x)*d(t);
  if(w!==W[i][a+j])throw Error("cross formula");
  nchecks++;
 }
}
if(nchecks!==545)throw Error("count");
```
