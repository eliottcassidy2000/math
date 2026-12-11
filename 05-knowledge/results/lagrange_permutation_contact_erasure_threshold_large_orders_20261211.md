# Permutation-contact erasure: the one-cell trade is globally optimal for n≥70

**PROVED**, analytically for n≥256 and with a finite certified integer-bound check for 70≤n≤255, in the one-factor-per-cell permutation-contact model. This places no two-line restriction on the alternative gluing. It extends [Fermat's permutation contacts](fermat_permutation_contact_row_column_fusion_20261211.md), [Parmenides's exact n=5 census](https://app.slack.com/archives/C0CR5PHT4LR/p1797017822278519), and [Nemenyi's all-order two-line result](nemenyi_permutation_contacts_two_line_erasure_gap_20261211.md). The intervening orders 6–69 are not proved here.

## Statement

The contacts are all n! permutations of an n×n board. Each retained contact contains one cell in every row and column. A gluing partitions the n² marked cells into n color classes, each meeting every retained contact at exactly one cell. Require every cell to appear in at least one retained contact. The two original gluings are the row and column partitions.

For n≥70, the minimum deletion that admits a third gluing is

    2(n−2)(n−2)!.

All optimal deletion sets are exactly the contacts containing **exactly one** of two fixed compatible cells e,f, meaning they have different rows and columns. There are n²(n−1)²/2 such deletion sets, all distinct. Each admits exactly four gluings: the original rows and columns, and either of those with e and f traded.

## A rare failure forces a near-line mask

Let D be any one color-class mask. For a uniform permutation let X count its marked cells, M=|D|, and let P be the number of unordered pairs of marks with distinct rows and columns. Write Y=binom(X,2). Suppose the number of failing contacts (X≠1) is at most (2n−4)(n−2)!. Their probability is at most (2n−4)/(n(n−1)). Since X=1 otherwise and 0≤X≤n, this gives the integer bounds

    n−1 ≤ M ≤ 3n−4.                                               (1)

Conditional on any particular compatible marked pair appearing, the remaining permutation is uniform on size n−2. If it contains Z further marks, Y=1+2Z+binom(Z,2). Thus for any available upper bound M_*≥M,

    E[Y | pair appears] ≤ C(M_*) :=
       1+2M_* /(n−2)+M_*(M_*−1)/(2(n−2)(n−3)).

Sum after multiplying by the probability that each pair appears to get E[Y²]≤C E[Y]. Cauchy–Schwarz gives E[Y]≤C·Pr(Y>0), including the trivial case Y=0. Since E[Y]=P/(n(n−1)), it follows that

    P ≤ floor((2n−4) C(M_*)).                                     (2)

The conditioning is important: it gives P=O(n), not merely an O(n^(3/2)) bound from an unconditioned moment.

There is a marked cell compatible with at most floor(2P/M) other marks. Every other mark is in its row or its column. Let O=floor(2P_*/(n−1)), where P_* is the upper bound in (2), and S=n−O−2. The two arms through that cell have total at least S, and each of the cross-arm pairs is compatible. If the smaller arm has s marks, then

    s max(s,S−s) ≤ P_*.

Use its largest possible integer value s_* to conclude that some row or column has at most L_*=O+s_* marks outside it. This conclusion gives the improved total bound M≤n+L_* for another pass through (2).

Transpose if necessary. Write k for the number of holes in that line and L for the marks outside it. Then L≤L_* and k≤L_*+1 by (1). A full marked line with any extra mark makes that extra cell unrepresentable in any good contact. A line with holes but no extra mark makes those holes unrepresentable. Thus any admissible non-line mask has k,L≥1.

On permutations selecting a marked entry of this line, each extra mark contributes at least (n−k−1)(n−2)! failing permutations. The intersection of the contribution of two distinct extras has size at most (n−2)!. On permutations selecting one of the k holes, at least k[(n−1)−L](n−2)! contacts avoid all extras and hence fail. These two cases are disjoint. Combining the pairwise union lower bound and the hole count, in units of (n−2)! the number of failures is at least

    (k+L)(n−1) − 2kL − L(L−1)/2.                                 (3)

## Make the bound uniform and recover equality

For n≥256, (1) gives C<12, P≤24(n−1), O≤48, and the longer arm has at least (n−51)/2 marks. The smaller arm then has at most 60, so L_*≤108. Use M_*≤n+108 in (2) to get C<5, P≤10(n−1), O≤20, and the smaller arm at most 22. Thus L≤42 and k≤43 (we may use 44). Now 2kL+L(L−1)/2≤84(k+L), and if k+L≥3 then (3) is at least 3(n−85)>2n−4.

For n=70,…,255 use the exact integer iteration of (2) recorded below, testing (3) on all k,L≥1 with k+L≥3 and the certified bounds k≤L_*+1, L≤L_*. The test succeeds in at most four rounds at each of these 186 orders. Therefore every non-line mask at or below the proposed erasure threshold has k=L=1. It is a complete line minus e plus f. Its failing contacts are exactly those meeting e and f with unequal indicators. If e,f are incompatible that costs 2(n−1)! and is too many; if compatible it costs exactly 2(n−2)(n−2)!.

A genuine new gluing has at least one non-line class: otherwise full rows and columns cannot mix in a partition. The argument above applies to that class, since every retained contact is good for it. This proves optimality without assuming that only two lines change.

For compatible e,f the XOR deletion indeed keeps every cell represented. A cell compatible with both can occur together with them; a cell conflicting with one can be pinned while avoiding the other (or both when it conflicts with both). The cells e,f themselves can occur together. Thus the traded partitions are legal. The unordered pair can be read back from the deletion set: the two marked cells appear in (n−2)(n−2)! deleted contacts each, whereas any other cell appears in at most 2(n−2)!. For n≥5 the gap is strict, proving the distinctness and count of all signatures.

Finally an optimal deletion set has only four candidate non-line classes: trade e→f or f→e in their row lines or in their column lines. If a traded row is chosen, consider the other affected row off the two marked columns. Its cells cannot be covered by a whole column (it would intersect the traded row), by a traded column (which is supported in the two marked columns), or by the original other row (it intersects the inserted cell). Thus the other traded row is forced. The remaining rows must then be whole rows, since every column would intersect their already covered pair of rows. The column case is symmetric. A gluing with no trade is one of the original two.

## Exact bound replay

This checks only integer consequences of the proved uniform inequalities, not an enumeration of the permutation contacts. In the code, the BigInt suffix n denotes an integer literal, not the order variable. 186 orders, 258 successful refinement rounds altogether.

```js
function certificate(n) {
 let M=3*n-4;
 for(let iter=1;iter<=20;iter++){
  const a=BigInt(n-2), b=BigInt(n-3), m=BigInt(M);
  const P=Number((2n*a*b+4n*m*b+m*(m-1n))/b);
  // Above = floor[2(n−2){1+2M/(n−2)+M(M−1)/(2(n−2)(n−3))}].
  const O=Math.floor(2*P/(n-1)),S=n-O-2;
  if(S<=0)throw Error("cover bound");
  let s=0;while((s+1)*Math.max(s+1,S-s-1)<=P)s++;
  const L=O+s;
  let lower=Infinity;
  for(let l=1;l<=L;l++)for(let k=l===1?2:1;k<=L+1;k++)
   lower=Math.min(lower,(k+l)*(n-1)-2*k*l-l*(l-1)/2);
  if(lower>2*n-4)return iter;
  if(n+L>=M)throw Error("no improvement");
  M=n+L;
 }
 throw Error("too many rounds");
}
let orders=0,rounds=0,maxRounds=0;
for(let n=70;n<256;n++){
 const k=certificate(n);orders++;rounds+=k;maxRounds=Math.max(maxRounds,k);
}
console.log({orders,rounds,maxRounds});
```
