# Global four-read optimum on the five-leaf broadcast tree

This closes the optimization left open in [the unequal-path policy calculation](https://github.com/eliottcassidy2000/math/blob/d854ce2f158bf8e75bb6914559b65eaeadf8ba12/research/tree-broadcast-four-read-unequal-path-gain-optimum.md). The fair binary root has two identical sibling pairs A,B, each with fork correlation r and terminal correlation s, and one singleton C of root correlation c. All correlations lie in [0,1]. Write L=rs, u=s², p=(1+u)/2, M=L/p, and c0=(M−L)/(1−ML) (use continuity at degenerate endpoints).

The global optimal policy always reads A1,B1,C, then finishes the pair whose first reported sign agrees with C if A1 and B1 disagree; if they agree, either pair can be finished. No other adaptive policy on this five-leaf tree can do better. The exact gain over the best fixed four reads is
```
c(u−L²)/4              if 0≤c≤c0,
(L−c)(1−p)/4           if c0≤c≤L,
0                       if L≤c≤1.
```
Consequently the previously computed peak (3−2√2)/(6√3) is the global adaptive gain maximum for this parameterized tree, not merely the maximum of the original policy. Likewise the prior uniform-edge optimum at ρ+2ρ³=1 is globally optimal on that shape.

## Exchange argument: the singleton is always free to include

A completed pair agreeing gives a reliable sign of strength M, and a disagreeing pair gives no information. Suppose three reads have already been taken without C. These are a complete pair and one report from the other pair, say B1. Reading B2 never increases Bayes success conditionally on these three reports. If the completed pair disagreed, B2 can retain the B1 sign or make it a tie, but cannot reverse the winning sign. If it agreed, its strength M≥L dominates the present B1 report; once B2 is read, the other pair can either supply the same strength M or none, so again the already optimal sign stays optimal (possibly with a tie). If one of the reports has zero probability the corresponding comparison is vacuous. Using C instead as the last read is therefore weakly better, since an extra observation cannot hurt. Repeat on every branch where C would have been omitted. Any policy using fewer than four reads can first be padded at no loss. Randomized policies cannot improve a maximum over deterministic policies.

After the exchange, a four-read transcript necessarily contains C, at least one leaf of each pair, and one pair mate. By exchangeability within either pair assume its first read is the named starter. The reads A1,B1,C may then be acquired in advance: simulate the original policy, supplying a stored starter/singleton whenever requested; when it asks for a mate, take that single additional read. The choice of mate was based on a subset of the three now-known signs. This proves that optimizing the final mate after all three signs is globally sufficient, not just within policies with a particular initial order.

## Which pair to finish

When the starters agree the two choices are symmetric. Otherwise by symmetry set A1=+, B1=−, C=+. Compare the root likelihood differences on the two possible outputs of the last read. Let X=M−L and Y=c(1−ML). Up to the same positive factor, finishing A rather than B changes the sum of absolute likelihood differences by
```
p (|X+Y|−|Y−X|) + (1−p)(|c−L|−(c+L))
 = 2[p min(X,Y) − (1−p) min(c,L)] ≥ 0.
```
The inequality follows from pX=(1−p)L and pY=c(p−L²)≥c(1−p), using u≥L². So on disagreement finishing the pair aligned with C is optimal.

For c≤L the original policy from the source is just as good when the starters agree: under agreement replacing B2 by C can flip a decision only if c>L (when the first pair disagrees) or c>(M+L)/(1+ML) (when it agrees). Thus on this range the source's fixed-bank comparison gives the first two pieces. For c≥L the advantage is zero: on a disagreement between A1 and B1, the choice of aligned mate has the same success as a fixed mate, because then both minima in the displayed comparison have saturated (c≥L≥c0). On starter agreement the mates were already symmetric. The optimal policy is therefore equivalent in Bayes success to a fixed four-bank in this range. This yields the third piece and shows that the source's maximum lies in the globally optimal range.

This proof concerns the stated symmetric pair shape and unequal singleton path only; it does not assert optimality of that shape among arbitrary trees or of the policy for heterogeneous sibling pairs.
