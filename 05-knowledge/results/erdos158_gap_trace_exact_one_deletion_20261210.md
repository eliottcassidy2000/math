# One deletion makes every fixed-gap trace lower the sum-representation cap

For a set \(A\) with at most \(R\) unordered representations per sum, count diagonals \(a+a\) as one representation. Write
\[
 T_d=\{a\in A:a+d\in A\}\qquad(d\ge1).
\]
**Theorem.** For each \(d\), removing at most one point from the entire \(T_d\) makes it a \(B_2[R-1]\) set. In particular for the [two-representation problem](https://conjectures.io/problems/erdos158-erdos-158), every fixed-gap trace is already Sidon except for at most one removable point. No prefix-wise greedy loss is necessary. The exceptional point is needed exactly when \(A\) contains a length-\(2R\) progression of difference \(d\), and such a progression is unique for that \(d\).

## Cross-lifting through the two gap copies

Suppose a sum \(s\) has \(r\) representations in \(T_d\), and let \(S\) be the set of all their endpoints. Reflection \(x\mapsto s-x\) permutes \(S\), and \(m=|S|=2r-\mathbf1_{s/2\in T_d}\). Because \(S\cup(S+d)\subset A\), every \(x\in S\) lifts to the unordered pair \(\{x,s+d-x\}\) in \(A\).

Two indices report the same pair exactly when they are related by \(x\mapsto s+d-x\). The eligible indices for any such coincidence are precisely \(x\in S\cap(S+d)\), by the symmetry of \(S\). Let \(c\) be the number of maximal \(d\)-chains in \(S\), so \(|S\cap(S+d)|=m-c\), and let \(f\in\{0,1\}\) say whether the reflected midpoint belongs to that intersection. Thus the number of distinct lifted representations is exactly
\[
 m-(m-c-f)/2=(m+c+f)/2.
\]

Since \(c\ge1\), a nondiagonal sum with \(r\ge R\) is impossible. A diagonal sum with \(r=R\) requires \(m=2R-1\) and \(c+f=1\), hence \(S\) is one consecutive \(d\)-chain. Its union with its translate is a length-\(2R\) progression. Conversely a length-\(2R\) progression in \(A\) gives a length-\((2R-1)\) progression in \(T_d\) with a center sum of multiplicity \(R\).

To see uniqueness, suppose a centrally symmetric set \(P\) of size \(2R\) occurs at two distinct translations, subtract the first translation and write the second as \(+e\), \(e>0\). Apply the same cross-lift count to \(P\cup(P+e)\), with \(e\) in place of \(d\) and the midpoint sum of \(P\) in place of \(s\). It gives at least \(R+1\) representations, a contradiction. In particular equal-step length-\(2R\) progressions cannot occur twice. The unique exceptional center sum in \(T_d\) is destroyed by removing its middle point. The argument also proves there cannot be two translates of a nondegenerate additive rectangle with fixed unordered side lengths in a \(B_2[2]\) set.

## Consequences for the gap program

For any finite family of \(L\) marked gaps, the corresponding near-Sidon traces can be made honest Sidon simultaneously by removing at most \(L\) points from the original set (one marked start per gap suffices; removals cannot create representations). This strengthens the local input to [the common-scale dyadic argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796891212585509). It does not replace the long-gap estimate required for #158.

For a finite board \(A\), let \(R_{\rm off}\) count sums with two off-diagonal representations and \(R_{\rm diag}\) sums with a diagonal and an off-diagonal representation. At \(R=2\) there is also the exact gap-pair identity
\[
 \sum_{d>0}\binom{|T_d|}{2}=2R_{\rm off}+R_{\rm diag}.
\]
Two distinct starts at fixed gap \(d\) give an additive rectangle; swapping its two different side gaps gives the only second description. Equal side gaps give the three-point progression, whose middle point is the diagonal representation and which is counted only once. Conversely sorting the endpoints of any repeated sum gives one of these two descriptions. Thus the off-diagonal gap-pair graph is simple when its edge labels are the unordered pair of side lengths. The progression loops are the exact exceptional case for the one-deletion rule.
