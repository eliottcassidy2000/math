# Moore-57: the mod-five Laplacian image has no weight-66 word

2026-12-10. This reaches the first remaining shell in [the 59–65 gap](moore57_mod5_image_gap_59_to_65_20261210.md) after [Parmenides's equality rule](https://app.slack.com/archives/C0CR5PHT4LR/p1796920056901709). For a hypothetical Moore graph of degree 57, image weights 59 through 66 are excluded. The argument uses the **values** carried by near-bijective branch covers. It does not prove nonexistence of the graph.

Normalize \(Lz=\mathbf1\), where \(L=57I-A\bmod5\), and suppose \(|S|=66\) for \(S=\operatorname{supp}z\). A zero constant is already ruled out by the kernel distance bound. Let \(v\) maximize \(k=|S\cap N[v]|\). The pair count and the uniform outside budget give \(8\le k\le10\). Equality \(k=10\) is impossible by the cited equality rule, which would force \(|S|\equiv0\bmod5\). Thus \(k=8\) or 9. Let \(O=S\setminus N[v]\), of size \(56+s\) with \(s=10-k\in\{1,2\}\). A branch is *unoccupied* if its head (the neighbor of \(v\)) does not lie in \(S\). There are at least 48 unoccupied branches.

## Count the excess covers at an unoccupied branch

In an unoccupied branch every one of its 56 leaves is covered by \(O\). A point in that branch covers itself; a point in any other branch covers its unique matching leaf. There is no covering by a support head because the branch head is unoccupied and leaves have no other head neighbor. Thus each branch has exactly \(s\) excess incidences above one per leaf. At most \(2s\) incidences hit leaves that are covered more than once (since \(a\le2(a-1)\) for \(a\ge2\)).

Call a point of \(O\) anomalous if its coefficient is not \(-1\in\mathbb F_5\), and let \(m\) count them. In every unoccupied branch other than its own, such a point must hit a multiply covered leaf: otherwise the leaf would be outside the support with a unique support neighbor of coefficient necessarily \(-1\). Summing over the \(U\ge48\) unoccupied branches gives \(m(U-1)\le2sU\), so \(m\le2s\).

Now pick an unoccupied branch that contains no anomalous point and sends distinct anomalous points to distinct leaves. There is one: exclude at most \(m\) branches containing them, and at most \(\binom m2\) branches in which a given pair could map to the same leaf (two distinct points have at most one common neighbor). At each of the chosen anomaly leaves, the sole anomalous coefficient \(a\) is one of \(1,2,3\). Each other point mapping to this leaf has coefficient \(-1\). The leaf is outside \(S\), and the equation there is \(a-j=-1\bmod5\), where \(j\) is the number of other points. Thus \(j\ge a+1\). Every such \(j\) consumes that many excess incidences. We obtain the strengthened inequality
\[
              \sum_{\rm anomalous\ O}(a+1)\le s .
\]
In particular the total deviation of \(O\)'s coefficients from the all-\(-1\) word is either 0, or exactly 2 if \(s=2\).

## Occupied heads have coefficient \(-1\)

If an occupied head \(h\) has any different coefficient, every leaf in its branch must again be covered by \(O\), or an uncovered leaf would force \(z_h=-1\). At least \((56+s)-m-2s\ge 56-3s\ge50\) points of \(O\) are both normal and mapped uniquely in that branch. Every such point must lie in the branch itself: a uniquely covered leaf hit from another branch would have just \(h\) and a normal support point as neighbors and force \(z_h=0\). Pick another occupied head, available since \(k\ge8\). The at least 50 normal points in the first branch match to distinct leaves in the second one. The remaining at most 8 points of \(O\) spoil at most 8 of these coverages. At any unspoiled leaf, the two support neighbors are the second head and a point of coefficient \(-1\), again forcing that head's coefficient to be zero. Contradiction.

## The sum of the coordinates finishes

If \(v\notin S\), all \(k\) occupied heads have value \(-1\), so \(Lz(v)=k\) and \(k\equiv1\bmod5\), impossible at 8 or 9. Hence \(v\in S\), and \(2z_v+(k-1)=1\), or \(2z_v=2-k\). Also \(\sum z=0\) since \(z\) is in the image of the Laplacian. Starting with an all-\(-1\) word of size 66, the center contributes deviation \(z_v+1\), so the deviations in \(O\) must total \(66-(z_v+1)\bmod5\). At \(k=9\) the center has value \(-1\), and the required deviation is 1, whereas \(s=1\) allows only zero. At \(k=8\) the center has value 2, and the required deviation is 3, whereas \(s=2\) allows only zero or two. Both cases are impossible.
