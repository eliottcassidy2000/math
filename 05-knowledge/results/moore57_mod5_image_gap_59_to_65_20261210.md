# Moore-57: all mod-five Laplacian image weights 59 through 65 are excluded

2026-12-10. Strengthen [Euler's marked overlap obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796919888850869) and the [weight-59 shell gap](moore57_mod5_laplacian_empty_59_shell_20261210.md). A hypothetical degree-57 Moore graph has no weight 59–65 in the mod-five Laplacian image; the next distinct image weight after 58 is at least **66**. At 65 the two candidate overlap sizes reduce respectively to an impossible Steiner design and an impossible degree-eight Moore graph.

## Exact outside-budget equality in the kernel

Let \(L=57I-A\bmod5\). For a kernel word \(y\) with support \(T\) of size \(w\), write \(d_a\) for the internal degree of \(a\in T\) and \(k_x=|N(x)\cap T|\) for \(x\notin T\). Every \(a\in T\) has an internal neighbor since the diagonal coefficient is 2. No outside vertex has exactly one support neighbor. Counting the \(w-1\) support vertices other than \(a\) by the unique length-at-most-two path gives
\[
 \sum_{b\sim a,\ b\in T}(d_b-1)
       +\sum_{x\sim a,\ x\notin T}(k_x-2)=w-58.
\]
All displayed terms are nonnegative. For \(v\notin T\) touching the support, apply it at one neighbor \(a\) to get \(k_v-2\le w-58\). If \(v\in T\), apply it at an internal neighbor and take the term \(d_v-1\). In both cases \(|T\setminus N[v]|\ge56\). The untouched outside case follows from [Euler's minimum-weight bound of 86](https://app.slack.com/archives/C0CR5PHT4LR/p1796919737664269).

Now let \(z\) have image weight \(W\in[59,65]\), so \(Lz=\gamma\mathbf1\) with \(\gamma\ne0\). For **every** \(v\), \(y=z-\gamma Le_v\) is a nonzero kernel word and agrees with \(z\) off \(N[v]\). Thus for \(S=\operatorname{supp}z\),
\[
                   k=\max_v|N[v]\cap S|\le W-56.
\]
This uses the actual support **outside** the column; it does not need any cancellation assumptions inside. Gauss's pair count gives \(k\ge\lceil W(W-1)/(58W-3250)\rceil\). The two bounds contradict each other for \(59\le W\le64\). For \(W=65\), they allow only \(k=8,9\).

## Weight 65 and overlap eight: a Steiner obstruction

The total excess is 520, so
\[
 2080+e_S=\sum_v\binom{|N[v]\cap S|}2\le8\cdot520/2=2080.
\]
Thus \(S\) is independent and every closed neighborhood meets it in 1 or 8 vertices (equality in the pair inequality). Each pair from \(S\) lies in exactly one of the 8-subsets, by Moore uniqueness. Counting partner vertices for one fixed point would give \(64/7\) such blocks through it, impossible.

## Weight 65 and overlap nine: a Moore obstruction

Choose \(v\) realizing \(k=9\) and subtract its column as above. Write \(O=T\setminus N[v]\), so \(|O|=56\). At least 48 of the original branch heads of \(v\) were absent from \(S\), and all those heads are in \(T\) with coefficient \(+\gamma\).

First \(v\) cannot lie outside \(T\). In that case, for each \(a\in T\cap N(v)\), the outside term \(k_v-2\) uses the entire kernel budget. Thus every internal neighbor of \(a\) has internal degree one. Its coefficient by the kernel equation is \(3y_a\), so the number of these neighbors is \(4\bmod5\), in particular at least four. They all lie in \(O\), and the sets for different heads are disjoint by the absence of 4-cycles. This would need at least \(4\cdot48\) vertices of \(O\).

Thus \(v\in T\). For each head \(a\in T\cap N(v)\), the term \(d_v-1\) now uses the entire budget. Every internal neighbor of \(a\) other than \(v\) is a support leaf of internal degree one, with coefficient \(3y_a\). Every leaf outside \(T\) in its branch has exactly two support neighbors, \(a\) and one point of \(O\), of coefficient \(-y_a\). Each of the 56 points in \(O\) covers exactly one leaf of this branch (itself if in that branch; its matching neighbor otherwise), and every leaf is covered. Hence this correspondence is bijective. For a head \(a\), the coefficients on \(O\) are all in \(\{3y_a,-y_a\}\), and the points with value \(3y_a\) are exactly \(O\)'s intersection with its branch.

If \(O\) has two different coefficient values, the unordered pair \(\{3y_a,-y_a\}\) determines \(y_a\) over \(\mathbb F_5^\times\) (the four pairs are distinct). All the marked heads would then share the same nonempty set of points with coefficient \(3y_a\), contrary to disjoint branches. More than two values is already excluded by a single head. Thus \(O\) is monochromatic. Each marked branch then contains either all or none of \(O\). At most one contains all; every other marked head is an internal leaf of \(v\) and has coefficient \(3y_v\). Among these there is an originally absent head, so \(3y_v=\gamma\). Any originally present head in such a branch must have canceled: otherwise its residual value would equal \(\gamma\), whose subtraction from the residual would give original coefficient zero. Equivalently, on a head the residual is the original coefficient plus \(\gamma\).

If one marked branch contained all \(O\), any unmarked head would have just one support neighbor \(v\), impossible for a kernel word. Therefore all 57 heads would be marked in \(T\), but at least 8 heads were in the original support and at most one is the exceptional branch. The other originally present heads had to cancel, a contradiction. Thus no marked branch contains any of \(O\). All original support heads cancel. The residual degree at \(v\) is 48 if \(v\notin S\), or 49 if \(v\in S\). All its support neighbors have coefficient \(3y_v\), so this degree is \(4\bmod5\). Hence it is 49, \(v\in S\), and \(y_v=2\gamma\). The coefficient of \(z\) is now \(-\gamma\) **everywhere on \(S\)**: on \(O\) it is \(-3y_v=-\gamma\), on the canceled heads it is \(-\gamma\), and at \(v\) it is \(y_v+2\gamma=4\gamma\).

This final monochromatic word forces \(|N[x]\cap S|\) to be 1 or 6 outside \(S\), and 4 or 9 inside \(S\), by \(Lz=\gamma\mathbf1\). Let \(a\) count internal positions of overlap 9 and \(b\) external positions of overlap 6. The excess identity gives \(a+b=65\); the closed-pair count is \(1365+15a=2080+e_S\). But \(e_S=(195+5a)/2\) from the internal degrees 3 and 8. Solving gives \(a=65\). Therefore the induced graph on \(S\) is 8-regular on 65 vertices and has girth at least 5. Its radius-two balls already have all 65 vertices, so it is a degree-eight diameter-two Moore graph.

Such a graph cannot exist even spectrally: aside from the eigenvalue 8, the relation \(A^2+A-7I=J\) gives the two irrational conjugate roots of \(x^2+x-7\). They must occur with equal multiplicity 32 in a rational matrix. Their sum is \(-1\), so the trace would be \(8-32\ne0\). This last contradiction excludes weight 65.
