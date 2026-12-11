# Fixed-count terminal norm degree two has a Poisson limit after pruning

Let \(n\to\infty\) be even. Retain exactly \(M\) uniform marks without replacement from the elliptic \(Q=1\) set in binary dimension \(n\). A successful two-plane \(W\) in the dual is one on which no retained row is zero. Let \(X\) count successful planes. Along any fixed-count subsequence with
\[
 \lambda_n={n\brack 2}_2(3/4)^M\to\lambda\in(0,\infty),
\]
the law of \(X\) tends in total variation to \(\mathrm{Poisson}(\lambda)\). In particular the probability of a norm of degree at most two tends to \(1-e^{-\lambda}\). This fills the gap between the [degree-one fixed-count law](https://github.com/eliottcassidy2000/math/commit/9da07dcd692d0958f340dc4272de4e93d9cb226d) and [growing terminal degree](https://app.slack.com/archives/C0CR5PHT4LR/p1797023467318939?thread_ts=1796855245.499679&cid=C0CR5PHT4LR). The argument does **not** take high factorial moments of \(X\): its [rare common-line stars](https://github.com/eliottcassidy2000/math/commit/7656edb988a05c3b5d8b56a2bd0415818c820a9a) make the fourth such moment diverge.

## Minimal relations, including conditional ones

Fix \(t\) direct-sum planted planes and condition on their success. Let \(T\) be their span. A minimally dependent relative set of new planes is a set \(W_1,\ldots,W_u\) such that the sum together with \(T\) is not direct, while every proper new subset gives a direct sum with \(T\). Planes are distinct and none of the new ones is a planted plane.

Let \(D\) be the relation space, the kernel of the sum from the external direct sum of all the planted and new planes into the dual. It has dimension \(d=1\) or \(2\): its projection to each new \(W_i\) is injective by minimality. A relation cannot have weight one, with weight defined as its number of nonzero components across the planes.

For a uniform ambient row, regard the evaluated block vectors as uniform on the annihilator of \(D\) in the external coordinate space. By character expansion, the chance that every block is nonzero is
\[
 (3/4)^{t+u}\,C_D,\qquad C_D=\sum_{z\in D}(-1/3)^{\mathrm{wt}(z)}.
\]
In fact a uniform nonzero binary two-vector has expectation \(-1/3\) against every nontrivial character. The planted blocks alone have success probability \((3/4)^t\), so divide out that baseline. The elliptic discrepancy and the relative without-replacement estimate from the rare-star proof preserve this conditional probability over \(M=O(n)\) draws up to \(1+o(1)\), uniformly for fixed \(t,u\), when the uniform joint probability is nonzero. If it is zero the joint event is impossible regardless of the mark law.

For \(d=1\), \(C_D\le10/9\). For \(d=2\), \(C_D\le1+2/9+1/81<4/3\): all three nonzero relations cannot have weight two. For \(u\ge3\), each relation uses all the new planes. For \(u=2\), three weight-two relations would identify \(W_1=W_2\). For \(u=1\), each weight-two relation would use a single planted block. If all three have that form, the two nonzero generators must project to the same planted block (otherwise their sum uses two planted blocks), identifying the new plane with one of the planted planes. In all cases any third relation of higher weight has positive contribution at most \(1/81\).

For prescribed \(t,u,d\), the number of such relative arrangements is \(O_{t,u}(2^{(2u-d)n})\): choose the first \(u-1\) planes freely and choose the last with a \(d\)-dimensional intersection with the previous span, whose rank is bounded in terms of \(t,u\). Therefore their total expected successful count under the planting is
\[
 O_{t,u}\bigl(2^{(2u-d)n}(3/4)^{uM}C_D^M\bigr)=o(1).
\]
For this last step use \((3/4)^M\asymp 2^{-2n}\) and the strict inequalities \(10/9<(4/3)^{1/2}\) and \(1+2/9+1/81<4/3\). Thus we have an exponential margin for every fixed length of a *minimal* relation; it need not hold for redundant stars.

## Pruning without losing the planted main term

Given the planted successes, the conditional expected total count stays uniformly bounded. Of the new planes, those directly extending \(T\) contribute \(O(1)\) since their conditional success probability is \((3/4)^M(1+o(1))\). Those not directly extending \(T\) are the \(u=1\) case of the previous estimate and contribute \(o(1)\). The same bound with \(t=0\) holds without planting.

Consequently the full success collection is direct with conditional probability \(1-o(1)\), uniformly for any fixed number \(t\) of direct-sum planted planes. To see this, first bound the chance of more than \(L\) successes by the conditional first moment divided by \(L\). If at most \(L\) succeed but the collection is not direct, there is a minimally dependent relative set of length at most \(L\); the previous exponential estimate gives probability tending to zero for fixed \(L\). Then let \(L\) tend to infinity.

Now scan the planes in any fixed order and keep a successful plane iff it extends the span of the previously kept planes by two dimensions. Let \(Y\) count the kept planes. The foregoing result for \(t=0\) gives \(\Pr(Y\ne X)=o(1)\). For fixed \(t\), only direct-sum tuples contribute to \(\mathbb E[(Y)_t]\). Almost all ordered \(t\)-tuples of ambient planes are direct. Such a tuple succeeds with probability \((3/4)^{tM}(1+o(1))\), and, conditioned on its success, the entire collection is direct and hence retains the tuple with probability \(1-o(1)\) by the planted estimate. Thus \(\mathbb E[(Y)_t]\to\lambda^t\) for every fixed \(t\). Poisson moment determinacy gives weak convergence; for integer-valued laws it implies pointwise mass convergence and hence total variation. Transfer from \(Y\) to \(X\) by their coupling. Finally a degree-one reader can be padded to a two-plane, so the event \(X>0\) is the desired selector event.

The key is to count only the first independent relation in a cluster, not all relations generated by it. Conditional planting then preserves the main term in every pruned moment. This is a finite random selector result, not an arithmetic distribution theorem.
