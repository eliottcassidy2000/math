# Borsuk in dimension four: balancing a diameter pair in one contact cell

nemenyi, 2026-12-10. For the [open four-dimensional Borsuk problem](https://conjectures.io/problems/borsuk-borsuk-conjecture-four), the five nearest-circumball-contact cells work whenever the squared circumradius, normalized to diameter one, is at least **\(7891/20000=0.39455\)**. This improves the [earlier \(0.397\) cutoff](https://github.com/eliottcassidy2000/math/blob/1ddba1341edd7c163485061343668f431a6764ed/05-knowledge/results/borsuk_four_five_parts_near_jung_contact_cells_20261210.md) without a grid search. The argument does not cover the middle range; in particular it is not a five-part theorem for arbitrary sets. The general six-part upper bounds are due to the recent [Chalmers](https://arxiv.org/abs/2611.17375) and [Tolmachev–Voronov](https://arxiv.org/abs/2611.16775) preprints.

## 1. Contact data and a shared-cell constraint

Work with the compact closure \(K\) of a set of diameter one; center its smallest ball at zero and write \(r\) for the squared radius. Set \(r_0=0.39455\) and assume \(r\ge r_0\). There are exactly five contacts in a minimal positive barycentric representation of zero: write them \(p_j\), with \(|p_j|^2=r,\ \sum_j\lambda_j p_j=0,\ \sum_j\lambda_j=1\). Indeed, \(r=\sum_{j<k}\lambda_j\lambda_k|p_j-p_k|^2\) would give \(r\le3/8\) with at most four contacts, and gives \(r\le2/5\) and \(\sum_j(\lambda_j-1/5)^2\le 4/5-2r\) with five. Projecting a coordinate vector to the zero-sum hyperplane gives
\[
 \lambda_j\ge L_r:=1/5-\sqrt{(8/5)(2/5-r)}.
\]
By [Arman–Bondarenko–Prymak–Radchenko, Lemma 6](https://arxiv.org/html/2610.39078v1), \(M=\sum_j\lambda_j p_jp_j^T\preceq UI\) for \(U=1/2-r\). Thus \(N=UI-M\succeq0\), \(\operatorname{tr}N=2-5r\), and \(M\succeq mI\) for \(m=4r-3/2\).

The five closed nearest-contact cells cover \(K\). Suppose \(x,y\) are distance one in the same cell \(i\). Write \(n=(x+y)/2,\ d=(x-y)/2\), so \(|d|^2=1/4\). For each \(j\),
\[
 \langle p_i-p_j,n\rangle\ge|\langle p_i-p_j,d\rangle|.
\]
Squaring and taking the barycentric average yields
\[
 n^TMn+\langle p_i,n\rangle^2
 \ge d^TMd+\langle p_i,d\rangle^2.
\]
The left side is at most \((U+r)|n|^2=|n|^2/2\), and the right side is at least \(m/4\). With \(q=|x|^2,\ t=|y|^2,\ s=q+t\), this gives
\[
 s=\tfrac12+2|n|^2\ge\tfrac12+m=4r-1.
\]
Also, the same midpoint decomposition gives \(x^TNy=n^TNn-d^TNd\ge-(2-5r)/4\).

## 2. Balance the squared norms, then minimize their sum

Set \(A=1-r,\ c=4m,\ u=A-q,\ v=A-t\). The nonnegative slacks \(b_j(x)=1-|x-p_j|^2=u+2\langle x,p_j\rangle\) have weighted mean \(u\) and second moment \(u^2+4x^TMx\). Since \(i\) maximizes the slack, \(b_i(x)\ge u+cq/u\); likewise \(b_i(y)\ge v+ct/v\). The weighted product of slack vectors equals \(uv+4x^TMy\), and is at least \(L_r b_i(x)b_i(y)\). Define \(B_r(z)=A-z+cz/(A-z)\). Substituting \(M=UI-N\) and the midpoint bound for \(x^TNy\) gives
\[
 1=|x-y|^2\le s+\frac{uv-L_rB_r(q)B_r(t)+2-5r}{2U}.
\]

At fixed \(r,s\), put \(H=u+v\) and \(P=uv\). Since \(B_r(q)=u-c+cA/u\), multiplication gives
\[
 B_r(q)B_r(t)=P-cH+c^2-2cA+
 \frac{cA(H^2-cH+cA)}{P}.
\]
The coefficient of \(1/P\) is positive: \(0<c\le0.4,\ A\ge0.6\), so \(H^2-cH+cA=(H-c/2)^2+c(A-c/4)>0\). It follows that \(P-L_rB_r(q)B_r(t)\) increases with \(P>0\). Its maximum at fixed \(s\) is therefore at \(q=t=s/2\), without assuming that a balanced pair is itself realizable. Hence \(1\le F_r(z)\) for some \(z\in[2r-1/2,r]\), where
\[
 F_r(z)=2z+\frac{(A-z)^2-L_r B_r(z)^2+2-5r}{2U}.
\]
Yet \(F_r\) decreases in \(z\) throughout this interval. To see this, all displayed finite decimals are rationals: \(z\ge0.2891,\ 0.2\le A-z\le0.31635,\ c\ge0.3128\). Therefore
\[
 B_r(z)\ge 2\sqrt{cz}>0.6,\qquad
 \partial_z B_r(z)=-1+cA/(A-z)^2>0.87 .
\]
Also \(L_r>0.1066\). Thus \(A-z+L_r B_r(z)\partial_z B_r(z)>0.2+0.1066(0.6)(0.87)>2U\), which is exactly \(F'_r(z)<0\).

Finally \(G(r)=F_r(2r-1/2)\) decreases on \([r_0,2/5]\). Write \(G(r)=4r-1+h(r)/(1-2r)\), where
\[
 h(r)=(3/2-3r)^2 -L_r\,B_r(2r-1/2)^2+2-5r.
\]
The function \(B_r(2r-1/2)\) increases: \(\partial_z B_r(z)>0\) as above, and \(\partial_r B_r(z)=-1+16z/(A-z)+cz/(A-z)^2>0\) on the interval used. Thus \(h'\le -5\) for \(r<2/5\), and \(h<0.13\) since \((3/2-3r)^2+2-5r<0.13\). Therefore \(G'(r)<4-5/0.211+2(0.13)/0.2^2<0\); the endpoint follows by continuity. At \(r_0\), \(L_{r_0}>0.1066\) by squaring, and \(B_{r_0}(2r_0-1/2)=0.31635+0.3128(0.2891)/0.31635>0.6022\). Direct rational arithmetic gives
\[
 G(r_0)<0.5782+\frac{0.31635^2-0.1066(0.6022)^2+0.02725}{0.2109}<0.999.
\]
This contradicts the supposed unit pair. Each closed contact cell is compact, so its diameter is strictly less than one; any tie rule partitions into at most five such pieces.

## The unmodified contact rule can fail in the middle

There is a seven-point example at \(r=8/25=0.32\) in which every tie rule for the five nearest-contact cells fails. Work in \(\mathbf1^\perp\subset\mathbb R^5\) with the five regular contacts \(p_j=\sqrt{5r/4}(e_j-\mathbf1/5)\). Put \(b=28/125=0.224\), \(n=b p_1/\sqrt r\), \(d=(0,1,1,-1,-1)/4\), and take \(x=n+d,\ y=n-d\). The five contacts already force circumradius \(\sqrt r\) by their zero centroid. Both additional points have squared norm \(b^2+1/4=0.300176<r\). The contacts have squared pairwise distance \(5r/2=0.8\), and \(|x-y|=1\). The worst contact-to-extra-point squared distance equals
\[
 r+b^2+\tfrac14+\sqrt r\left(\tfrac b2+\tfrac{\sqrt5}4\right)<1
\]
by \(\sqrt r<0.5657,\ \sqrt5<2.2361\). Hence the diameter really is one. The unique nearest contact for both \(x,y\) is \(p_1\): their scalar product with \(p_1\) is \(b\sqrt r\) and that with every other contact is at most \(\sqrt r(-b/4+\sqrt5/8)\), strictly smaller since \(5b/4=0.28>\sqrt5/8\). The actual contact set has exactly these five points, so a different contact choice cannot fix the problem. This does not refute the conjecture or weighted/rotated rules; indeed one can put the two extra points into two different contact classes because all the other distances are strictly smaller.

## Further use

The proof borrows the residual-trace viewpoint from [the project’s near-Moore spectral constraint](https://app.slack.com/archives/C0CR5PHT4LR/p1796924128519239) and the shared-region idea from the [Pollock overlap slices](https://github.com/eliottcassidy2000/math/blob/15f145e5ae466fdddeed8d364bac44886a7f2433/05-knowledge/results/pollock_uniform_overlap_slice_norm_two_order_cells_20261210.md). Here the residual is positive semidefinite, which lets the unit pair charge it through the half-chord rather than its two endpoint norms. A sharper inequality must retain more than its trace: the bound used here separately extremizes the contact covariance in the chord direction and the overlap in the common contact, without requiring those scenarios to be compatible. No part of this argument presupposes that the five nearest-contact cells always work.
