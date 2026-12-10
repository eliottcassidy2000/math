# The cap-three integer Walsh dictionary lives in at most three dimensions

[Euler's 47-site marginal dictionary](https://app.slack.com/archives/C0CR5PHT4LR/p1796862557481979) has five affine types on eight labels, and its centering also gives an XOR test on sixteen labels. In fact the **same five affine types** are exhaustive in every dimension \(d\ge3\). Enlarging the ambient axis never produces a new cap-three marginal pattern; it only produces more embeddings of these five small patterns.

Let \(V=\mathbb F_2^d\), \(N=2^d\), and let \(\delta:V\to\mathbb Z\) have total \(-1\) and all nonconstant unnormalized Walsh coefficients of magnitude at most three. A uniform margin \(h\) can be added back afterwards. Translate the center \(c=\sum_{\delta(x)\text{ odd}} x\) to zero. Write \(\alpha=\delta+\mathbf 1_0\). The complete centered dictionary is:

| \(\alpha\) | Nonzero frequencies of \(\widehat\alpha\) |
|---|---|
| \(0\) | none |
| A nontrivial \(\pm1\) character on a linear 2-plane, zero off it | A coset of a codimension-two subspace missing zero |
| \(2(\mathbf 1_0-\mathbf 1_a)\) | The affine half \(f(a)=1\) |
| \(2\mathbf 1_0+\mathbf 1_{a+b+c}-\mathbf 1_a-\mathbf 1_b-\mathbf 1_c\), for independent \(a,b,c\) | Normals with at least two of \(f(a),f(b),f(c)\) equal to one |
| \(4\mathbf 1_0-\mathbf 1_H\), for a linear 2-plane \(H\) | Complement of the codimension-two space \(H^\perp\) |

The nonzero frequencies in this table are exactly the normals whose Walsh values have magnitude three. If the half-count inequality used to obtain the cap is sharp at three, these are exactly the directions with a tight side.

## Proof by a positive Fourier kernel of integer energy

For every normal \(f\), \(\widehat\delta(f)\equiv -1-2f(c)\pmod4\). Thus after centering \(\widehat\delta(f)\) is either \(-1\) or 3, and at \(f=0\) it is \(-1\). Consequently \(\widehat\alpha=4\mathbf 1_S\) for some set \(S\) of nonzero normals. In particular \(\alpha\) is positive definite, with
\[
r:=\alpha(0)=4|S|/N\in\{0,1,2,3\},\qquad
\sum_x\alpha(x)^2=4r,\qquad
\sum_x\alpha(x)=0.
\]
Thus the total square mass *away* from 0 is \(4r-r^2\): only 0, 3, or 4.

* If \(r=0\) the kernel is zero. If \(r=1\), positivity gives \(|\alpha(x)|\le1\), and the norm identity gives exactly four support points. Wherever \(|\alpha(x)|=1\), the characters \((-1)^{f(x)}\) agree for all \(f\in S\), since their average has absolute value one. Those points form a subgroup and the common sign is a character on it. The zero total makes that character nontrivial.
* If \(r=3\), the off-origin square mass and sum force exactly three coefficients equal to \(-1\). Apply the previous equality argument to \(4\mathbf 1_0-\alpha\), which is positive definite, equals 1 at the origin and has support four. Its sign on that subgroup is the trivial character.
* If \(r=2\), the off-origin coefficients are either one \(-2\), or one \(+1\) and three \(-1\). In the latter case call the positive label \(p\) and the negative labels \(a,b,c\). Divisibility of the Walsh transform by four forces \(f(p)=f(a)+f(b)+f(c)\) modulo two for every \(f\), hence \(p=a+b+c\). Distinct nonzero labels imply independence of the three negative labels. Substituting shows the transform is 4 exactly when at least two of the three bits are one.

This also proves sufficiency in all five rows. There is no high-dimensional congruence to solve: the **positive-kernel energy** is a fixed integer no matter how many labels the axis has.

## Exact labeled count and a bounded reduction for other caps

The five rows have respectively \(1,\ 3{d\brack 2}_2,\ N-1,\ (N-1)(N-2)(N-4)/6,\ {d\brack 2}_2\) centered realizations. Multiplying by the \(N\) choices of the intrinsic center, the number of integer margins is
\[
N^2\left(1+\frac{(N-1)(N-2)}6\right).
\]
For eight labels it is 512; for sixteen labels it is 9216. A uniform height \(h\ge2\) makes all five types nonnegative; additional global constraints from the other axes may still rule them out as actual blocker margins.

The initial reduction has an arbitrary-cap version. For a fixed Walsh cap \(B\), Parseval bounds the squared mass of the integer deviations by \(B^2\), so at most \(B^2\) labels are changed from the uniform height. Their translated support spans an affine dimension at most \(B^2-1\). Thus **every** fixed-cap marginal problem admits a finite-dimensional reduction independent of the ambient number of labels. The exact cap-three analysis sharpens that crude dimension bound to three and supplies explicit normal forms.
