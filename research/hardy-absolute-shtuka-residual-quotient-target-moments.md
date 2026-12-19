# Target moments for mixed-depth residual cosets

The [zero-center Smith chain](https://github.com/eliottcassidy2000/math/blob/4b7b1291797bf15dad1e6605b2e52dab566ccb19/research/absolute-shtuka-nested-smith-mixed-depth-zero-coset-recursion.md) takes the quotient type as its state, but nonzero future centers can break that state compression. There is still a closed transform valid for arbitrary centers. It implies an extremal result: **zero-centered columns simultaneously maximize every expected target-surjection count and every positive integer moment of the remaining quotient size**. Already the first size moment is strictly smaller unless all columns are zero-centered as cosets.

Let \(H\) be a finite module over a DVR \(R\) with uniformizer \(\pi\). Independently choose \(x_j\) uniformly in \(c_j+\pi^{b_j}H\) and let \(Q=H/\sum_j Rx_j\). In the [locked completion model](https://github.com/eliottcassidy2000/math/blob/b0fcba609a271872c4a6a5c47c207f1ba9ae0340/research/absolute-shtuka-nested-lattice-completion-obstruction-module.md), the extra price is \(\operatorname{length}H-\operatorname{length}Q\).

For each finite target \(A\),
\[
\mathbb E\,\#\operatorname{Sur}_R(Q,A)=
\frac{\#\{f:H\twoheadrightarrow A:\ f(c_j)\in\pi^{b_j}A\text{ for all }j\}}{\prod_j |\pi^{b_j}A|}.
\]
Indeed a fixed surjection factors through \(Q\) exactly when it kills every \(x_j\). Its image of the \(j\)-th sampling coset is uniform on \(f(c_j)+\pi^{b_j}A\), giving the factor shown. The transform determines the whole abstract quotient law: order the finitely many types by decreasing cardinality and remove the contributions of larger source types. At the exact target size only the matching type contributes, with diagonal \(|\operatorname{Aut}A|\). This is inversion over types, not a claim that counting marked surjections is cheap.

For size moments let \(D=K/R\) with \(K=\operatorname{Frac}(R)\), and use \(|\operatorname{Hom}_R(Q,D^r)|=|Q|^r\), seen on cyclic factors. For a map \(f:H\to D^r\) with image \(A_f\), the same calculation gives the exact summand \(\prod_j 1/|\pi^{b_j}A_f|\) if all the center conditions hold and zero otherwise. With zero-centered cosets no summand is removed. If \(c_j\notin\pi^{b_j}H\) for some \(j\), a character of \(H/\pi^{b_j}H\) separates its nonzero class (choose one cyclic factor where the class is nonzero). Composed with the quotient it is a strictly positive summand for the zero-center model and is absent for the marked model. This proves strictness for \(r=1\), and the same character embedded in the first coordinate proves it for any \(r\ge1\).

Example: \(H=\mathbf F_2^2\), one uniform column and one fixed column. A zero fixed column gives \(|Q|=4,2\) with probabilities \(1/4,3/4\). A nonzero fixed column gives \(|Q|=2,1\) with probabilities \(1/2,1/2\). For target \(\mathbf F_2\), the marked transform counts only the one nonzero functional annihilating the fixed column, yielding expected surjection count \(1/2\) instead of \(3/2\). The transform does not assert stochastic dominance of the quotient length or any Frobenius descent.
