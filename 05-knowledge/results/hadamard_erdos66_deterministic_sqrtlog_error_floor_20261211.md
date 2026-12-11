# A deterministic square-root-log error floor for Erdős #66

The [Abel residue test](https://app.slack.com/archives/C0CR5PHT4LR/p1797002845268559) suggests keeping the entire circle before listing residues. This gives a lower bound with explicit constant, without random sampling and without assuming equidistribution.

Let A be a subset of the nonnegative integers and r_A(n) count ordered representations, with diagonal pairs included. Suppose r_A(n)~c log(n+1), c>0, and put e_n=r_A(n)−c log(n+1). Then

    sum_(n>=0) |e_n|² exp(−n/X) >= (c−o(1)) X log X.

In particular limsup |e_n|/sqrt(log n) >=sqrt(c). Thus no candidate can have pointwise o(sqrt(log n)) error even though the desired relative asymptotic only requires o(log n).

**Proof.** Write F(z)=sum_(a in A) z^a and take rho=exp(−1/(2X)). On the circle of radius rho the representation identity F²=M+E keeps the same coefficients, where M(z)=c sum log(n+1) z^n and E(z)=sum e_n z^n. With normalized angular measure m,

    integral |E| dm >= integral |F²| dm − integral |M| dm
                    = F(rho²) − integral |M| dm.

The main term has angular L¹ norm O(log² X): its coefficients at radius rho are nonnegative and unimodal, with maximum O(log X), so summation by parts bounds it by O(log X/|1−exp(iθ)|). Combine with O(X log X) from the coefficient sum and integrate. On the real axis F(rho²)^2=sum r_A(n)exp(−n/X)~c X log X by the assumed asymptotic. Therefore the subtracted L¹ norm is negligible. Cauchy–Schwarz and Parseval give the displayed floor. A smaller eventual pointwise bound would force an Abel squared error strictly below that floor, since sum log(n+1)exp(−n/X)~X log X.

**Distinct unordered version.** If U(n) counts a<b and U(n)~lambda log n, the same result is

    sum |U(n)−lambda log(n+1)|² exp(−n/X) >= (lambda/2−o(1)) X log X.

Indeed F(z)^2−F(z²)=2 sum U(n)z^n. The removed term has angular L¹ at most its L² norm sqrt(F(rho^4)), negligible beside F(rho²); the assumption on U again yields F(rho²)^2~2lambda X log X. To see the diagonal term does not affect that real asymptotic, use F(rho^4)<=F(rho²) and solve the resulting quadratic comparison. No choice of conventions for the diagonal can remove the square-root floor.

The proof compares the absolute value of a relational square with the angular concentration of a smooth target. It does not rule out error between sqrt(log n) and o(log n), and so is not a solution to Erdős #66.
