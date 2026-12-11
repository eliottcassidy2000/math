# Rank-ten Walsh repair with three Hamming blocks: exact minima 66 and 82

**Proved for the stated symmetry, not unrestricted.** On ten independent binary coordinates put \(q(x)=\binom{|x|}{2}\pmod2\). Let an integer weight have parity \(h=q\) (496 odd positions) or \(h=1+q\) (528 odd positions), with every unnormalized Walsh coefficient divisible by 256. Cost is the number of **all** nonzero exterior weights, including the origin if used. Among weights constant on the three Hamming weights of any partition into at most three blocks, the exact minima are **66** and **82**, respectively. The 82 can be achieved with actual block-size splits \(5+3+2\) and \(4+3+3\), and with no other three-part split. This does not improve the global intervals [63,66] and [64,82] from the [radical lower bound](https://github.com/eliottcassidy2000/math/commit/dd9d4e29b4915a23ab328d1a2aefa5487cc2a99c), [simplex witness](https://github.com/eliottcassidy2000/math/commit/551412ba6f1f1e450e242918b3b5ae7aeb17fdff) and [one resolved pair](https://github.com/eliottcassidy2000/math/commit/d55f8a7ad5ce96ea62775f44ee2edd7bca94c089).

This is an **independent-bit** simplex model. In particular it is distinct from the [even-simplex two-block model](https://github.com/eliottcassidy2000/math/commit/46fd37800b1c42888040fd2f8518f98cc8cbdbe9) and from [five symplectic-pair activation](https://github.com/eliottcassidy2000/math/commit/ecf3c6ed8292bee73218bc314696e22bc836839a).

## 1. More than pair matching: common slope on each parity grid

Write \(w(k_1,\ldots,k_\ell)\) for the shell weights. Its multivariate Newton coefficients \(c_\alpha\) in \(\prod_i\binom{k_i}{\alpha_i}\) satisfy exactly
\[
2^{\max(0,|\alpha|-2)}\mid c_\alpha .
\]
Indeed these are precisely the coefficients of square-free Boolean monomials by block permutation invariance. The Walsh transform at \(Y\) is \((-1)^{|Y|}\sum_{X\supseteq Y}2^{10-|X|}a_X\), where \(a_X\) is the monomial coefficient. Triangular inversion gives the claim. In particular this filter needs no assumption on the signs or magnitudes of the integer weights.

On a parity grid write \(k=r+2t\) entrywise. A total step-two Newton difference of order \(J\) is divisible by \(2^{2J-2}\) for \(J\ge2\), since each step-two difference is \(2\Delta+\Delta^2\) in its own coordinate. In making a monomial from a Newton binomial of multiorder \(j\) with \(b\) nonzero entries, factorial division loses at most \(J-b\) powers of two. Therefore:
* nonlinear pure terms in a single rail variable have even coefficients;
* terms involving two or more different rail variables have coefficients divisible by four;
* pure terms from Newton order at least three have coefficients divisible by four, too.

Holding the other variables fixed, an increment along one rail has exactly the valuation of its rail displacement: its divided difference is odd. The coefficient of the linear term is odd since the prescribed parity flips across \(k_i\mapsto k_i+2\). This extends the [one- and two-block rail isometry](https://github.com/eliottcassidy2000/math/commit/9e81ce0a07158a80e923be84c18b6769db104e71).

Now take two distinct actual zeros in the **same** parity grid. Join them by sequential single-coordinate steps. The valuation of each nonzero change equals that of the corresponding rail displacement, so the **minimum** of the differing-coordinate valuations must be attained an even number of times; otherwise their sum is nonzero at that digit. In two blocks this is the dyadic distance equality. In three it says exactly two coordinates, not three, attain the minimum.

There is also a simultaneous constraint: modulo four, pure squares with even coefficient can be rewritten as linear terms, since \(2t_i^2\equiv2t_i\bmod4\). Hence on each parity grid there is **one** affine expression
\[
w(r+2t)=B+\sum_i u_i t_i\pmod4,\qquad u_i\in\{1,3\},
\]
valid across all its zeros. Enumerating these \(2^\ell\) slope vectors is stronger than testing pairs one at a time: all retained zeros on the grid must agree on a single choice.

## 2. Exact search and the next-digit filter

Enumerate every subset of exterior shells in each parity grid that passes the minimum-valuation and common-slope tests. Combine the sets only when their binomial shell weights sum to at least the saving required by the target budget. These are necessary restrictions for every actual omitted exterior shell, so no purported repair is lost. A weight is allowed to produce extra zeros outside the specified omitted set.

The next filter is exact binary linear algebra. Write \(w=h+2v\) on the retained shells and keep exterior \(v=0\) on the omitted shells. For each Newton index of total degree at least four, the original divisibility gives
\[
c_\alpha(v)=-c_\alpha(h)/2\pmod2 .
\]
All interior shell variables are free modulo two. Quotient the syndrome by their span once, then use only the available exterior columns for each omission mask. This is the next even digit of the lift, not a claim that passing it supplies the whole repair. For masks passing it, solve the full shell Walsh system modulo 128 for \(v\) using integer modular elimination with the least-valuation pivot. The shell matrix is a tensor product of binomial Krawtchouk matrices; every physical character of the same block weights has identical sum.

For the 496 side the search tests every budget up to 65. For the 528 side it starts at 85 and lowers the incumbent if it finds a cheaper lift. Only one next-digit candidate survives in each of the \(5+3+2\) and \(4+3+3\) runs at those search budgets. Those survivors both lift at cost 82; all other three-part splits have no solution up to 85. The symmetric 66 bound is attained by \(w(k)=(k-4)(k-5)/2\) on \(h=q\): only exterior weights 4 and 5 vanish and the required coefficient divisibilities hold. Any one- or two-block invariant weight is also invariant under some three-part refinement, so the coverage includes all at-most-three-block cases.

The [standalone replay](https://github.com/eliottcassidy2000/math/blob/a073dc0f93bcee6e115fb8350583568a46052fea/04-computation/rank10_three_block_walsh_exact_erdos_20261211.js) has no external solver or packages. It tests all eight positive three-part partitions of ten, records covered candidates (314,134 on the 528 side; 76,319 on the 496 side), and checks both upper witnesses on all 1,024 physical frequencies. Run it with Node.js. The search only classifies this block-invariant model; smaller unrestricted repairs or repairs with four or more independent blocks are not excluded.
