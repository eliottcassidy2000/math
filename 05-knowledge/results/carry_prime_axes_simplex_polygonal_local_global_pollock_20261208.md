# Carry axes versus odd-prime axes: simplex and polygonal local-to-global tests

This follows the [9–16–25 relay](9_16_25_braid_zeckendorf_ghost_cycles_euler_density_20261208.md) and the mixed-rank tests at \(2,3,6,18,36\). Let \(B_d(n)=\binom nd\), allowing \(n\ge0\) with the usual zero convention; this has the same nonnegative values as the shifted rank-\(d\) simplex sequence.

## 1. An invertible carry gate on each binary simplex rank

**Leading-one lemma.** Let \(p\) be prime, \(P=p^r\), and \(d=P+b\) with \(0\le b<P\). Then
\[
t\longmapsto B_d(b+Pt)
\]
is a bijective isometry of \(\mathbf Z_p\). At \(t=1\) it gives 1. To prove it, in the product \(\prod_{i=0}^{d-1}(b+Pt-i)\) the sole index congruent to \(b\bmod P\) is \(i=b\). Pull out \(Pt\) there and \(p^{v_p(b-i)}\) from every other factor. After stripping those powers, all the other factors are unit polynomials constant modulo \(p\). Evaluating at \(t=1\) shows that the stripped \(p\)-power is exactly the valuation of \(d!\) and the residual polynomial is \(t\bmod p\), coefficient by coefficient. Consequently its difference at \(t,u\) equals \((t-u)\) times a \(p\)-adic unit. This gives one and only one input residue for each output at every precision.

Every positive rank has a leading one in base two. For the mixed list we get top indices \(2t,\,1+2t,\,2+4t,\,2+16t,\,4+32t\) at ranks \(2,3,6,18,36\). Rank 36 even has the same gate at \(p=3,5\), with top indices \(9+27t\) and \(11+25t\). This is stronger than just being able to count carries; compare [Granville on binomial coefficients modulo prime powers](https://www.sas.rochester.edu/mth/sites/doug-ravenel/otherpapers/granville.pdf). The inverse is a local address selector, not a bound on the selected simplex number as a real integer.

## 2. Polygonal numbers have an exact different gate

Set \(P_m(n)=(m-2)\binom n2+n\), \(m\ge3\). At an odd prime dividing \(m-2\), it is a bijective isometry (linear with unit derivative modulo \(p\)). At any other odd prime, completing the square gives the exact image test
\[
8(m-2)P_m(n)+(m-4)^2=(2(m-2)n-(m-4))^2.
\]
Since the affine map on the right is invertible over \(\mathbf Z_p\), the test on a target is precisely that its transformed target be a square in \(\mathbf Z_p\), not just a square mod \(p\) if the residue vanishes.

At two there are three cases. If \(m\) is odd, substitute \(n=2t\) or \(2t+1\); the two resulting integral polynomials are respectively \(t\) and \(t+1\) coefficientwise modulo 2, so each parity branch is a bijective isometry in \(t\). If \(m\equiv2\bmod4\), write \(P_m(n)=a n^2+(1-a)n\) with \(a\) even; the whole map is an isometry. If \(4\mid m\) then \(a\) is odd and one completes the square over \(\mathbf Z_2\) by shifting \(n\) by \((1-a)/(2a)\); again the exact image is a translated unit multiple of the square set. The distinction is dimension versus shape: binomial degree changes the position of the carry gate, while polygonal \(m\) keeps degree two and changes which primes see a square gate.

## 3. All congruences and still infinitely many gaps

**Two-slot theorem.** One triangular and one tetrahedral slot represent every residue modulo every positive integer \(M\). Two tetrahedral slots do as well, and so do two octahedral slots. Nevertheless all three nonnegative integer sumsets have density zero.

At 2 and 3 the tetrahedral binomial has the leading-one gate above; an octahedral slot \(O(n)=(2n^3+n)/3\) is a bijective isometry at 2, and on \(n=3t\) it is \(18t^3+t\) at 3. Thus one slot already handles those local conditions. For each \(p\ge5\), after translation and nonzero scaling the tetrahedral and octahedral polynomials are nondegenerate depressed cubics \(f(x)=x^3+\alpha x\) with \(\alpha\ne0\). Every attained value has a simple preimage: a multiple root must be double, and with it the third root is distinct and simple. The image has \((2p+\chi(-3))/3\) values. An elementary verification: ordered unequal pairs with equal output lie on \(x^2+xy+y^2=-\alpha\), a nonzero-level nonsingular binary quadratic conic with \(p-\chi(-3)\) points (split \(uv=c\) or a norm fiber). Remove its diagonal points, one for each critical point; the number removed equals the number of values with exactly two distinct preimages. If \(N_j\) counts values with \(j\) distinct preimages, this yields \(2N_2+6N_3=p-\chi(-3)-N_2\), and hence the formula. See also the [Dickson value-set paper](https://www.sciencedirect.com/science/article/pii/S0097316588800660) for the broader setting.

The triangular image has \((p+1)/2\) values. Either two cubic image sizes, or one cubic and one triangular size, sum to more than \(p\). For every target the two shifted sets intersect; use the simple cubic preimage to Hensel-lift. For a composite modulus choose sufficiently many input digits at its primes and combine the input congruences by CRT. The 2 and 3 charts above supply the extra input digits required for the polynomial denominators. This proves exact finite solvability with nonnegative indices, by choosing positive representatives.

On the full line the counts through \(X\) are at most \(O(X^{5/6})\) for ranks 2 and 3 and \(O(X^{2/3})\) for two cubics. In \([X,2X]\) there is a gap of length \(\gg X^{1/6}\) for the first pair and \(\gg X^{1/3}\) for the cubic pairs. Each fixed arithmetic progression still has density zero of such representations relative to the progression. These sumsets are therefore dense in the profinite integers and sparse among natural numbers, just like the earlier distinction between finite address views and a genuine global orbit. It is impossible to exclude any individual missing target by **any** modulus for these two-slot systems. The budget \(1/2+1/3+1/6=1\) identifies where the simple counting obstruction stops for one slot of each rank; it is not a global covering proof.

## 4. A simultaneous four-row Pollock gate away from 2 and 3

Use \(T(n)=(n^3-n)/6\) and \(O(n)=(2n^3+n)/3\) on the same indices, so \(O(n)-4T(n)=n\). Fix target totals \(X,Y\) and let \(L=Y-4X\). A simultaneous sum has index sum \(L\); the second independent target is its cubic moment. Four rows suffice to meet **both** targets to arbitrary precision at every \(p\ge5\).

Write \(n_1+n_2=u,\ n_3+n_4=v,\ u+v=L\), with pair differences \(x,y\). The cubic moment is
\[
\frac{u^3+v^3+3ux^2+3vy^2}{4}.
\]
Take \(t=2\), \(u=L/(1-t^2)\), \(v=-t^2u\) if \(L\) is a unit. Then \(ux^2+vy^2=u(x-ty)(x+ty)\) takes every value. When \(p\mid L\), instead set \(u=1,v=L-1\). The unit \(-v\equiv1\bmod p\) has a square root \(t\) by Hensel, so the same split formula works. In both cases one linear factor can be set to 1 and the other chosen exactly, and division by 2, 3, 4 or 6 is harmless at these primes. Thus both totals lift simultaneously, without adjusting one at the expense of the other. CRT yields simultaneous congruences for every modulus coprime to 6. This four-row lemma concerns only the pair of totals; it does not impose distinct indices, matching switches, or literal equality over nonnegative integers.

For integer indices the same identity exposes a guard invisible to these congruences: all rows spend the finite budget \(L\), and convexity bounds \(X\) above by \(T(L)\) and below by the nearly equal split of \(L\) across the rows. Thus the unbounded local selector and the bounded real simplex are genuinely different axes. The remaining hard direction is choosing representatives at the right sizes while preserving target count and any marked row constraints, not finding an extra prime residue test for the two-slot problems.

## 5. The fifth row is locally necessary and sufficient: the obstruction is ternary

**Sharp simultaneous theorem.** Five shared indices suffice to hit every pair \((X,Y)\) of residues for every modulus. Four do not suffice, already at 3-adic precision. Binary carries are not the obstruction.

The general adjustment preserving index sum is
\[
T(a+h)+T(b-h)-T(a)-T(b)
=\frac{a+b}{2}\big((a-b)h+h^2\big).
\]
At 2 choose \(a=1,b=0\) and some remaining index \(L-1\), with other indices zero. On \(h=2t\) the correction is \(t+2t^2\), a bijective binary isometry, so the two targets can be prescribed simultaneously, even with three slots.

At 3 write each index \(n=r+3t\), \(r\in\{0,1,2\}\). The expansions give \(T(n)\equiv T(r)+t\bmod3\) and hence
\[
3T(n)-n\equiv 0,-1,+1\pmod9
\quad\text{for }r=0,1,2.
\]
With five slots every signed residue \(K\in[-4,4]\) of \(3X-L\bmod9\) can be set with at least one zero-residue index and at least one nonzero-residue index: for \(K\ne0\) use \(|K|\) signs and pad with zeros; for \(K=0\) use both signs and pad. The residue choice guarantees the index sum is congruent to \(L\bmod3\); add a multiple of three to one index to make the sum exactly \(L\). The tetrahedral total is now \(X\bmod3\). Choose the marked zero/nonzero pair \(a,b\). Both \(a+b,a-b\) are units at 3. With \(h=3t\), the correction is three times a bijective 3-adic isometry and therefore supplies all the remaining digits of \(X\) without changing \(L\). The construction for \(p\ge5\) takes four, with a zero fifth row. The 2, 3, and odd-prime charts combine for any finite modulus by CRT on the five input indices (negative or p-adic chart coordinates pose no problem for finite congruences, which have nonnegative representatives).

Four rows are impossible for \((X,Y)=(53,223)\) modulo 27. Here \(L=11\bmod27\), and \(3X-L\equiv4\bmod9\), so all four signed residues must be \(+1\), hence all indices \(n_i=2+3t_i\). Their sum forces \(\sum t_i\equiv1\bmod9\). But \(T(2+3t)\equiv1+t\bmod9\) (expand the cubic), so the total is \(5\bmod9\), not \(53\equiv8\bmod9\). This is a **genuine fifth-row necessity for the simultaneous target problem**, not for the separate tetrahedral or octahedral conjectures. Neither this theorem nor its sharp counterexample controls globally bounded nonnegative rows, distinctness, or tournament legality.
