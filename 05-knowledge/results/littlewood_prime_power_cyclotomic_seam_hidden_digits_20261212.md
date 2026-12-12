# Prime-power sheet seams: exact hidden digits, and when they stop being square-zero

This extends the [prime-sheet gluing proof](https://github.com/eliottcassidy2000/math/blob/2a78856b7bcf6b912074be9c3482d467306fe81f/05-knowledge/results/cyclic_seam_prime_sheet_gluing_and_hidden_ideal_20261212.md). The full tower of cyclotomic sheets sees a cyclic port orbit as a single integral object. The overlap has an exact number of hidden digits. They still annihilate each other for equal-length orbits, but **not** for mixed orbit lengths.

## Regular ports

For a prime \(p\), put \(R_a=\mathbb Z[x]/(x^{p^a}-1)\) and
\[
T_a:R_a\longrightarrow \prod_{j=0}^a \mathbb Z[\zeta_{p^j}],\qquad f\longmapsto(f(\zeta_{p^j}))_j
\]
with \(\zeta_1=1\). On \(r\) equal-length cycles, commuting maps are \(r\times r\) matrices over \(R_a\); perform the read entrywise. Read each sheet modulo the **rational integer** \(p^k\), not modulo a prime element of its possibly ramified ring.

**Smith form.** For \(0\le j\le a\), the factor \(p^j\) occurs with multiplicity \(\varphi(p^{a-j})\), with \(\varphi(1)=1\). In particular the number of hidden base-\(p\) digits per matrix entry at precision \(p^k\) is
\[
D(a,k)=\sum_{j=1}^a \varphi(p^{a-j})\min(j,k)
      =\sum_{i=1}^{\min(a,k)}p^{a-i}.
\]
All nonempty fibers therefore have exactly \(p^{r^2D(a,k)}\) elements.

Proof: divide a polynomial representative by the monic \(C_a=\Phi_{p^a}(x)\), writing \(f=r+C_a q\) with \(\deg r<\varphi(p^a)\) and \(\deg q<p^{a-1}\). These are **unimodular integer coordinates**. The top sheet reads precisely \(r\). In each lower sheet \(C_a\) evaluates to \(p\), so subtracting the lower evaluations of \(r\) from the corresponding target coordinates leaves \(pT_{a-1}(q)\). Thus \(T_a\) is integer-equivalent to \(I_{\varphi(p^a)}\oplus pT_{a-1}\) and \(T_0=I\). This proves the Smith form and the digit count. The same procedure is constructive: the top sheet supplies \(r\); at each lower step divide the remaining given residue by \(p\), keep one fewer observed digit, and record the unresolved coordinates. It does not assume an inverse of \(p\).

## The entire hidden ideal is still square-zero

Write \(K_{a,k}=\ker(T_a\bmod p^k)\) in \(R_a/p^kR_a\). The same division shows precisely that any hidden entry is \(C_a q\), with \(q\bmod p^{k-1}\in K_{a-1,k-1}\) (precision zero is the zero ring, so no restriction when \(k=1\)). In the group ring,
\[
C_a^2=pC_a,\qquad C_a x^{p^{a-1}}=C_a,
\]
because \(C_a\) is the sum over the order-\(p\) subgroup. Therefore the product of two hidden entries is \(p C_a(q_1q_2\bmod(x^{p^{a-1}}-1))\). At precision one the factor \(p\) kills it. At higher precision induction makes the product of the two lower hidden entries zero modulo \(p^{k-1}\), so the displayed product is zero modulo \(p^k\). The same holds for matrices, entrywise in the multiplication sum. The overlap can carry more than one digit without allowing those digits to interact in a product.

Example for four ports \(p=2,a=2\): the factors \(1,1,2,4\) give four hidden choices at precision 2 and eight hidden choices at every precision at least 4. At the prime triple \(p=3,a=2\) there are \(3^3\) and \(3^4\) choices at precisions 3 and 9. These are counts for one regular-to-regular entry, before taking tensor products of any other observers.

## Mixed lengths: a sharp failure of the square-zero inference

Now allow a single port orbit of each length \(1,p,\dots,p^a\), with commuting maps between them. Use the **unscaled root evaluations** on each orbit: from the length-\(p^i\) orbit to the length-\(p^{i+1}\) orbit, the map
\[
U_i:\ R_i\to R_{i+1},\qquad f\longmapsto
f(1+x^{p^i}+\cdots+x^{(p-1)p^i})
\]
is well-defined. Its evaluation on every common sheet is \(p\) times the incoming value, and it is zero on the new sheet. Thus \(U_i\) is hidden modulo \(p\) in the full sheet read. Yet
\[
U_{a-1}\cdots U_1U_0(1)=1+x+\cdots+x^{p^a-1}
\]
is nonzero modulo \(p\) in the marked port basis. Already \(1,p,p^2\) gives two hidden maps with a nonzero product. In particular the nilpotence length of the hidden ideal is at least \(a+1\) for this observer.

This failure can be missed by renormalizing the transfer between orbit sizes by dividing out the factor \(p\). That is a different observer and not an integral coordinate change at the measurement prime. Here the unscaled sheet read really is a ring homomorphism on the commuting endomorphisms: each common root reads maps in the corresponding eigenspace, and the nilpotent-looking transitions are actual transfers, not discarded bookkeeping. The example distinguishes a regular sheet overlap that is square-zero from a mixed continuation that can carry hidden information through many composition steps. This is a finite counterexample to a propagation rule, not a global descent claim.

### Exact nilpotence index modulo \(p\)

When the lengths \(1,p,\dots,p^a\) are all present, the above lower bound is sharp: the hidden ideal has nilpotence index \(a+1\) (for \(a\ge1\)). More generally only the cycle lengths present can be traversed. Write \(y=x-1\). The marked orbit module of length \(p^i\) reduces to \(\mathbb F_p[y]/y^{p^i}\). An equivariant map from length \(p^i\) to a larger \(p^j\) multiplies by a polynomial divisible by \(y^{p^j-p^i}\), because the image of 1 is annihilated by \(y^{p^i}\). A hidden map to an equal or smaller length \(p^j\) multiplies by a polynomial divisible by \(y^{p^j-p^{j-1}}\) if \(j\ge1\), by the equal-length first-precision description on the smaller orbit. For \(j=0\) that nonincreasing hidden map is zero.

Thus any hidden map into an orbit of length \(p^i\) with \(i\ge1\) has image divisible by \(y^{p^i-p^{i-1}}\), whether the source was smaller or not. If the next hidden map goes to length \(p^j\le p^i\), \(j\ge1\), its output is divisible by \(y^{(p^i-p^{i-1})+(p^j-p^{j-1})}\). The exponent is at least \(p^j\), so the composite is zero. A nonzero chain can therefore have a nonincreasing step only as its first step, followed entirely by strict increases. If it takes that first step, its target exponent is at least one. Either way its length is at most \(a\). Matrix products expand as sums of these chains, so every product of \(a+1\) hidden matrices vanishes. The displayed upward chain gives equality. This sharp upper bound is for residue precision; the equal-length square-zero theorem above holds at every precision.

## Arbitrary precision: the exact stopping rule for a full length ladder

For all lengths \(1,p,\ldots,p^a\) present and any precision \(p^k\), the unscaled hidden ideal has **nilpotence index \(1+\lceil a/k\rceil\)**. This extends [Euclid's sharp residue result for sparse sets of lengths](https://github.com/eliottcassidy2000/abstract-structures/blob/9d5bf24bff5774577dba975678255b0e8787857f/mechanisms/euclid-mixed-cyclotomic-seam-sharp-hidden-depth.md). The following transfer calculation also gives a finite exact test for any sparse set at higher precision.

For an input length \(p^i\), output length \(p^j\), and a bottleneck \(0\le b\le \min(i,j)\), let \(T_{j,i}^{b}\) reduce to \(R_b\) and then lift by the relative norm \(N_{j,b}=(x^{p^j}-1)/(x^{p^b}-1)\). It is supported on sheets of index at most \(b\), where its scalar is \(p^{j-b}\). Shifted copies \(x^uT_{j,i}^b\) have the same support and multiply that scalar by root powers. In the marked port basis the transfer has entries zero or one, so \(p^E T_{j,i}^b\) is nonzero modulo \(p^k\) exactly when \(E<k\).

**Hidden generators.** The hidden maps from \(R_i\) to \(R_j\) are generated by shifts of
\[
p^{\max(0,k-j+b)}\, T_{j,i}^{b}
\quad(0\le b\le\min(i,j)).
\]
To verify this, write a general equivariant map as the lift of a multiplier \(f\in R_m\), \(m=\min(i,j)\), preceded by reduction if needed. Its sheet values are \(p^{j-m}T_m(f)\). If \(k\le j-m\) there is no condition on \(f\) and the generator with \(b=m\) already suffices. Otherwise test \(f\) at precision \(t=k-j+m>0\). The recursion \(f=r+\Phi_{p^m}q\) forces \(r=0\) at precision \(t\) and reduces \(q\) to precision \(t-1\). Iterating, the preimage of the kernel in \(R_m\) is generated by \(p^{\max(0,t-m+b)}N_{m,b}\), including \(p^t\) at \(b=m\). Norms multiply in a nested tower, giving the formula.

**Chain rule.** Choose occupied levels \(i_0,\ldots,i_\ell\) and bottlenecks \(b_r\le\min(i_{r-1},i_r)\), one for each step \(r=1,\ldots,\ell\). Let \(b_*=\min_r b_r\). The product of these hidden generators is a shifted transfer \(T_{i_\ell,i_0}^{b_*}\) multiplied by \(p^E\), where
\[
E=\sum_{r=1}^{\ell}\max(k,i_r-b_r)-i_\ell+b_*.
\]
This follows by multiplying the stated scalars on the common sheets and dividing out the final transfer's scalar \(p^{i_\ell-b_*}\); equality over the split rational representation implies equality over the marked integral module. More concretely, the norm followed by reduction contributes \(p^{j-\max(b,c)}\) at a joint of level \(j\) and bottlenecks \(b,c\), leaving bottleneck \(\min(b,c)\). Thus the condition \(E<k\) is both necessary and sufficient for a nonzero product along a selected chain. Every general product expands as a sum of such chains, so a nonzero product of length \(\ell\) exists precisely when some allowed chain passes this test.

Now \(E\ge\ell k-a\). Hence no product of length \(1+\lceil a/k\rceil\) survives. On a full ladder let \(\ell=\lceil a/k\rceil\) and climb from 0 to \(a\) in \(\ell\) positive jumps, each at most \(k\), taking \(b_r=i_{r-1}\). Then \(b_*=0\) and \(E=\ell k-a<k\), which attains the bound. The statement also covers \(a=0\), where the hidden ideal is zero. This proof uses the unscaled sheets throughout; dividing the individual transfer values by powers of \(p\) gives a different measurement.

## Arbitrary cycles: coprime sector multiplicities are visible in the hidden count

Let the actual marked permutation have cycles of lengths \(p^{a_i}b_i\) with \(p\nmid b_i\). Read the content on all eigenvalue sheets using unscaled root evaluation in the usual cyclic polynomial coordinates on each orbit. For any ordered pair of orbits \(i\to j\), set \(m_{ij}=\min(a_i,a_j)\), \(d_{ij}=\max(0,a_j-a_i)\), and
\[
H_{ij}=\min(k,d_{ij})\,p^{m_{ij}}+
       D(m_{ij},\max(0,k-d_{ij})),\qquad D(a,0)=0 .
\]
Then the exact base-\(p\) logarithm of the hidden-kernel size for the whole commuting algebra is
\[
\sum_{i,j}\gcd(b_i,b_j)H_{ij}.
\]
Moreover, **the prime-to-\(p\) cycle lengths do not change the nilpotence index**: use just the set of occupied \(p\)-power depths in the chain test.

To prove this, extend scalars faithfully and finitely to an unramified \(p\)-adic ring containing the roots of unity of all orders \(b_i\). For instance, choose residue degree \(f\) with \(\operatorname{lcm}(b_i)\mid p^f-1\); the distinct residue roots lift by Hensel. The prime-to-\(p\) part of the cyclic action now has orthogonal integral character projectors, using only division by its order, a unit. An orbit of length \(p^{a_i}b_i\) has one regular \(p^{a_i}\)-cycle in each of its \(b_i\) elementary character sectors (write its cyclic group as the product of its two primary parts). Thus an ordered pair has \(\gcd(b_i,b_j)\) shared characters. On each shared sector a map is a normalized multiplier in \(R_{m_{ij}}\) times the unscaled norm factor \(p^{d_{ij}}\) on sheets. Projecting and undoing the prime-to-\(p\) coordinate charts only uses unit matrices and scalars, so no extra hidden digits are introduced. If \(k\le d_{ij}\), all \(k p^{m_{ij}}\) digits of the multiplier are hidden. Otherwise the read sees precision \(k-d_{ij}\) and the top \(d_{ij}\) digits in every coefficient are free, in addition to the Smith deficit \(D\). The resulting ranks and Smith exponents descend unchanged, since a finite free unramified base change does not change powers of \(p\) (over the extension count in residue-field digits, rather than base-\(p\) digits).

Products preserve the character sectors. Every sector has an occupied-depth subset of the trivial sector, which sees every orbit. A surviving chain in any sector can be copied in the trivial sector; conversely the trivial sector is a summand. Faithfully extending scalars does not change whether any power of the hidden ideal is zero. This proves the nilpotence assertion and separates two different observers: prime-to-\(p\) lengths affect the *amount* of hidden data, while only the occupied \(p\)-power depths govern its maximum lifetime.
