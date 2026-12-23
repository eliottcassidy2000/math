# Two sevenfold constructions recover their common Zeckendorf word

**PROVED.** Two existing tournament constructions, each giving a height and its exact septuple, have a determinant of **minus one** when read on the same binary word. There are three consequences.

* Every even gap is realized exactly between two attainable heights whose septuples are also realized. The joint heights determine the word even without its parity.
* Requiring no consecutive ones still allows every odd pair of height residues at every odd modulus. The first simultaneous dyadic obstruction is 16. At arbitrary modulus there is a two-candidate test.
* For the restricted words, the two scalar spectra have complementary windows. Together they give a square-root approximation on both sides of every sufficiently large target while retaining the exact septuple and any fixed odd-compatible residue. The limiting support within each binary length is a whole interval, despite the Cantor restriction on each end separately.

An exact gap is weaker than exact attainment. All counts below are ordinary directed Hamilton path counts.

## One word and four boards

Use $f(0)=0$, $f(2v+i)=f(v)+(1-i)(v+(v\bmod2))$ for the weighted inversion cost of a word. This local $f$ is distinct from the unary figurate operation. Write $e=U\bmod2$. The [21 and 153 pair](euler-chan-pak-sevenfold-linear-bit-tails.md) gives $A,7A$, and the [paired cores](../05-knowledge/results/chanpak_prime_atoms_paired_septuples_20261202/README.md) give $P,7P$, where
$$A=31+22U+9f(U),\qquad P=37+27U+11f(U)+e.$$
Indeed the first pair uses $g(U)=1+f(U)$ in [THM-4885, the one-apex census](../01-canon/theorems/THM-4885-one-apex-join-representation-mass-pi2-over-12.md).

The cancellation comes from $22\cdot11-27\cdot9=-1$. Thus for any proposed pair $(A,P)$ and parity $e$ the only candidate input and cost are
$$U_e=8+9P-11A-9e,\qquad F_e=27(A-31)-22(P-37-e).$$
Check nonnegativity, parity and $f(U_e)=F_e$. At most one parity works. Otherwise the even input would exceed the odd input by nine but have cost 22 lower. An even input $u$ has $f(u)\ge u/2$ and an odd input $v$ has $f(v)\le(v-1)/2$ by the recurrence and the inductive bound $f(t)\le t$.

**Exact gaps.** Take $U=D+8$ for any even $D\ge0$. Then $9P-11A=D$, so both $11A,9P$ and their exact septuples occur by ordinal products. The multipliers 9 and 11 are actual counts, for instance $1+f(8)$ and $1+f(12)$ respectively. Both endpoints are $O(D+1)$ on $O(\log(D+2))$ vertices. With a single no-adjacent-ones word this gap formula has holes. With two words, split $D+16$ into the even-index and odd-index binary digits, numbering from zero. Neither summand has adjacent ones and both are even. Their two signed differences $9P-11A$ add to $D$. The empty word is allowed. This is an integer identity. There is no use of a hypothetical addition operation on the tournament spectrum.

## Joint congruence criterion

Call a binary word legal when it has no adjacent ones. Its digits can also be read in the Zeckendorf place values $1,2,3,5,\ldots$ from the right. The height formulas use the original binary interpretation. Put $M=2^s m$ with $m$ odd. A pair of odd integers $(A_*,P_*)$ occurs modulo $M$ on some positive legal word iff for some $e\in\{0,1\}$ the low $s$ bits of
$$8+9P_*-11A_*-9e$$
are legal. For $s=0$ the condition is empty. At $s=1,2,3$ the choices cover every compatible pair. At $s=4$ the missing classes are exactly $9P_*-11A_*\equiv4,14\bmod16$. Even $(1,1)$ is absent there.

Necessity is the inverse formula. For sufficiency, use $U_e,F_e$ from the proposed pair. The marked coordinate $u$ from the [logarithmic-width theorem](chan-pak-neighboring-fibers.md) satisfies $f(U)=U-e+2u$ by the digit recurrence. Thus it suffices to prescribe $U\equiv U_e\bmod M$, its parity $e$, and a solution $u$ of $2u\equiv F_e-U_e+e\bmod M$. A solution exists since $F_e$ is even and $U_e$ has the desired parity.

Use the common-address conclusion of that theorem. At every sufficiently large width one legal leading word residue $p_0\bmod M$ supports all $u\bmod M$. Append a fixed-length correction field starting and ending in zero, then the prescribed legal low $\max(1,s)$ bits. To adjust the address modulo $m>1$, reserve $m-1$ mutually nonadjacent places in the correction field with equal powers of two modulo $m$, for example at spacing $2\operatorname{ord}_m(2)$. Taking an initial segment of these places runs through every residue since each power is a unit. For $m=1$ no correction is needed. The appended word begins with zero, so the cost increment of the marked coordinate is known modulo $M$ from $p_0$ by the concatenation law. Choose the initial $u$ to compensate. This proves sufficiency at every sufficiently large width for each fixed modulus.

## A sharp interval criterion for two golden ends

Let $C$ consist of binary fractions starting after the radix point with no adjacent ones. It has hull $[0,2/3]$ and pieces $C/2,1/2+C/4$. For $b>0$ and $a>2b/3$,
$$\left(1+\tfrac12 C\right)(a-bC)
=[a-2b/3,4a/3]\quad\Longleftrightarrow\quad b\le a\le10b.$$

**Proof.** For a cylinder of the first factor and one of the second, write the relative hull widths (length divided by lower endpoint) as $x,y$. The child hulls of the first keep the left half and right quarter. Those of the second keep the left quarter and right half. Splitting the first covers the entire product interval precisely if $y\ge x/(4+2x)$. Splitting the second does so precisely if $x\ge y/(4+y)$. Both conditions are necessary at the start, since an uncovered gap in either split remains empty. Initially $x=1/3$ and $y=2b/(3a-2b)$, giving exactly the stated criterion.

Maintain both inequalities. Split the first when $y\le x/(1+x/2)$. The new relative widths for the first are $x/2$ and $x/(4+3x)$. Even the smaller satisfies $x'\ge y/(4+y)$ by the choice of split, and the other inequality is preserved on decreasing $x$. Otherwise split the second. Its new widths are $y/4$ and $y/(2+y)$. Since $y\le2$, both are at least $y/4\ge x/(4+2x)$, and the other inequality is again preserved. Choose a child covering the requested product at each stage. The two relative widths stay comparable by the invariant, hence both go to zero. The resulting pair of infinite legal words gives the product. This proof controls the boundary cases as well.

## Where the intervals meet

For a legal $U$ with $2^n\le U<2^{n+1}$, write $\eta(U)$ for its reflected binary fraction, beginning with the units bit. The [two-end limit calculation](shannon-chan-pak-golden-cantor-fixed-compiler-phase-and-two-shore-mass.md) gives
$$f(U)=U(1-\eta(U))+O(n+1).$$
Indeed each zero at bit $j$ contributes $U/2^{j+1}+O(1)$ in the prefix recurrence. The high read $U/2^n$ belongs to $1+C/2$ since the leading 1 forces the next bit zero. The low read belongs to $C$. Any desired pair is approximated within $O(2^{-\ell})$ by fixing the top $\ell+2$ bits and the bottom $\ell$ bits, leaving at least one separating zero.

Apply the interval criterion to $(a,b)=(31,9)$ and $(38,11)$. The respective normalized limiting supports of $A/2^n,P/2^n$ are
$$[25,124/3],\qquad[92/3,152/3].$$
Both are sharp since all endpoints come from legal words in the limit. In particular $92/3<124/3$ and $2\cdot25<152/3$. Thus the two spectra cover all phases under dyadic dilation, with a strict overlap even at the wrap. The same lemma fills in the fixed-partner support $[62/3,32]$ of the earlier golden phase law by taking $(a,b)=(24,5)$. A single such chart has macroscopic gaps between successive bands.

**Quantitative form.** For an arbitrary target $X$ sufficiently large choose a band and a chart whose interval contains $X/2^n$. With $\ell=\lfloor(n-2)/2\rfloor$ the realization above costs $O(\sqrt X)$ in the height, while preserving the exact septuple. To obtain both sides, apply the estimate at $X\pm C_0\sqrt X$ with $C_0$ sufficiently large.

One may additionally demand either chart's selected lower count lie in any prescribed odd-compatible residue class modulo $M$, at cost $O(\sqrt X(2M)^{C_1})$ for an absolute $C_1$ and $1\le M\le X^{c_1}$ for an absolute sufficiently small $c_1>0$. In particular every fixed modulus retains the square-root bound. Here are details to keep the two frozen ends intact.

Use a free middle of length $O(\log(2M))$ between the two frozen ends, starting and ending with a zero. The common-address argument in [the mixed-conductor proof](chan-pak-neighboring-fibers.md) is uniform in an arbitrary initial marked state after a separator. Indeed the contractions bound operator norms and then evaluate at a single state. In the small pure dyadic cases the initial state changes only the linear bit phases and a constant, which the four-choice estimate permits. Equivalently use the identical proof with the initial evaluation at the prescribed high prefix and the first free bit after a fixed zero. Hence we can still reach all marked costs over one common address modulo $M$ before the correction field.

For the selected chart the forms are $31-9e+31U+18u$ and $37-10e+38U+22u$. The low bits already determine $e$. The only remaining compatibility for the cost coefficient is parity and the address modulo $\gcd(9,M)$ or $\gcd(11,M)$ respectively. Adjust that odd residue by the same isolated places as above, now requiring only a bounded length because these divisors are bounded. The address coefficient is a unit there. The rest follows by cost compensation. Taking $\ell=n/2-O(\log(2M))$ proves the stated bound. Choose $c_1$ small enough that the error is $o(X)$ and that the middle fits. Shifting the target by twice the error bound gives the two one-sided versions.

**Boundary for Chan–Pak.** At most $O(X^{\log_2\phi})$ legal words can contribute below $X$ in these two charts, where $\phi=(1+\sqrt5)/2$, since the number of legal strings satisfies the Fibonacci recurrence and both heights grow linearly in $U$. Thus even both charts together cannot hit every prime. The interval lemma is about real support and finite approximation. The joint determinant keeps enough information to test exact equality with a *pair* of targets.

**FINITE-EXACT.** Run `python3 -B 04-computation/experiments/chan_pak_zeckendorf_two_charts.py`. Among all positive legal inputs of at most 18 bits, 150 give $A,P$ simultaneously prime. The first is $U=148$ with $A=4421,P=5419$. The script checks the two-candidate inverse, the dyadic obstruction and exact rational interval descent, including both sharp endpoints.
