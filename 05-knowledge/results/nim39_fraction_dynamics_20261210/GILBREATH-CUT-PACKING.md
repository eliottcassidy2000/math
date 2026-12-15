# Many disjoint switches inside the one wall winner's support

**PROVED using the inherited analytic inputs below.** Use consecutive odd primes $p_i$ starting at $3$, $g_i=(p_{i+1}-p_i)/2$, $A(d,i)=(D^d g)_i$ for adjacent absolute difference, and $W_t=A(t,0)$. For **every** $n\ge1$ write
$$
 s=\max\{t<n: W_t\text{ odd}\},\qquad u=n-s,\qquad X=A(s,u).
$$
This is the [forecast address](GILBREATH-FIRST-FAILURE.md), defined even before checking safety. At a first failure $X=W_n+1$ and the winner actually passes through this address.

Fix $0<\alpha<\lambda<1$. On row $d$ call a column $i$ a switch if $A(d,i)$ and $A(d,i+1)$ have different parity. For all $0\le d\le n^\alpha$, inside the support $[u,n-d]$ of $X$, one can select switches with pairwise distances at least $n^\lambda$ whose number **tends to infinity uniformly** as $n\to\infty$. The supports $[i,i+d+1]$ of the comparisons on top are disjoint, however close $\alpha,\lambda$ are to one. The theorem allows arbitrary final parity and all earlier wall histories.

One can even choose common separated top intervals for **all those depths simultaneously**. Take switches at $d=\lfloor n^\alpha\rfloor$ with a slightly larger separation exponent. Their outputs are odd. At every earlier output row some odd cell lies in each of those triangles since an all-even cut stays even. These cells give the required switches within their respective intervals.

The [older translated-stage proof](GILBREATH-TRANSLATED-STAGE.md) gives a much larger polynomial count through subpolynomial depths. The new conclusion removes its hypothesis on the translated column for power depths without assuming anything about zeros. The price is that we do not give an unconditional rate for the number of disjoint supports.

## Where the prime input is used

Write $\beta$ for the supremum of the real parts of the nontrivial zeros of $L(z,\chi_4)$. The two cases need different arguments. For both, $s=n^{1-o(1)}$. Indeed $g_i\bmod2$ agrees on $0\le i<n$ with the binary Newton polynomial of degree $s$ with coefficients $W_t\bmod2$. A dyadic period $P$ equal to the least power of two greater than $s$ follows by $\Delta^P=1+S^P$ for forward shift $S$ and $\Delta=1+S$ over $\mathbf F_2$. Use [logarithmic mismatch](GILBREATH-LOG-MISMATCH.md) to exclude any fixed power saving for this period.

**Case $\beta>1/2$, attained or not.** For fixed $1<b<1/d(\beta)$ with the density exponent $d(\cdot)$ in [the short-window theorem](GILBREATH-LOG-MISMATCH.md#the-stronger-local-statement-off-the-critical-line), we get $\gg_{\lambda,b}(\log n)^{b-1}$ comparisons. To avoid the missing last coefficient at $n$, work on the $s$ gaps $[u,n-1]$. Translate them to $[u',u'+s-1]$ with $u'=u\bmod P$. Gap parities agree throughout. In its middle half the prime values have size $\asymp s\log s$ and span a ratio bounded away from one since $u'<2(s+1)$. As in [the separated windows of part 2](GILBREATH-TRANSLATED-STAGE.md), pack this range with prime-value intervals $[Ye^{-w},Ye^w]$ for $w=(\log Y)^{1-b}$, leaving equally wide margins between successive intervals. There are $\gg_b(\log s)^{b-1}$ intervals and each margin contains $\gg_b s/(\log s)^{b-1}$ ranks by the short-interval prime input there. This separation exceeds $2n^\lambda$ eventually.

An interval with no switch in its row-$d$ cut would have $\Delta^{d+1}g=0$ in parity wherever defined there. Raising this order to the next dyadic gives an actual gap-bit period at most $2(d+1)$ there. This contradicts the short-window mismatch since $2(d+1)\le Y^{1-\eta}/2$ for some fixed $\eta>0$. Translate the switch columns back. Only the parity tests transfer. We read all heights on the original support.

**Case $\beta$ attained, including $\beta=1/2$.** We get the following stronger conclusion. For each fixed quantity of desired switches, at $\gg\log n$ dyadic widths $B$ in **any** fixed power band $[n^a,n^b]$ with $\lambda<a<b<1$, they can be chosen at distance at least $B$ with **mutually distinct residues modulo $B$**, simultaneously in the sense of a separate selection for every $d\le n^\alpha$ at the very same widths. This follows from [prime rank in power bands](GILBREATH-RANK-BANDS.md) and the binary argument next. The two cases exhaust all possibilities by the functional equation and existence of nontrivial zeros.

## A matching of physical blocks to residues

**PROVED for arbitrary binary data.** Take $B>d+1$ dyadic. Make a bipartite graph out of the observed switches at $u+j$, $0\le j<s-d$. Write $j=hB+\ell$ with $0\le\ell<B$. Put an edge between block $h$ and residue $\ell$ for this switch. Let $\nu_B$ be the maximum matching size. If $\rho_B$ is the rank of the matrix of adjacent row XORs on any aligned width-$B$ rectangle of prime bits $f_i=(p_i-1)/2\bmod2$ inside $[0,n]$, then
$$
                           \rho_B\le4+8\nu_B.                      \tag{1}
$$
Here alignment means rows start at multiples of $B$. After ordering a matching by block and keeping alternate edges, distances are at least $B$ and the residues remain distinct. Thus the unbounded lower bounds on $\rho_B$ from the rank theorem prove the second case. Crucially, $\rho_B$ does not depend on $d$.

To see (1), use the [truncated Pascal column formulas (2)–(3)](GILBREATH-ODD-SUPPORT.md) at depth $d+1$ with $m=s-d-1=vB+w$. The odd entries there are exactly our switches. The interpolant $F=\Delta^{d+1}\sum_{t\le s}(W_t\bmod2)P_t$ in that proof, with $P_t(x)=\binom xt\bmod2$, has the following structure on $i=u+qB+r$, $0\le r<B$.

* Every term except its own residue $\ell$ has vertical factor $P_v(q)$ or $P_{v-1}(q)$. The possible endpoint correction at $m$ costs only $P_v(q)$.
* In its own column the term from edge $(h,\ell)$ has vertical factor $K_{v-\epsilon,h}(q)$ in the notation of that proof, $\epsilon=1_{\ell>w}$. Thus for a fixed **block** $h$ at most two additional vertical vectors are used, even across all its residues. Omit nonexistent factors.

Return to the unshifted rank grid. The high argument of $i-u$ has two possible consecutive translations. Taking row XORs on the original labels uses $\Delta^B f=\Delta^{B-d-2}F$ on the indicated indices. This accesses at most one further high row. For the shared factors the three translations together span dimension at most four by $P_{v-1}=\Delta P_v$.

Take the endpoints of a maximum matching. They cover every edge, since an uncovered edge could be added. Assign all edges incident to a selected block to that block. Its two extra vectors under at most three shifts cost at most six. For every remaining edge its residue is selected. All extra terms belonging to one such residue can be summed **first** in its one actual column of the unshifted array of $F$. This single vector and its one-step translate cost at most two. Counting the $\nu_B$ selected blocks and $\nu_B$ selected residues proves (1). The argument distinguishes repeated entries in one physical cluster from repeated entries in one residue class.

## Consequences for the exceptional winner

At an **even first failure** let $h=W_n$ and let $k$ be the last positive date on the path to $X=h+1$ before the final payment of one at $s+1$. If $k\le n^\alpha$, every entry of the row-$k$ support is divisible by $X$ by [route gcd](GILBREATH-ROUTE-GCD.md). Thus for every $k\le d\le n^\alpha$ there are unboundedly many separated **odd multiples of $X$** on row $d$, and likewise on the next row. No cap is required.

If in addition $\gcd(m_k,X)=1$, where $m_k$ is the amount paid at $k$, the entire row-$(k-1)$ base in the support has one common residue $m_k\bmod X$. Both parents at every comparison are strictly positive. Apply the result at $d=k-1$. There are unboundedly many separated **paid** comparisons at date $k$, with outputs odd multiples of $X$ and actual top sources at least $X+1$. This applies in particular to every sufficiently late [three-date even arrival](GILBREATH-FOUR-DATES.md), and to four-date even arrivals beginning $1,2$ since the third date then lies in the same forced interval and satisfies the same coprimality. The conclusion for those arrivals uses the uniform shallow primitive-cut input in that note. In the special base $\{1,4\}$ this produces separated actual threes.

**OPEN.** Only one of the simultaneous comparisons is guaranteed to be the selected winner's payment. The theorem forces a growing number of other supporting intervals, even if the selected source has enough height to pay just a few times. Summing those other losses against this source would misuse disjointness. Neither (1) nor the late odd-payment theorem excludes an even $W_n=2$ through a deep strip of multiples of three.
