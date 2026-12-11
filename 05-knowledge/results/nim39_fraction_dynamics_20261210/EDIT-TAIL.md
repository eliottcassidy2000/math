# Every nonzero finite Nim edit has infinite mean Collatz output length

Let $Q$ be the ordinary accelerated Collatz parity itinerary, $X$ Haar in $\mathbb Z_2$, and $H(d,X)$ the binary length of $Q(X)\oplus Q(X\oplus d)$, with $H(0,X)=0$. Equivalently $H$ is the first time after which the two itineraries agree forever. The cited coalescence theorem makes $H$ finite almost surely for every finite mask $d$. The number of *bits of precision* this operation needs has an infinite half-moment, even when its input has just one bit. [THM-4581, Haar coalescence](../../../01-canon/theorems/THM-4581-haar-coalescence-affinely-related-collatz-orbits-merge-almost-surely.md) · [Finite-edit map and its inverse](TAIL-EDITS.md)

**PROVED.** For every ordinary integer $d>0$ and every $p\ge1/2$, $\mathbb E_X H(d,X)^p=\infty$. If $D$ is instead uniform on $0,\ldots,2^k-1$ independent of $X$, there is an absolute $c>0$ such that for all $k\ge1$, $n\ge1$,
$$
 \Pr(H(D,X)>k+n)\ \ge\ c\min(1,\sqrt{k/n}).
$$
For every fixed $\lambda>0$ the more precise asymptotic lower bound is
$$
 \liminf_{k\to\infty}\Pr(H(D,X)>k+\lfloor\lambda k\rfloor)
     \ \ge\ \frac2\pi\arctan\frac1{\sqrt{2\lambda}}.
$$
In particular no fixed linear multiple of the input width is an upper cutoff holding with probability tending to one. For example, the limiting lower bound on the 99th percentile of $H/k$ is $1+\frac12\cot^2(\pi/200)>2027$. This bound concerns Haar inputs and exact equality of all subsequent output bits; a short finite observation can miss an eventual disagreement.

To prove the claims expose the first $k$ raw bits of $X$ and $X\oplus d$, taking $d<2^k$. Above these bits the two raw addresses share the same Haar tail $Y$. At time $k$ their Terras iterates are $3^{m_1}Y+b_1$ and $3^{m_2}Y+b_2$, with $m_i$ the two odd-step counts. Write $J=m_1-m_2$. Conditional on the prefixes one orbit is Haar, and the other is $3^J$ times it plus a known ternary rational. At each subsequent step the relation is again of this form. Because $3^J$ is odd 2-adically, whether the two parities differ is determined by the current affine intercept modulo two, *before* observing the Haar orbit's next fair bit. On equal parities the count difference stands still. On a mismatch it moves by $+1$ or $-1$ with equal probabilities, using that fresh bit. Thus at successive mismatch steps the count difference follows a simple symmetric walk until it first hits zero. If needed one can adjoin independent fair steps after a stopped sequence; predictable selection also gives a coupling by drawing each mismatch step from its own independent fair stream.

Equality of the two infinite output tails by time $k+n$ requires equal affine slopes there almost surely. Indeed a nonzero difference of slopes would determine at most one value of the shared Haar tail on each conditioned finite prefix. There are countably many prefixes. Thus if the coupled simple walk starting at $|J|$ has avoided zero for its first $n$ steps, equal output tails by physical time $k+n$ are impossible: at most $n$ mismatch steps could have taken place.

For a fixed $d>0$, the low raw prefix $0$ has probability $2^{-k}$. The other low prefix is $d$, whose first $k$ itinerary bits are nonzero by bijectivity and $Q_k(0)=0$. Hence $|J|\ge1$ has positive probability. The simple walk from one avoids zero through $n$ with probability of order $n^{-1/2}$ by reflection and the central binomial coefficient. Summing this lower tail proves divergence for all $p\ge1/2$. This part uses only finite-precision parity bijectivity and fair branch bits; almost sure finiteness uses the cited qualitative theorem.

For the averaged statement the two raw low words are independent uniform words, hence so are their $k$-bit itineraries. Consequently $J$ has the law of $S_{2k}/2$ for a simple symmetric walk $S$. Conditional on $J$, let $W_n$ be an independent simple walk used in the preceding coupling. The reflection principle gives the exact lower bound
$$
     \Pr(-|J|<W_n\le |J|).
$$
Uniformly $\Pr(|J|\ge\sqrt k/2)\ge c_0>0$ by the second and fourth moments. For an integer $j\ge1$ the binomial mass of $(-j,j]$ is at least $c_1\min(1,j/\sqrt n)$ by the central binomial bounds on the inner $\sqrt n$ lattice sites (adjust constants for small $n$). This proves the uniform inequality. For $n=\lfloor\lambda k\rfloor$, the joint central limit theorem gives the probability $\Pr(|Z_1/Z_2|<1/\sqrt{2\lambda})$ for independent standard normals. The Cauchy ratio gives the stated arctangent, including the factor two coming from the variance $k/2$ of the difference of two independent binomial counts.

Applied to the infinite matrix of edit probabilities, each nonzero row carries finite output masks almost surely, yet its length-weighted mass of order $1/2$ is infinite. This describes the tail of a single edit and its average over a full dyadic input cube; it does not assert that the matrix has finite squared Hilbert–Schmidt norm.

## Keeping the base address produces a unilateral shift

**PROVED.** Consider the off-diagonal finite-edit relation as the measure space
$$
  \Omega=\mathbb Z_2\times\{1,2,\ldots\},\qquad \nu=\text{Haar}\times\text{counting}.
$$
The second coordinate labels the other address $x\oplus d$. Apply $Q$ to both addresses, preserving their order as a marked pair, and set
$$
   T(x,d)=\big(Q(x),\,Q(x)\oplus Q(x\oplus d)\big).
$$
On a common conull set this is a measure-preserving injection onto its image. Its pushforward on $L^2(\Omega)$, extended by zero outside that image, is a **pure unilateral shift of countably infinite multiplicity**. The matrix of the edit probabilities is its compression obtained by averaging the base address in every fiber. This identifies two genuinely different executions, namely repeated coding of the same pair and independent resampling of the base address between iterations. [Edit matrix, its grading and compactness](EDIT-MASS.md)

For clarity, the strict grading used here has a short arithmetic proof. Suppose a finite parity edit is confined to $r$ bits and the two decoded raw addresses differ finitely. In fixed parity cylinders the decoded difference has a nonzero Haar slope unless the two parity words have equal weight $w$, so this case has probability zero. At equal weight, a finite difference requires equality modulo $3^w$ of the corresponding canonical endpoints $T_{\rm C}^r(a)$ and $T_{\rm C}^r(b)$, where $T_{\rm C}$ denotes the Collatz step and $a,b$ are the two raw residues in $[0,2^r)$. Both endpoints lie in $[0,3^w)$ by applying the same $r$ branches to $a$ and $a-2^r$: the first stays nonnegative, the second strictly negative. The endpoints are therefore equal, and the raw high tails coincide. For $r\ge2$ write $a=2^{r-2}j+a_0$ with $0\le j<4$ and let $v$ be the final two-bit parity word. If $u$ is the earlier odd count and $t_0=T_{\rm C}^{r-2}(a_0)$, then
$$
       4T_{\rm C}^r(a)/3^w=j+(t_0+B_v/3^{|v|_1})/3^u .
$$
The four possible normalized offsets are $0,1/3,2/3,5/9$. By the same sign argument $0\le t_0\le3^u-1$, so taking the floor recovers $j$, the two highest raw bits. At $r=1$ a nonzero parity edit cannot have equal weights. Thus a nonzero finite raw edit of length $k$ has output length at least $k+2$ almost surely. All assertions may be made on a single conull family for all finite masks and all integer iterates, by countability and preservation of Haar.

For a measurable set $B\subset\Omega$, counting the image pairs over each fixed first coordinate gives $\nu(TB)=\nu(B)$. The first coordinate is bijective and Haar-preserving; for a fixed first coordinate two different masks give different image masks. Define $Vf=f\circ T^{-1}$ on $T\Omega$ and zero outside it. Its range is the space of functions supported on $T\Omega$. The range of $V^n$ is supported on masks of length at least $1+2n$. Hence the decreasing images have null intersection. Let $E=\Omega\setminus T\Omega$. Its successive images $T^nE$ are disjoint and partition $\Omega$ up to null sets. Transporting a function on each $T^nE$ back to $E$ explicitly gives
$$
        L^2(\Omega)\cong \ell^2(\mathbb N_0;L^2(E)),\qquad
        V(f_0,f_1,f_2,\ldots)=(0,f_0,f_1,\ldots).
$$
The multiplicity space is infinite dimensional because $E$ contains the whole first-mask fiber $d=1$; separability makes it countably infinite. Equivalently, on the space of ordered address pairs, the images of the finite-tail equivalence relation under all positive iterates of $(Q,Q)$ intersect only on the diagonal, up to the indicated conull restriction.

Let $J:\ell^2(\mathbb N_{>0})\to L^2(\Omega)$ embed each sequence as a function constant in its first coordinate. For $K(d,s)=\Pr_X(Q(X)\oplus Q(X\oplus d)=s)$ one has $J^*VJ=K^{\mathsf T}$ in the column-vector convention, by pairing basis vectors. The same-address $n$-step probabilities are $J^*V^nJ$. Resampling the base between steps gives $(J^*VJ)^n$, with the projection $JJ^*$ inserted between successive steps. The former retains all the address information; the latter is compact and quasinilpotent by the column estimates in the companion note. The uncompressed operator preserves the entire $L^2$ norm for every iterate. This comparison specifies exactly which information is discarded by treating a measured edit as a new independent Nim move.

Finally, each finite residue permutation $Q_h$ has finite order. There are therefore arbitrarily large positive powers of $Q$ acting identically on the first $h$ bits of **every** address. At the same times, a typical pair initially differing by a finite nonzero mask of length $k$ differs finitely and has its highest discrepancy at length at least $k+2n$. Recurrence on every bounded observation window and strict drift of the last affected bit occur in the same deterministic dynamics.

## Quadratic entropy growth for independently resampled edits

**PROVED.** Put $S=K^{\mathsf T}$ and retain positive finite masks. For every $1<p<\infty$ there are $C_p,c_p>0$ such that
$$
        \|S^n\|_{\ell^p\to\ell^p}\le
           C_p^n\exp(-c_p n^2)\qquad(n\ge1).
$$
For any starting mask, the order-$p$ Rényi entropy of the resampled mask after $n$ steps is therefore at least $c_p'n^2-O_p(n)$, using natural logarithms. The largest single atom is bounded by the $\ell^2$ norm, so the same quadratic lower bound, with a fixed positive constant, holds for min-entropy and hence for Shannon entropy. The chain length itself satisfies
$$
     \liminf_{n\to\infty}\ell(D_n)^{1/n}
        \ge (1-\tfrac12\log_2 3)^{-1}
        =4.818841679\ldots\quad\text{almost surely}.
$$
In contrast the forward $\ell^1$ norm is exactly one at every time, and 1 is an approximate eigenvalue on $\ell^1$. The mathematical distinction is between probability mass and concentration of that mass at individual edits.

For the norm bound split $S=G+B$ by whether a step at least doubles the bit length ($G$) or increases it by less than this ($B$). Choose any $0<\varepsilon<\log(4/3)/(4\log3)$. The column-mass theorem for $K$ says that with outputs restricted to length at least $r$, the $\ell^\infty$ operator norm of $S$ is at most $C_\varepsilon r^{-\varepsilon}$. Its $\ell^1$ norm is at most one. On inputs of length at least $r$ the bad-step $\ell^1$ norm is at most $Ce^{-cr}$ by the uniform escape estimate with ratio 2. Its $\ell^\infty$ norm is at most one. Interpolation gives the respective $\ell^p$ bounds $C_{p,\varepsilon} r^{-\varepsilon(1-1/p)}$ and $C_p e^{-cr/p}$ in these restricted spaces. Both operators are positive; the same restrictions apply after any specified sequence of preceding steps.

Expand $S^n$ into words in $G,B$. Before the $j$-th good step the length is at least $2^{j-1}$ since all steps increase length. Before the $i$-th bad step the length is at least $1+2(i-1)$ by the strict two-bit gain. A word with $b$ bad steps consequently has norm at most
$$
        C_p^n\exp(-a_p(n-b)^2-b_p b^2)
$$
for positive $a_p,b_p$, after absorbing linear terms into $C_p^n$. Since $(n-b)^2+b^2\ge n^2/2$, summing at most $2^n$ words gives the asserted bound. Applying it to a unit mass and taking $p$-th powers gives the Rényi consequence.

For the almost-sure length bound fix $1<\lambda<(1-\log_2(3)/2)^{-1}$. The conditional probability of a step growing by less than $\lambda$ is at most $C_\lambda e^{-c_\lambda\ell(D_n)}$. Since $\ell(D_n)\ge\ell(D_0)+2n$, these probabilities are summable. Borel–Cantelli shows that only finitely many steps violate this ratio. Let $\lambda$ increase through a countable sequence. Finally the averages $n^{-1}\sum_{j=0}^{n-1}S^j\delta_d$ have unit $\ell^1$ norm and are changed by at most $2/n$ under $S$. The grading excludes a nonzero stationary $\ell^1$ vector. The concentration estimate pertains to independent resampling; its proof specifically uses the fresh conditional transition law after each step.

## A square-root law for the information revealed by a fixed edit

**PROVED.** Fix a nonzero finite mask $d$, let $S=Q(X)\oplus Q(X\oplus d)$ for Haar $X$, and write $H_h(d)$ for the Shannon entropy in bits of $S\bmod2^h$. Then
$$
  \Pr(\ell(S)>h)\asymp_d h^{-1/2},\qquad
  \mathbb E\operatorname{wt}(S\bmod2^h)\asymp_d\sqrt h,\qquad
  H_h(d)\asymp_d\sqrt h .
$$
Thus the countable one-step law has infinite Shannon entropy, even though it is concentrated on masks with finite binary support almost surely. Every fixed Rényi entropy of order greater than one is finite because at least one atom has positive mass. The growth constants can depend on the starting mask. [Exact-order affine merge time](AFFINE-MERGE-TIME.md) · [Five-bit atom bound](WAVELET-LIMIT.md)

Put $k=\ell(d)$. Conditional on the first $k$ raw bits, the upper pair is an admissible affine pair in the merge-time theorem. There are only finitely many such components. On a nonidentity component, the first time the two trajectories meet follows a step with unequal parities: two points on the same parity branch have distinct images. The last differing parity bit therefore records the merge time up to the initial offset $k$. With positive probability the component starts at a positive absolute slope level, for instance at raw residue zero paired with $d$; the latter word has positive weight. This proves the tail statement by the affine theorem. In particular $\mathbb E\min(h,\ell(S))\ll_d\sqrt h$, bounding the expected number of mismatches from above. The entropy of $\ell(S)$ is finite: compare with the probability proportional to $(1+n)^{-2}$ and use $\mathbb E\log(1+\ell(S))<\infty$. Given the truncated length, the observed word takes at most $2^{\min(h,\ell(S))}$ values. The entropy chain rule now gives the desired upper bound.

For the lower bound choose one positive-probability component at some fixed initial positive level $i_0$. Take an even $L$ of order $a\sqrt h$, where $a>0$ is a sufficiently small constant. The embedded mismatch walk from $i_0$ reaches $L$ before zero with probability $i_0/L$. The unconditional expected physical time to either endpoint is at most $10i_0L$. Thus the probability of reaching $L$ before zero and before physical time $(h-k)/2$ is at least $i_0/(2L)$ for all sufficiently large $h$. From $L$, stop the embedded walk on leaving the open interval $(L/2,2L)$. The Green function on this interval is bounded by $3L$ at each level, and the sum of $4+v_2(i)$ over its levels is $O(L)$. Its expected physical time to the boundary is therefore $O(L^2)$, uniformly in the offset state at entrance. On the other hand, by the maximal inequality for the centered simple walk, with probability at least $3/4$ it remains inside for $\lfloor L^2/32\rfloor$ jumps. Choosing $a$ smaller if needed also makes the chance that its physical exit time exceeds $(h-k)/2$ less than $1/4$. On the intersection at least $\lfloor L^2/32\rfloor$ mismatches are observed by the full cutoff. Multiplying by the probability of reaching $L$ proves the lower bound $\gg_d L$ on the mean number of mismatches. This occupation argument accounts for the clock time spent at levels with many factors of two.

Finally the five-bit rigidity theorem gives $B_h(d,s)\le (3/4)^{\max(0,\operatorname{wt}(s)/10-2)}$. Taking the expectation of $-\log_2 B_h(d,S\bmod2^h)$ gives a positive constant times the expected number of mismatches, up to an additive constant. This proves the entropy lower bound. The normalized entropy $H_h(d)/h$ tends to zero at rate $h^{-1/2}$ for each fixed nonzero finite mask; the atomless laws from nonfinite inputs can have a positive linear entropy rate.
