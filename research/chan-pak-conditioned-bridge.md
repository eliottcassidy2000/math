# The 63.813% law after asking for the answer across a cut

**PROVED.** The [universal content density](chan-pak-universal-content-density.md) persists after imposing a growing odd modulus on an actual joined height. It can be combined with a sieve on the two coordinates of the left root. Here the sample space is the **left binary word**, with a fixed right tournament. Equal heights retain their multiplicities.

Take an apex beating sites $i$ of a transitive chain on $n$ vertices when $w_i=1$, with $w_0=1,w_{n-1}=0$. Leave $k$ consecutive interior bits free and fair, fixing all other letters arbitrarily. Write $H=P(1)$ for its Hamilton count and $G$ for the gcd of $(j-1)!f_j$ from the [intact-block theorem](chan-pak-independent-questions.md). Its converse rooted at the apex has port
$$
        (H,U),\qquad U=1+\sum_{i=0}^{n-1}(1-w_i)2^i .
$$
Indeed the first path in a two-path split before taking the converse must end at the apex. It is either the singleton apex or has a last chain site $i$ losing the bit test, with every earlier site free to be in either part. In particular different words give distinct ports even after conditioning.

Take an arbitrary actual right port $(b,v)$. The [single reversed edge](chan-pak-prime-port-matching.md#a-port-and-a-scale) with a left sink gives
$$
                         J=bH+2vU .
$$
It cuts the left block at its root, so $G$ is a property of the block *before* this join. It is not in general a divisor of $J$.

There are absolute $C,\delta,c>0$ such that, uniformly for $k\ge C\log(n+2)$, odd $1\le m\le e^{\delta k}$ with $\gcd(b,m)=1$, and any prescribed integer $z$,
$$
          \Pr(J\equiv z\bmod m)=\frac1m(1+O(e^{-ck})).             \tag{1}
$$
Given this event, the set of primes dividing $G$ tends in total variation to independent inclusions with the following probabilities, where $d=(\ell-1)/2$ at each odd prime $\ell$.
$$
 \Pr_*(\ell\mid G)=
 \begin{cases}
   \ell^{-d} & \ell\nmid\gcd(m,v),\\
   0 & \ell\mid\gcd(m,v),\ \ell\nmid z,\\
   \ell^{1-d} & \ell\mid\gcd(m,v,z).
 \end{cases}                                                     \tag{2}
$$
This is a comparison to a varying product law as $n\to\infty$. In particular if $v$ is also a unit modulo $m$, the limiting probability of $G=1$ is the **same 0.63813001617756565597…** for every requested residue, even zero. If $3\mid\gcd(m,v,z)$ the probability is identically zero. The argument includes the specialization $(b,v)=(1,0)$ for $J=H$ as a formal linear observable.

**Simultaneous sieve.** Suppose additionally that the number of distinct primes dividing $\gcd(m,z)$ is bounded, in particular for $z=p$ or $7p$ with $p$ prime. Still conditioning on the answer, exclude both $\ell\mid G$ and $\ell\mid\gcd(H,U)$ at odd primes through $e^{\delta k}$, shrinking $\delta$ and increasing $C$ if necessary so that this includes every possible prime of $G$. The surviving fraction equals $\prod_{\ell>2}(1-B_\ell)+o(1)$ over primes, where
$$
 B_\ell=
 \begin{cases}
    \ell^{-d}+\ell^{-2}-\ell^{-d-1} & \ell\nmid m,\\
    \ell^{-d} & \ell\mid m,\ \ell\nmid v,\ \ell\nmid z,\\
    1/\ell & \ell\mid m,\ \ell\nmid v,\ \ell\mid z,\\
    0 & \ell\mid m,\ \ell\mid v,\ \ell\nmid z,\\
    1/\ell+\ell^{1-d}-\ell^{-d} & \ell\mid\gcd(m,v,z).
 \end{cases}                                                     \tag{3}
$$
The lower bound stays positive uniformly for the two prime families with $p>3$. The only nonsummable size $1/\ell$ occurs at the bounded list dividing $\gcd(m,z)$. Thus $\gg 2^k/m$ distinct left ports survive. Larger prime factors of $\gcd(H,U)$ are not tested.

## Proof at the fixed places

At odd $\ell$ the test $\ell\mid G$ means $H=Y_2=\cdots=Y_d=0$ modulo $\ell$, where $Y_j=P(j)/j^{n+1}$. See the [profile formulas](chan-pak-independent-questions.md#2-independent-choices-at-the-finite-places). The comparison law samples $(H,U,Y_2,\ldots,Y_d)$ uniformly and independently at each place, subject only to the equation $bH+2vU=z$ modulo $\ell$ when $\ell\mid m$. Its zero tests directly give (2) and (3). For example, if $v$ is a unit and $\ell\mid m$, fixing $H$ determines $U$. At residue zero, $H=0$ itself is already enough to fail primitivity.

Here is the justification for this law when $m$ grows. Fix a finite set of test primes and denote their product by $D$. Include also the Fourier expansion of $J\equiv z\bmod m$. A typical combined phase, in $\mathbb R/\mathbb Z$, is
$$
      \alpha H+\theta U+F,
$$
where $F$ consists of fixed-place $Y_j$ characters. Let $a$ be the order of $\alpha$. The corresponding bridge character has order dividing $aD$, because $b$ is a unit modulo $m$. Thus bounded $a$ gives bounded orders for **all** coordinates and only boundedly many combined characters, with constants allowed to depend on $D$.

At bounded orders the [slot prescription switches](chan-pak-independent-questions.md#2-independent-choices-at-the-finite-places) give exponential cancellation for every nontrivial phase involving $H$ or $Y_j$. Choose gaps additionally divisible by the order of 2 modulo the denominator of $\theta$. Then each switch preserves $U$ there. The same independent equal-probability hidden switch argument applies. A pure nonzero $U$ character of odd order $t$ costs $O(t/2^k)$ by summing a geometric progression, since the free bits enumerate consecutive integers multiplied by a power of two.

For all sufficiently large $a$ depending on $D$ we need a bound $O(e^{-c_1 k})$ with $c_1$ **absolute** for $k\gg\log a$. The construction below gives it. Consequently after Fourier expansion the bounded-order errors cost $O_D(e^{-c_D k}/m)$ and the others $O_D(e^{-c_1 k})$ in each joint event. The zero-character terms are exactly the comparison law times $1/m$, by character orthogonality on independent uniform coordinates modulo the common periods. This proves (1) by taking $D=1$, and proves all finite conditional projections with the same choice of $\delta$.

## Uniform cancellation, including moving test primes

Use the [two-slot argument](chan-pak-universal-content-density.md#two-slots-suffice-for-the-moving-tail). Its Cauchy–Schwarz difference kills the linear $U$ term without cost. Recall that on each side of a pivot interval, applying a fixed integer shift polynomial $Q(S)$ leaves a progression of test coefficients. The difference of the two amplitudes isolates that pivot interval. The proof there uses only the following bounds, also valid for an odd composite order $A$ when the base is 2.

* On $L=\lceil\log_2 A\rceil+3$ sites the list of amplitudes of energy below $\epsilon L$ has size at most $A^\eta$, for arbitrary fixed small $\eta$ by taking $\epsilon$ small. The centered carry list proof uses $2^{L-1}>A$ and invertibility of 2.
* If the local jump is a multiple of order $M$ of the binary pivot sum, an interval of $l$ pivot bits with $2^l<M$ gives maximum atom $2^{-l}$ by ordinary binary uniqueness. For base $3/2$ and prime order $M$ use $3^l<M$ instead, as in the cited proof.
* If $M\ge A^{1/3}$ take $l=\lfloor(\log_3 A)/4\rfloor$. Both adjacent tests being low energy then requires a jump in a set of at most $A^{2\eta}$ values. These necessary conditions are independent across disjoint groups. Otherwise the test product costs $A^{-c_2}$ by the cosine bound, using $\|Q\|_1=O(1)$. With $\gg k/\log A$ groups the resulting bound after Cauchy–Schwarz is $O(e^{-c_1k})$.

For the fixed-place argument take $A=a$. Beyond distance one the $H$ kernel has bases $2,1/2$. All other kernels are periodic modulo their respective primes, since $1\pm1/j$ are units there for $2\le j\le d$. Take $T$ a common multiple of their periods (or one) and
$$
                      Q(S)=(S^T-1)(2S-1).
$$
It kills the periodic terms and the reverse base. The surviving jump at 2 has order $a/\gcd(a,3(2^T-1))\ge a^{1/3}$ for sufficiently large $a$ depending on $D$. Use tests longer by $T+1$ sites. This costs an absolute factor for $\log a\ge T+1$, and $\|Q\|_1\le6$ independently of $D$. This bounded coefficient norm is needed when taking the finite truncation arbitrarily far out.

For the tail of (2) take one sufficiently large prime $\ell$, expanding the joint event $J=z\bmod m, H=Y_2=0\bmod\ell$. Now $F=\xi Y_2$ with $\xi$ of order $1$ or $\ell$, and $a\mid m\ell$. If $\xi=0$ use the preceding proof without fixed slots for large $a$. For bounded $a>1$, a bare switch with increment 1 on $H$ and a translated-by-one copy have $U$ increments $r$ and $2r$ respectively. The two possible phase increments $\alpha+r\theta$, $\alpha+2r\theta$ cannot both have distance less than $\|\alpha\|/3$ from zero. In each disjoint enlarged window choose *one* of the two overlapping candidate starts one step apart by this deterministic phase test before reading any bits. Each chosen pattern has constant positive probability and the hidden switches contract exponentially. If $a=1$ use the geometric progression bound for $U$ at order at most $m\ell$, unless the character is trivial.

When $\xi\ne0$, let $A=\operatorname{lcm}(a,\ell)$. The four bases on either side are $2,1/2,3/2,2/3$. Kill the three undesired bases as in the cited argument.
If $\ell\ge A^{1/3}$ keep $3/2$, which receives only the local contribution of $Y_2$ on the right. The filtered coefficients have order dividing $\ell$, and the jump multiplier has order $\ell$. The carry estimate with $L\ge\lceil\log_2\ell\rceil+3$ gives the same upper bound $A^\eta$ using the length-$L$ lists.
If $\ell<A^{1/3}$ keep 2 instead. The jump now receives both the ordinary $H$ contribution on the right and a reverse $1/2$ term of $Y_2$ on the left. The latter has order dividing $\ell$. The former has order at least $a/|Q(2)|$, as its unfiltered multiplier is $-\alpha/2$ in odd torsion. The combined order is at least $a/(|Q(2)|\ell)$. In fact it is at least $A/(|Q(2)|\ell)$ because the coefficient of $H$ over denominator $A$ has gcd $A/a$ with $A$, and when $\ell\nmid a$ adding an order-$\ell$ term cannot erase any divisor of $a$. Thus the order exceeds $A^{1/3}$ for large $A$. This proves the required absolute cancellation.

For $\ell\mid\gcd(m,v,z)$ we will also use $Y_3$. When its character is nonzero, add $4/3,3/4$ to the base list. All six bases are distinct at sufficiently large $\ell$. For the large-$\ell$ branch keep $4/3$, unique to the $Y_3$ forward kernel, and use $l=\lfloor(\log_4 A)/4\rfloor$. The digit argument clears powers of 3 and reduces modulo 4 at each step. Nonzero carries cost a distance at least $1/7$ at one endpoint and have bounded magnitude. Thus the same estimates hold with changed absolute constants. In the other branch the extra terms never contribute to 2, and change only the constant filter.

The primitive-port tail expands $H=U=0\bmod\ell$ instead and uses exactly the $\xi=0$ argument. Shrink $\delta$ so that $m,\ell\le e^{\delta k}$ leave exponential decay even after multiplication by $m$ to condition, and summation over all $\ell\le e^{\delta k}$. For $G$ we need only $\ell\le n+1$. At moving primes the uniform model now bounds a joint zero of $H,Y_2$ by $1/\ell^2$ except if $\ell\mid\gcd(m,v,z)$, where the bound is $1/\ell$. Similarly $H=U=0$ costs at most $1/\ell^2$ except at $\ell\mid\gcd(m,z)$. The exceptional bound for $G$ improves to $1/\ell^2$ by requiring $Y_3=0$ as well, using the six-base argument. Hence the summed upper tail beyond a cutoff $R$ tends to zero as $R\to\infty$, for (2) without any restriction on $z$ and for (3) with the stated bound on the number of exceptional primes. This proves the conditional laws.

## The remaining quotient

The number of tested words grows exponentially, but their heights need not use the available residues evenly at the full scale of the uncertainty. In particular (1) and (3) do not let us set $m$ equal to a prescribed prime of the same size as $J$. To deduce an exact integer answer in this way still requires a sharper target-specific argument.

**FINITE-EXACT.** Run `python3 -B 04-computation/experiments/chan_pak_conditioned_bridge.py`. The [checker](../04-computation/experiments/chan_pak_conditioned_bridge.py) compares 20 uniform local laws, all 63 strong-endpoint words of chain lengths 2 through 7 joined to a singleton by independent subset counts, and 54 mixed shift-filter jumps. The $2$-jump includes the reversed $1/2$ contribution, even for composite order.

## Keeping the entire left block intact

**PROVED.** There is a second join to which the result applies. Put a new source ahead of the one-apex block and root there. The port is $(H,P(2))$, since an ordered split starting its second part at the source can place the remaining vertices in either of two slots. Join as before using this new root, the appended sink and the right port. The full original one-apex block now remains **homogeneous**, with height
$$
                       J'=bH+2vP(2).
$$
Take $\gcd(m,6b)=1$. Equation (1) still holds for $J'$. In (2) replace $\gcd(m,v)$ by $m$, and $\gcd(m,v,z)$ by $\gcd(m,z)$. In particular, for $z$ a large prime or seven times one, each odd prime of $m$ missing from $z$ completely removes that prime's contribution to the loss. At $7\mid\gcd(m,z)$ the surviving factor is $1-7^{-2}$. The $3$-factor stays $2/3$ here as $3\nmid m$.

For the simultaneous sieve on $G$ and $\gcd(H,P(2))$ through $e^{\delta k}$ use instead
$$
 B_3=1/3,\qquad B_\ell=
 \begin{cases}
   \ell^{-2} & \ell\nmid m,\\
   0 & \ell\mid m,\ \ell\nmid z,\\
   1/\ell & \ell\mid\gcd(m,z)
 \end{cases}\quad(\ell>3).
$$
Indeed at $3$ the second test is redundant by parity of the slot polynomial, and at larger primes content divisibility already forces both coordinates zero. The fixed-place assertions follow at once by taking a uniform slot vector on the hyperplane prescribed by $J'$ if applicable. The bounded-order proof uses the same independent slot switches, with no linear $U$ term.

Here are the changes needed in the large-order argument to justify uniformity. For fixed test primes take $A$ to be the order of the bridge character alone. Its $H$ coefficient has order $A$, and its $Y_2$ coefficient has order $B\mid A$. Kill the fixed test terms by the factor $S^T-1$ as above before studying the four bases of the bridge. No base has a denominator or numerator sharing a factor with $A$. If $B\ge\sqrt A$, retain $3/2$, whose jump has order at least $B/C_D$ for a constant $C_D$ depending on the fixed filters. Otherwise retain 2, whose jump has order at least $A/(BC_D)$, allowing the reverse $Y_2$ contribution. Both bounds exceed $A^{1/3}$ for large $A$ depending on $D$. The carry proof at base $3/2$ works over every order coprime to six: for two lifts with the same carry list the last difference is a multiple of $3^{L-1}$, and 2 and 3 are units. The filter norms stay absolutely bounded.

For moving $\ell$ the combined character on $H,Y_2,Y_3$ has respective orders $a,B,t$, with $t=1$ or $\ell$. Put $A=\operatorname{lcm}(a,B,t)$. Ignore trivial phases. For bounded $A$ the ordinary slot argument gives exponential decay with absolute constants. For large $A$ keep $4/3$ if $t\ge A^{1/4}$, else keep $3/2$ if $B\ge A^{1/3}$, else keep 2. In the middle case the reverse $2/3$ term of $Y_3$ can reduce the jump order by at most $t$, giving at least $B/(Ct)$. In the last case $a\ge A/(Bt)$ and the reverse contribution reduces the jump order by at most $B$, giving at least $A/(CB^2 t)$. Here $C$ is an absolute filter constant. Every chosen jump thus has order at least $A^{1/12}/C$. Use $l=\lfloor(\log_4 A)/32\rfloor$ pivot sites and reduce the energy threshold accordingly. The same exponential cancellation follows, and requiring $Y_3=0$ where $\ell\mid\gcd(m,z)$ again makes the content tail summable.

This version prescribes the enclosing residue and keeps the block intact in the *same* construction. The density is over changing marked blocks, so the theorem does not claim control over the smallest height attainable with a given individual block.

At $m=1$ the last simultaneous survival fraction simplifies to
$$
        \frac23\prod_{\ell\ge5,\ \ell\ {\rm prime}}(1-\ell^{-2})
                 =\frac6{\pi^2}.
$$
Multiply this by $(1-\ell^{-2})^{-1}$ at each prime of $m$ missing from $z$ and $\ell/(\ell+1)$ at each prime of $\gcd(m,z)$. This is a finite-range gcd sieve on the growing family, not full primitivity. For the latter see the different [two-sieve construction](chan-pak-realization-at-a-prescribed-answer.md).
