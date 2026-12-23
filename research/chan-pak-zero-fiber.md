# Counting the central integer in Chan–Pak

Write $(h,u)$ for the Hamilton count of a rooted tournament and its count of ordered two-path splits with the first possibly empty and the second starting at the root. Take a second port $(b,v)$. The [one-edge join](chan-pak-prime-port-matching.md#a-port-and-a-scale) realizes
$$
                        N=hb+2uv .
$$
Use the [prescribed-partner coordinate](chan-pak-prescribed-partner-density.md#5-many-witnesses-per-possible-error-in-every-binary-class) $e=(b-b_0)/2$, where $b_0=(N-2uv)/h$. We count only exact incidences $e=0$. Our right input is the converse of an apex on a chain, rooted at the apex. Write $W_0(N)$ for the number of distinct right coordinates $v$ in these hits with strong inputs, both of universal content $G=1$, $\gcd(h,u)=1$ and $u/2\le h\le u$. Allow the singleton. The right input is fully specified by odd $v$ and the convention below. We do not count different labelings of the same port.

**Inheritance and boundary.** The [prescribed-partner density](chan-pak-prescribed-partner-density.md) forces collisions at a common error in every binary class. The [two sign-restricted families](chan-pak-realization-at-a-prescribed-answer.md#three-exact-coordinates-and-every-binary-class-of-the-last-error) show that even a growing conditional entropy need not put any mass at zero. The additional coordinate here is the unreduced product split at the exact answer. It forces a divisor of every collision difference. Below are a direct finite lower bound for both prime lanes and an asymptotic concentrated lower bound on a set of rough targets. Neither proves the conjecture.

## The two parent operations

With positive parents and allowing equal inputs, the additive arrow $a\to n$ records $n-a$. Retain the arrow when $a\mid n-a$ and $1<a<n$ to recover proper multiplicative incidence with both factors greater than one. Reading the factorization backwards reverses the retained arrow. This convention is consistent with [THM-362, operation shadows](../01-canon/theorems/THM-362-natural-operation-graph-shadows.md). With distinct parents, the doublings need [separate treatment](chan-pak-wedge-double.md#which-arrows-change).

At $N$ first choose an odd summand $x$, then lift $x=hb$ and $(N-x)/2=uv$. These choices must use the same two rooted objects. The residual $e=0$ asks for an actual crossing of the two product relations at the chosen additive split. The wedge implements that test as
$$
                 (h,2u)\wedge(-v,b)=N .
$$
For a primitive right coordinate, $h=N b^{-1}\bmod 2v$ is forced when $h<2v$. Distinct left questions cannot give this same right answer. More generally if $d=\gcd(b,v)$, divide the right row and $N$ by $d$, then use modulus $2v/d$. This is the deletion of multiplicities used in both proofs.

For an intact block the same operation has different freedom. The [two-reading law](chan-pak-two-intact-readings.md) gives the primitive sieve on simultaneous Cramer coordinates, the divisor labels $p,p^3,p^2qr$ and a model for the three supplied sequences. A nonzero wedge there can rule out a repeated reading. For the [ordinal transfer](chan-pak-exact-multiplicity.md) the two coefficient rows are deliberately parallel. Both **ordinary summands** are preserved, so one hit produces many zero hits. In the [double construction](chan-pak-wedge-double.md) a nonzero determinant instead solves for the two different left roots giving one answer for every continuation. These are distinct questions about the same join.

## Finite lower bound on prescribed primes

**FINITE-EXACT.** For every prime $167<p\le 10^8$, $W_0(p),W_0(7p)\ge1$. In fact in this entire range both ports can be taken primitive and each input satisfies the stronger test $\gcd(P(1),P(2))=1$, where $P(j)$ counts covers in $j$ ordered slots allowing empty slots. This test implies $G=1$ by the [triangular content test](chan-pak-independent-questions.md#1-which-numbers-must-a-block-remember).

Here are minima from the portion of the library with $u<v$, $3\le u$, $v<2^{23}$, a left order through nine and a nonempty binary right word. Each row runs up to $10^8$. A prime attaining each minimum is given in parentheses.

| Start at $p$ | distinct $v$ for $p$ | distinct $v$ for $7p$ |
|---:|---:|---:|
| 500,000 | 1 (556123) | 9 (771997) |
| 1,000,000 | 3 (1351967) | 15 (1170397) |
| 10,000,000 | 19 (10430083) | 22 (88903093) |
| 20,000,000 | 30 (25004201) | 22 (88903093) |
| 55,000,000 | 32 (85569503) | 22 (88903093) |

For $p$ the last prime missed by this library is 441547, and for $7p$ the last missed index is 65447. For the fallback test drop $u<v$, allow a singleton at either end, and enumerate through one million **in the answer**. The only missed odd answers from 23 are
$$
25,27,29,31,33,39,41,43,47,49,55,63,67,69,75,87,101,119,167,231.
$$
This covers the remaining two ranges since $7\cdot65447<10^6$. The threshold 167 concerns the library. No obstruction to actual tournaments at 167 is implied.

**Failure boundary.** If we also impose $u^3\le N$ on the first library, the last missed prime indices are 99997369 and 53200289, respectively. Thus the table is not a claim about the narrower $u\le N^\alpha$, $\alpha<1/3$ or a fixed slope cell of the prescribed-partner theorem.

### Reproduction

```sh
c++ -std=c++17 -O3 04-computation/experiments/chan_pak_zero_fiber.cpp -o /tmp/cp-zero
(for n in 3 4 5 6 7 8 9; do gentourng -cq "$n"; done) | /tmp/cp-zero 100000000
python3 -B 04-computation/experiments/chan_pak_zero_fiber.py
```

The [enumerator](../04-computation/experiments/chan_pak_zero_fiber.cpp) uses nauty's strong unlabeled representatives. It counts by subset recursion and deduplicates ports. The content and gcd tests leave 698496 distinct left ports before the slope and size restrictions and 427544 afterwards. On the right, set $x=v-1$, with $x_i$ its low-first bits. The apex tags are $1-x_i$. Use the shortest representation so the first tag is one and the last zero. Then
$$
 b=1+\sum_{i<j}(1-x_i)x_j(2^{j-i-1}+[j=i+1]).
$$
The analogous [two-slot formula](chan-pak-independent-questions.md#2-independent-choices-at-the-finite-places) replaces the weight by $2^{n-1-d}(3^d+1)$ for $d=j-i-1$ and the initial 1 by $2^{n+1}$ at word length $n$. The tests leave 2347345 distinct right coordinates. A projective-line partition into eight buckets at 7 avoids scanning the entire rectangle twice. For $7p$ choose only $[b:v]=[-2u:h]\bmod7$. For $p>7$ omit that bucket. The running counters saturate at 255, above every reported minimum. In the fallback, deduplicate each answer separately at each $v$.

The [independent checker](../04-computation/experiments/chan_pak_zero_fiber.py) compares both formulas and the actual root coordinate to subset counts for all odd $3\le v<1024$, checks Cramer recovery and direct small joins, and tests the collision equation below on 5507 pairs.

## Many targets with a large exact central fiber

**PROVED.** Fix $0<\alpha<1/3$ and $c=1$ or $7$. There is $\eta>0$ such that for every large $X$ there are at least
$$
                X^{\,3(1-\alpha)/4+0.129\alpha-o(1)}
$$
distinct $N\in[X/2,6X]$ with $c\mid N$, $N/c$ having no prime factor $\le X^\eta$, and
$$
                     W_0(N)\gg_\alpha \frac{X^{0.258\alpha}}{(\log X)^2}.       \tag{1}
$$
Each of the counted right heights $b$ also has no prime factor $\le X^\eta$, hence the right port is primitive through that range, and its full content is one. No claim of full right primitivity is needed. At $\alpha=1/4$ the exponents are $0.59475$ for distinct targets and $0.0645$ for distinct right witnesses at each such target. This supplies actual large fibers at zero on an unbounded set with boundedly many prime factors. The two choices of $c$ are separate conclusions. In particular nothing says the same $N/c$ occurs for both, or that one is prime.

### First moment at zero

Put $U=X^\alpha$ and $Y=2^n$ the first dyadic integer at least $X/U$. By the [content-one box construction](chan-pak-realization-at-a-prescribed-answer.md#the-finite-tests-and-the-real-box) at scale $U$ and fixed modulus, take a set $\mathcal A$ of $L\ge U^{1.258}$ distinct primitive left ports of strong content-one tournaments with
$$
         U/2\le u\le U,\qquad 0.8\le h/u\le0.9,\qquad h=u=1\bmod 7.
$$
Take every even $x$ in $[Y/2,Y)$ as a possible right word, $v=x+1$. Define the target by the **actual** height $N=hb(x)+2uv$. This counts incidences at zero before projecting onto the target axis. Since $1\le b\le v$ we have the stated range of targets.

For each left port first impose $b\not\equiv0\bmod7$ and $N\equiv c\bmod49$. This has a fixed positive density since the coefficient $2u$ is a unit there. For other odd primes exclude $\ell\mid bN$. Here are the sieve details.

The joint distribution of $(b,v)$ modulo each odd $q\le Y^\gamma$ is uniform with absolute point error $O(Y^{-\kappa})$ for absolute $\kappa>0$ and sufficiently small $\gamma>0$. Indeed a nontrivial character on $b$ is the [carry-sieve digit estimate, `1](chan-pak-carry-sieve.md#1-a-digit-estimate-uniform-in-all-the-exterior-bits) at its reduced conductor with an arbitrary linear twist. The two endpoint bits are fixed. A pure $v$ character costs $O(q/Y)$ by the interval sum since the step is two. Fourier inversion gives the assertion.

For squarefree $d$ coprime to 14 use this distribution modulo $49d$. The two zero lines $b=0$ and $hb+2uv=0$ coincide over $\mathbb F_\ell$ exactly when $\ell\mid u$, since the left port is primitive. Otherwise they meet in one point, even if $\ell\mid h$. Thus after the test at seven the local bad fractions are
$$
    g(\ell)=
    \begin{cases}
       1/\ell & \ell\mid u,\\
       2/\ell-1/\ell^2 & \ell\nmid u.
    \end{cases}
$$
The determinant $2u$ measures the gain or loss of one local condition. The normalized error at $d$ is $O(d^2Y^{-\kappa})$. Sum through $Y^\rho$ for a sufficiently small fixed $\rho<\min(\gamma,\kappa/4)$. The error is a negative power of $Y$. The [fundamental lemma of the combinatorial sieve, C1 and C2](https://websites.umich.edu/lagarias/675notes/Estimate5-2015.pdf) applies with dimension at most two uniformly in the port, since $(1-g(\ell))^{-1}\le(1-1/\ell)^{-2}$ and the latter product satisfies C2 by Mertens' estimate. Taking a sufficiently small power cutoff gives $\gg Y/(\log Y)^2$ words per left port. Both $b,N$ are odd. Since any prime of the right content divides $b$ and is at most $n+1$, the right content is one.

Discard words with a constant run longer than $R=\lceil12\log_2 n\rceil$ at a cost $O(Yn^{-11})$ per port. Also discard $v$ with $v/\gcd(v,b)\le U$. The ratio $b/v$ then has only $O(U^2)$ possible reduced fractions. By the [binary slope formula](chan-pak-prescribed-partner-density.md#2-working-backwards),
$$
                      b/v=\sum_{i=0}^{n-1}(1-x_i)2^{-i-1}+O(n/Y).
$$
The $n$-bit fractions on the right are all different on a grid of step $1/Y$. Thus this deletion costs $O(nU^2)=o(Y/n^2)$ since $\alpha<1/3$. Now $v$ determines the left port at fixed $N$ by the wedge calculation above. Call the resulting number of hits $W(N)\le W_0(N)$. We have
$$
                        \sum_N W(N)\gg LY/n^2.                   \tag{2}
$$

### The divisor forced by a collision

Here we improve on applying a scalar collision estimate separately to each left port. We use the reversal sum of [THM-5141, B2](../01-canon/theorems/THM-5141-one-apex-counts-three-quarters-exponent-reversal-graph-energy.md) and the [short collision line](chan-pak-local-sevenfold-counts.md#2-each-collision-line-spends-little-time-in-the-interval). The new saving comes from **summing over the left library only after taking the wedge**.

For an equal-height pair at one left port,
$$
           h(b-b')=-2u(v-v'),\qquad h\mid v-v' .                 \tag{3}
$$
This is the primitive integer kernel of the row $(h,2u)$. In particular the loss of one scalar equation comes with a multiplicative restriction on an additive difference.

Let the two distinct addresses have actual common prefix and suffix lengths $t,s$, read high bit first, and write them $A|i|Z,A|j|Z$ with $w=n-t-s$ middle bits. Put $d=i-j$, $e'=R_w i-R_w j$ where $R_w$ reverses $w$ bits. Both differences are odd and (3) forces $h\mid d$ since $v-v'=2^s d$. Write
$$
   P(x)=\sum_{a<b}x_a x_b(2^{b-a-1}+[b=a+1]).
$$
For even $x$ the right count is $1+x-P(x)$. Splitting the pairs at the two boundaries gives
$$
    C_Z d-h A e'=h(\Gamma(i)-\Gamma(j)),\qquad
    C_Z=(h+2u)2^s-hR_s Z ,
$$
where
$$
    \Gamma(i)=P(i)+(A\bmod2)[i\ge2^{w-1}]+(i\bmod2)[Z\ge2^{s-1}] .
$$
Here $s\ge1$. In particular $|\Gamma(i)|\ll2^w$. The run bound implies $|d|,|e'|\gg2^{w-R}$ by looking below the first differing digit from each end, using oddness for short middles.

Restrict to collisions with $t\ge t_0=\lceil n/4-0.129\log_2 U\rceil$. Then $A\asymp2^t$ and $C_Z/h\asymp 2^s$ uniformly. Comparing the two large terms with the error shows $|s-t|=O(\log n)$. At fixed $i,j,s,t$ and the two extra boundary bits, two solutions for $(R_s Z,A)$ differ by an integer multiple of the primitive direction $(e',-d)/\gcd(d,e')$. Thus per left port the number of solutions is
$$
       \ll n^{O(1)}\left(1+\frac{2^{(n-w)/2}}{M_{ij}}\right),
       \qquad M_{ij}=\frac{\max(|d|,|e'|)}{\gcd(d,e')}.
$$
The two terms require different orders of summation.

* For the constant term, fix the port first. There are at most $2\cdot4^w/h$ ordered pairs with $d\ne0$ divisible by $h$, by counting partners for each $i$. This contributes $O(L4^w/U)$ up to powers of $n$.
* For the progression term, fix the middle pair first. At most $O(U\tau(|d|))=U Y^{o(1)}$ left ports can contribute, since $h$ must divide $d$ and the number of $u$ per $h$ is at most $U$. Now B2 gives $\sum 1/M_{ij}\ll w2^{3w/2}$ over these odd middle pairs. This contributes at most $U Y^{1/2+o(1)}2^w$.

Since $2^w\le n^{O(1)}Y^{1/2}U^{0.258}$ and $L\ge U^{1.258}$, both terms are $\le L Y^{1+o(1)}$. Summing over $s,t$ and including diagonal pairs costs the same bound. This is the squared mass grouped by left port, $t_0$-bit prefix and target. At each target sum over the first two labels by Cauchy–Schwarz. It follows that
$$
                    \sum_N W(N)^2\le L^2 2^{t_0}Y^{1+o(1)} .
$$
Discard the $N$ with fewer than a sufficiently small constant times $L/(Un^2)$ hits. There are $O(UY)$ target integers, so at least half of (2) survives. Another application of Cauchy–Schwarz leaves at least
$$
       \frac{Y^{1-o(1)}}{2^{t_0}}
                 =Y^{3/4-o(1)}U^{0.129}
$$
different targets, proving (1) and the claimed exponent.

**OPEN.** We lower-bounded the central fiber for many integer targets by producing the targets from the witnesses and bounding collisions. We do not control the complement at prime arguments. In particular the sieve excludes small divisors, without selecting exactly one prime factor in $N/c$. A uniform theorem at every prescribed prime would need an additional argument.
