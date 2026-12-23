# Starting at the answer in Chan–Pak

**PROVED** below are a structural prime criterion, a way to put the desired modulus above the height uncertainty, and an asymptotic law for the number of exact arithmetic partners. **OPEN** is enough simultaneous realization by rooted tournaments. The target is [Chan–Pak, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17), attributed there to bof and Royle.

The closest mechanism is the [two-block law and its three root edits](../05-knowledge/results/chanpak_moving_root_and_module_interfaces_20261128/README.md#3-a-two-block-construction-and-a-finite-negative-test). The two-block test on the original singleton language missed all 27 of its designated targets. Even a locally full modular orbit can need inverses unavailable over the positive integers. Keep the usually discarded second coordinate of a root, allow independent tournament cores, and first construct the *entire matching for the requested answer*. This changes the construction. There is no requirement that a second board simultaneously read two higher.

**Subsequent result.** [The 156-letter construction](chan-pak-primitive-port-growth.md) gives a growing library of distinct primitive ports in every fixed sector. It supplies at least $N^{0.629}$ disjoint exact matches with one realized end for each large prime or sevenfold target, and for all large odd targets with rescaled sectors.

## A port and a scale

For a tournament with root $a$ let $h$ be the number of directed Hamilton paths, $e$ the number ending at $a$, and $g$ the count after deleting $a$. Let $u$ count ordered partitions into two directed paths covering the vertices with the first possibly empty and the second starting at $a$. Splitting at $a$ gives $h\le u$. Taking the second part to be $a$ alone gives $g\le u$. We call $(h,u)$ the port. Its first coordinate is odd by Rédei.

**Exact construction.** For two realized ports $(h,u),(b,v)$ there is a tournament of height
$$
                             H=hb+2uv.                         \tag{1}
$$
Append a sink to the first tournament, retaining its root. This preserves $h$, sets $e=0$, and doubles $u$ by allowing the sink at the end of either part. Use the converse of the second tournament. Point every cross edge left to right and reverse only the edge between the roots. Before reversal there were $hb$ paths. None is lost since the left root cannot finish its block. A path gained by the reversal splits on the left into just the two parts counted by $2u$. On the right the two parts, read backwards in reverse order in the original tournament, are counted by $v$. Their independent choices determine the path.

Fix an odd target $N\ge3$, $S=\sqrt N$. Choose both ports in the sector
$$
        LS\le u\le RS,\qquad \lambda u\le h\le u,\qquad h>0
        \quad(0<L<R\le1,\ R\le2L,\ 0\le\lambda<1).
$$
For example take $L=23/50,\ R=4/5$. Then
$$
      0.4232N\le H\le1.92N,\qquad |H-N|\le0.92N<N .
$$
So the single congruence $H\equiv 0\bmod N$ **forces $H=N$**. More generally if both ports are primitive (each pair has gcd one), $0<H<3N$ even with $R=1$. Equality at $3N$ would force all four coordinates to equal $S$. Oddness rules out $2N$. The congruence is still exact. This is a statement about every pair satisfying the test. Existence of a realizable pair needs a separate argument.

## A structural definition of the primes in the same coordinates

A formal port is a positive integral pair $(h,u)$ with $h$ odd and $h\le u$. It need not come from a tournament. Use the slightly rounded shell
$$
                  \lfloor S/2\rfloor\le u,v\le\lfloor S\rfloor .
$$

**Theorem 1.** Besides 2, the primes are exactly the odd $N\ge3$ for which every representation (1) of $N$ by formal ports in this shell has both ports primitive.

Indeed, a common divisor of either port divides $N$, and its coordinates are smaller than $N$. Conversely write $N=de$ with $3\le d\le e$ odd. Put
$$
 r=S/d,\quad j=\lceil r/2\rceil,\quad (b,v)=(d,dj),\quad
 u=\lfloor e/(2j)\rfloor,\quad h=e-2ju.
$$
Since $r\ge1$, we have $r/2\le j\le r$. This places $v$ and $u$ in the claimed shell. The remainder $h$ is positive odd and at most $2j-1$. For $j=1$ this suffices. For $j\ge2$,
$$
             e=dr^2>12(j-1)^2\ge 2j(2j-1),
$$
so $u\ge2j-1$. Now (1) holds and the right port has gcd $d$. This proves the characterization without any distribution assumption. The rounded shell is used here only. The counts below use the unrounded sector.

The test can hold vacuously for small primes. For 7 the shell has no solution. At the other omitted number, $21=1\cdot3+2\cdot3\cdot3$ is a valid shell solution with a nonprimitive right port. The [omission theorem THM-1370](../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md) excludes simultaneous realization.

## Dimension as probability

Fix a sector. Let $V$ count its formal primitive ports. Given the first port, the second is forced if it exists. Indeed $\gcd(h,2u)=1$ and
$$
                b\equiv Nh^{-1}\pmod{2u},\qquad
                v=(N-hb)/(2u).                                \tag{2}
$$
There is at most one choice $0<b\le RS\le2u$. Check all sector inequalities and primitivity of the returned port. Exchanging the ports is an involution $\sigma$ on the $D$ successful inputs. Thus $D$ counts ordered matches, with a fixed point counted once. No independence between endpoints is assumed.

Let $A$ be the number of distinct available primitive ports in the whole sector, $F$ the available ones among the $D$ inputs, and $J$ the number of ordered matches realized at both ends. Available means realized by any chosen library of rooted tournaments. Then
$$
                 J\ \ge\ 2F-D\ \ge\ D-2(V-A).                  \tag{3}
$$
On the vector space with the $D$ inputs as basis let $P$ be the diagonal indicator of availability and $U$ the permutation matrix of $\sigma$. Then $P$ and $UPU^{-1}$ commute. Their product has rank $J$ and each factor rank $F$. Divide by $D>0$ to obtain the corresponding uniform probabilities. The inequality is the codimension bound for intersection and is sharp on a matching without fixed points. If $F>D/2$, one pair is forced. If $F=D/2$, one can take one end of every two-cycle and miss them all. Counting multiple witnesses for a port can give a large entropy while adding no dimension here.

## How many answers survive the arithmetic conditions?

Put $[s]_+=\max(s,0)$ and define
$$
 B=\tfrac12(R^2-L^2)(1-\lambda),\qquad
 w(t)=[\log(R/L)-|\log(LRt)|]_+,\qquad
 I=\int_\lambda^1\int_\lambda^1
                 \frac{w(2+xy)}{(2+xy)^2}\,dx\,dy.
$$

**Theorem 2.** For each fixed sector as above, uniformly for odd $N\to\infty$,
$$
   V=\frac4{\pi^2} B N+O(\sqrt N\log N),\qquad
   D=\frac4{\pi^2} I\varphi(N)+O_\epsilon(N^{7/8+\epsilon}).      \tag{4}
$$
The constants may depend on the sector. More precisely, impose primitivity only at the left and let $D_d$ count matches where $d$ divides both right coordinates, for any $d\mid N$. Then
$$
                D_d=\frac4{\pi^2}I\,\frac Nd+
                                  O_\epsilon(N^{7/8+\epsilon}). \tag{5}
$$
Thus for $I>0$ the arithmetic matching is nonempty for all sufficiently large odd $N$, since $N/\varphi(N)\le\tau(N)=N^{o(1)}$.

**Proof.** The mean of $\varphi(2u)/(2u)$ up to $Y$ is $4/\pi^2+O(\log(2Y)/Y)$, by summing $\tfrac12\sum_{j\mid u,\ j\text{ odd}}\mu(j)/j$. Counting the units $h$ in their interval modulo $2u$ costs an endpoint error $O(\tau(2u))$ by inclusion-exclusion. Partial summation gives the first estimate.

For fixed $u$ put $m=2u$, $a=N/d$. Write $b=db'$, $v=dv'$. Count $h$ coprime to $m$ and $b'\equiv a h^{-1}\pmod m$, with $v'$ forced. Oddness of $b'$ is automatic. In any axis-parallel rectangle of side lengths at most $m$, the count equals its area times $\varphi(m)/m^2$ with error
$$
                 O_\epsilon(m^{1/2+\epsilon}\sqrt{\gcd(a,m)}).
$$
Indeed the zero Fourier frequency for the $b'$ interval uses the unit count just given. For nonzero frequencies use the incomplete inverse sum bound in [I. E. Shparlinski, *Primitive Points on a Modular Hyperbola*, Lemma 2](https://www.impan.pl/shop/en/publication/transaction/download/product/85750#page=3) with coefficient $ka$. This costs $m^{1/2+o(1)}\sqrt{\gcd(ka,m)}$ before the normalized interval Fourier weight $O(1/|k|)$. Use $\gcd(ka,m)\le\gcd(k,m)\gcd(a,m)$ and
$\sum_{1\le k\le m/2}\sqrt{\gcd(k,m)}/k\le\tau(m)(1+\log m)$ by grouping divisors. Shifting either endpoint changes the real-length convention by at most a bounded rounding cost in the main term.

The admissible interval for $b'$ at real $0<h\le u$, $h\ge\lambda u$, is cut out by
$$
 \frac{\lambda N}{d(2u+\lambda h)}\le b'\le\frac{N}{d(2u+h)},
 \qquad
 \frac{N-2uRS}{dh}\le b'\le\frac{N-2uLS}{dh},
 \qquad 0<b'\le RS/d .
$$
Each bound clipped to $[0,RS/d]$ is monotone. The maximum of the lower and minimum of the upper bounds have total variation $O(S/d)$, allowing empty intervals. Split the $h$ interval into $\lceil N^{1/8}\rceil$ equal slabs. Use inscribed and enclosing rectangles, omitting empty ones. The difference in areas is $O(N^{7/8}/d)$ per $u$ by the slab width times the sum of variations. After multiplication by $\varphi(m)/m^2$ this costs $O(N^{3/8}/d)$ per $u$. The sum of the rectangle discrepancies over all slabs and $u$ is $O_\epsilon(N^{7/8+\epsilon})$ since $a$ is odd and
$$
    \sum_{u\le S}\sqrt{\gcd(a,2u)}
       \le \sum_{j\mid a}\sqrt j\,\lfloor S/j\rfloor\le S\tau(N).
$$

For the main term substitute $x=h/u,\ y=b/v$ so $v=N/(u(2+xy))$ and $b'=Ny/(du(2+xy))$. The Jacobian for $(h,b')$ is $2N/(d(2+xy)^2)$. Thus the contribution at $u$ is
$$
 \frac{\varphi(2u)}{2u}\frac{N}{du}
 \int_\lambda^1\int_\lambda^1
 \frac{\mathbf 1\{LS\le N/(u(2+xy))\le RS\}}{(2+xy)^2}\,dx\,dy .
$$
At fixed $t=2+xy$, sum $1/u$ with the totient weight over the intersection of $[LS,RS]$ and $[S/(Rt),S/(Lt)]$. In log coordinates both intervals have length $\log(R/L)$ and their centers differ by $|\log(LRt)|$. The weighted sum is therefore $4w(t)/\pi^2+O(\log N/S)$ by partial summation. This proves (5). Any gcd on the right divides $N$, so Möbius inversion gives (4), absorbing the divisor count into $\epsilon$.

## What the local entropy computes

The prompts [DEFINITION, layer 4](https://github.com/Foundation-0/definition/blob/main/DEFINITION.md) and [ROOT_ISOLATION](https://github.com/Foundation-0/definition/blob/main/ROOT_ISOLATION.md) motivate charging an intersection by its index and separating a dependency from the conclusion sought. No existence theorem about number fields is needed for (1)–(5). Here the archimedean restriction contributes $I$, the parity and left primitivity contribute $4/\pi^2$, and each prime $\ell\mid N$ supplies one further local loss.

Specifically, sample the $D_1$ directed solutions uniformly, assuming $I>0$. The event that every prime in a subset of the prime divisors of $N$ divides both right coordinates has probability
$$
                     1/d+O_\epsilon(N^{-1/8+\epsilon})
$$
where $d$ is their product. This is an additive estimate, not relative independence for rare events. Conditioning on right primitivity costs
$$
             \log D_1-\log D
             =\sum_{\ell\mid N,\ \ell\ \mathrm{prime}}
                     -\log(1-1/\ell)+o(1)
$$
in uniform entropy. For prime $N$ the loss is exactly zero. For $N=7p$ with $p$ prime tending to infinity the surviving fraction tends to $6/7$. There is only **one** power of $1/\ell$ in the bad fraction even though two coordinates must vanish. Once the left port is primitive, one linear relation between the two right coordinates already holds modulo $\ell$.

An elementary version on a single finite group gives the same structural theme. An integer $n>1$ is prime iff every nonzero scalar in $\mathbb Z/n$ preserves the entropy of a uniform element under multiplication. Indeed the kernel of scalar $c$ has size $\gcd(c,n)$ and the image is uniform, so the loss is exactly $\log\gcd(c,n)$. Theorem 1 detects nontrivial common divisors inside a bounded **positive** representation of the requested integer itself.

## A sufficient density statement and the experiment

**CONDITIONAL.** Write $\rho=I/B$. By (3) and (4), either of the indicated lower bounds on $A/V$, enforced in its own column for all sufficiently large primes $p$, suffices in that lane. Any row can be used separately.

| $L,R,\lambda$ | certified $\rho$ lower bound | $N=p$ | $N=7p$ |
|---|---:|---:|---:|
| $1/2,1,0$ | 0.32049 | 84% | 86.3% |
| $0.46,0.8,0.6$ | 0.13523 | 93.3% | 94.3% |
| $0.46,0.8,0.7$ | 0.09883 | 95.1% | 95.8% |

Indeed it suffices to stay a fixed margin above $1-\rho\varphi(N)/(2N)$. A theorem in both lanes would still need to cover the finite prefix up to its threshold. The reduction uses ordinal products, whose counts multiply, and the sporadic factors $49,63,343$ as in the remarks to [THM-4950, ternary Chan–Pak lane reduction](../01-canon/theorems/THM-4950-ternary-chan-pak-lane-reduction-and-order-ten-census.md). For the two infinite lanes the finitely exceptional inputs include the deliberately excluded $7,21$.

**FINITE-EXACT.** The [volume certificate](../04-computation/experiments/chan_pak_port_volume.py) uses a $128\times128$ rational grid. On each square enclose $t=2+xy$ by its corner values $a,b$. Bound $w(t)$ below by $[\log z]_+$ with $z=\min(R^2a,1/(L^2 b))$. For $z>1$, truncate the positive series $2(s+s^3/3+s^5/5+\cdots)$ at degree five with $s=(z-1)/(z+1)$. Divide by $b^2$ and round down before summing. The same script independently enumerates the nonprimitive shell criterion for odd $3\le N\le3001$.

The [matching census](../04-computation/experiments/chan_pak_prime_port_matching.cpp) uses all rooted tournaments through order ten, then augments each by zero, one or two edits $P,K,M$ from the root interface. In the last row of the density table the augmented counts are

| $N$ | $V$ | $D$ | $A$ | forced by $D-2(V-A)$ | $F$ | actual $J$ |
|---:|---:|---:|---:|---:|---:|---:|
| 30000001 | 781099 | 77628 | 743452 | 2334 | 73710 | 70012 |
| 210000007 | 5469658 | 465278 | 5288944 | 103850 | 450897 | 436982 |
| 32000011 | 833216 | 83008 | 793957 | 4490 | 78851 | 74910 |
| 224000077 | 5833884 | 494288 | 5630232 | 86984 | 478210 | 462612 |

These are ordered integer port matches. Duplicate tournaments realizing one port count only once at that endpoint. Each successful join needs at most 25 vertices. The sign of the lower bound can change with the sector. For $N=32000011$ in the first row, $V=4862253$, $A=3372626$ and $D=1566673$. The crude bound is negative while $F=987800>D/2$ and $J=605231$. Thus tracking the question selected by the answer already saves a substantial loss.

To reconstruct the library, take an ordinary core $C$ of sizes 2 through 9 and a new vertex beating exactly $W\subseteq C$, then take the converse and root at that vertex. Every rooted tournament of the relevant orders arises this way up to isomorphism. Let $g=H(C)$, $S_j,E_i$ count full paths starting at $j$ and ending at $i$ respectively, and $f_{ij}$ count ordered nonempty two-path splits of $C$ ending the first part at $i$ and starting the second at $j$. By cutting at the new vertex the registers are
$$
 h=\sum_{i\notin W} E_i+\sum_{j\in W}S_j+
      \sum_{i\notin W,j\in W}f_{ij},\quad e=\sum_{j\in W}S_j,\quad
 u=g+\sum_{i\notin W}\left(E_i+\sum_jf_{ij}\right).
$$
The small states $(1,1,1,1),(1,0,2,1)$ supply the remaining orders. All edits are monotone in $u$ since $u\ge g$, making the cutoff $u\le12000$ safe for the sectors printed. Reproduce from the root with nauty's `gentourng` in the path.

```sh
python3 -B 04-computation/experiments/chan_pak_port_volume.py
c++ -O3 -std=c++17 04-computation/experiments/chan_pak_prime_port_matching.cpp -o /tmp/cp-port
(for n in 2 3 4 5 6 7 8 9; do gentourng -q "$n"; done) | /tmp/cp-port
```

**OPEN.** A fixed finite library eventually covers none of a growing sector. One needs a growing family of distinct ports with adequate density, or just an available set meeting its own image under (2). The [endpoint inverse](chan-pak-endpoint-inverse.md) addresses multiplicity, the [inverse reversal estimate](chan-pak-inverse-reversal-lattice.md) controls a different thin projection, and [uniformity for all conductors](chan-pak-all-conductors.md) has a provable scale barrier. None of these by itself supplies the missing intersection.
