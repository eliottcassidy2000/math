# Forward coalescence sieve for ordinary Collatz delay records

A record is a starting integer whose **ordinary** number of steps to hit 1 is finite and strictly greater than that of every smaller start, with nonhitting starts assigned infinite time. This complements the [inverse generating series and splice test](../collatz_total_record_generating_functions_20261129/README.md). Neither argument assumes that every start hits 1.

## The offset dictionary

For the shortcut map T (even: n/2; odd: (3n+1)/2), a parity word of length j with h odd bits acts by $T^j(n)=(3^h n+C)/2^j$ in $j+h$ ordinary steps, provided the prefix does not pass 1. Word offsets begin at zero and append via $C\mapsto C$ for an even step and $C\mapsto3C+2^j$ for an odd step. The word's starting residue modulo $2^j$ is exactly $-3^{-h}C$. Inductively each known prefix residue has two lifts, with opposite next parities because the next inputs differ by the odd number $3^h$. Compare [Terras on parity residues](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/30/3/101028/a-stopping-time-problem-on-the-positive-integers).

Let $D_{j,h}[r]$ be the largest offset in the bucket $C\equiv r\pmod{3^h}$. Initialize $D_{0,0}[0]=0$. Every retained $C$ feeds the next even bucket with $C$ and the next odd bucket with $3C+2^j$. Take the maximum in each destination. This discards nothing needed to compute later maxima: an offset difference divisible by $3^h$ remains such on appending even and becomes divisible by $3^{h+1}$ on appending odd. Two different words of the same weight cannot have the same offset, since they would then have the same starting residue.

## Exact finite-depth contest, including different ordinary prefix lengths

Given $n$, compute $y=T^j(n)$ and its odd count $o$. If $y>2$, neither this prefix nor any other positive prefix to $y$ can have visited 1: the shortcut orbit after 1 stays in $\{1,2\}$. For each $h\ge o$ set
$$
C_h=D_{j,h}[2^j y\bmod 3^h],\qquad m_h=(2^j y-C_h)/3^h
$$
if the entry exists. By the parity-word congruence, $m_h$ has the winning word and reaches $y$ at depth $j$. In particular $m_h>0$: the parity congruence and affine formula hold also on the integers, and the nonpositive integers are forward invariant. This is the least starting value taking any depth-$j$, weight-$h$ route to $y$.

Thus **the test rejects exactly those starts with a smaller equal-depth competitor taking at least as many ordinary steps to the common endpoint**, for $y>2$. Such a competitor $m_h<n$ has $\tau(m_h)=\tau(n)+(h-o)$ when $\tau(n)$ is finite. This is a certificate of nonrecord, not a sufficient test for being a record. An exclusion earned at a shorter prefix is kept, even if the trajectory later visits 1. The shortcut depth and the elapsed ordinary time are not interchangeable.

* Equal weight: the word 1100 for $n\equiv3\pmod {16}$ has offset 5. The word 0101 has offset 14. Starting at $n-1$ takes the same six ordinary steps to $(9n+5)/16$. This rules out the full class for $n\ge19$ but not the record 3.
* Different weights: at $j=12$, 4161 takes 18 ordinary steps to 742, and 1387 takes 19. The equal-weight dictionary does not reject 4161 at that depth; the stronger test does.

## Unconditional counting bound, with a log saving

On the shell $2^j\le n<2^{j+1}$, each residue appears once. If its word contains an odd bit, then $T^j(n)\ge3n/2^j\ge3$, so the test applies without any safety margin. All-zero is already its own bucket maximum. Therefore a shell has at most
$$
B(j)=\sum_{h=0}^j\min\{\tbinom jh,3^h\}
$$
strict finite records. There are at most $3^h$ bucket maxima at weight $h$ and at most $\binom jh$ words.

Let $g=\log_2 3$, let $H$ be binary entropy in bits, and let $\theta\in(1/2,1)$ solve $H(\theta)=g\theta$. Put $\rho=g\theta$ and $\alpha=g/[2(g-H'(\theta))]$. Take
$$
k=\left\lfloor\theta j-\frac{\log_2 j}{2(g-H'(\theta))}\right\rfloor .
$$
For $h\le k$ the geometric sum is $O(3^k)$. For $h>k$ the successive binomial ratios are uniformly bounded away from 1 for all sufficiently large $j$, since $k/j\to\theta>1/2$. These terms total $O(\binom j{k+1})$. Stirling with $k/j$ bounded away from the endpoints gives a factor $j^{-1/2}$; the tangent estimate by concavity, $jH((k+1)/j)\le jH(\theta)+(k+1-\theta j)H'(\theta)$, then makes that second bound $O(2^{\rho j}j^{-\alpha})$, the same as the first. Summing shells gives
$$
\boxed{R(X)=O\!\left(\frac{X^{0.9653844417\ldots}}{(\log X)^{0.3562065654\ldots}}\right)}.
$$
These exponents come from an upper bound on surviving candidates, not a prediction of the true record count.

## Replay

Run `node replay.js` (no packages). Counts below are for the full shell at each depth, not for starts below that shell.

| Depth | Shell size | Same weight survives | Mixed weights survive | Odd, same weight | Odd, mixed weights |
|---:|---:|---:|---:|---:|---:|
| 8 | 256 | 127 | 85 | 61 | 61 |
| 12 | 4096 | 1535 | 1026 | 786 | 760 |
| 16 | 65536 | 19275 | 12846 | 10146 | 9661 |
| 20 | 1048576 | 246912 | 164569 | 132429 | 124926 |

An independent ordinary-step scan through one million found 44 records, last $(837799,524)$. The mixed-weight sieve preserved all 455 checked record/depth pairs. The proof does not depend on the scan.

A useful next target is to bound the number of endpoints at which no higher-weight row is occupied. The binomial/entropy estimate uses none of the competition between rows, so the observed extra exclusions are not credited in the exponent. The interface is similar to the guarded Chan–Pak transfer tables: the endpoint is the guard, while ordinary time is the payload. Here the order has a firm meaning (a smaller start with no smaller delay), so discarding a state comes with an exact certificate.

