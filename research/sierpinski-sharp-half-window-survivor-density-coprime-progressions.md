# A sharp half-window test for equally spaced coprime packs

Consider a sequence of positive integers $u_n$ on positive indices. Suppose every prime that occurs has a single residue class of occurrences modulo some positive $t_p$. The family $u_n=k2^n+1$ has this property: for odd $p$ occurring at $a$, multiplication by $2^j$ shows that the same prime occurs at $a+j$ precisely on returns of $2^j$ to 1. We need no restriction to one prime per period. The proof below also works for arbitrary labels occurring on residue classes, with "coprime" replaced by "no shared label".

This is an alternative to the [single smooth-period anchor](https://github.com/eliottcassidy2000/abstract-structures/blob/d4ecf24c2531011a8160174dc8b72d4dc250d834/number-theory/sierpinski-78557-smooth-period-obstruction.md). It requires a **relative density between just two finite levels**. It does not establish that density for the outstanding multipliers.

## Local test and quantitative version

Fix $L\ge4$, $q=\lfloor L/2\rfloor$ and $K=\mathrm{lcm}(1,\ldots,L-1)$. For $M\ge1$ let $S_M$ be the residues modulo $M$ not covered by any label of period dividing $M$. Write $\delta_M=|S_M|/M$. For **any** parent $r\bmod M$ mark a child $i\bmod K$ live if $r+iM\bmod KM$ belongs to $S_{KM}$.

**If just the first $q$ consecutive children starting at $i$ are live, the full $L$-term progression starting there with step $M$ is pairwise coprime.** Use any positive lift of the start.

Indeed, a repeated label of period $t$ at distance $j<L$ has $t\mid jM$, so $t\mid KM$. Its occurrences along the progression are one class modulo $h=t/\gcd(t,M)$. Its *first* occurrence has zero-based index $b<h$ with $b+h\le L-1$. Thus $2b<L-1$ and $b<q$. That child cannot be live.

A parent with $c$ live children therefore gives at least $\max(0,K-q(K-c))$ successful starts modulo $KM$ inside it: each dead child spoils at most $q$ cyclic windows. Count only live parents (all others have zero live children). The lower bound on the **fraction of successful starts** modulo $KM$ is

$$
  \max(0,\ q\delta_{KM}-(q-1)\delta_M).
$$

Success itself is periodic modulo $KM$ because all possible repetitions have periods dividing it. In particular, if no $L$-pack occurs at any of the steps $1,K,\ldots,K^{a-1}$, then

$$
 \delta_{K^a}\le (1-1/q)^a\,\delta_1.
$$

Equivalently, the survivor tree has at most $(K-K/q)^a$ live addresses at level $a$. A positive limiting density is sufficient but **not necessary** for the test: even arbitrarily small positive densities work if they decay more slowly than the displayed exponential along a subsequence. In fact the test can start at any modulus $M$ or inside a single surviving parent.

## Equality and limits of the method

At a live parent with no successful start and exactly $K-K/q$ live children, the dead children are precisely one residue class modulo $q$: the cyclic gaps between consecutive dead children are at most $q$ and have average $q$. Every label repeating there hits only dead children, so its relative period $h$ is a multiple of $q$ (its entire class modulo $K$ is dead). Hence $h=q$ or, only for odd $L$, $2q$. If only $2q$ occurs, start the interval one child after a dead child. Its endpoints are live and only its endpoints can repeat at distance $2q$. Consequently an actual period-$q$ return is forced. Conversely a single dead class produced by such a return kills every start since $L\ge 2q$.

The threshold and the exponent are sharp for the stated **tower of steps** as abstract label tests. Write positive indices in base $K$, least significant digit first. Label each by its first digit divisible by $q$, retaining both the earlier digits and the position of that digit. A given label is one class modulo $qK^j$ at position $j$; every positive integer has a label because its digits eventually vanish. One can assign distinct primes to the labels and take $u_n$ equal to its assigned prime. The level-$a$ survivors avoid multiples of $q$ in their first $a$ digits, so the density is exactly $(1-1/q)^a$ and there is no finite cover. Every step $K^a$ fails: either the lower digits already determine one common label, or a multiple of $q$ occurs twice at position $a$. The first $q-1$ children can all be live, which also shows why the window length cannot be shortened. This sharpness example is not claimed for a fixed Sierpiński multiplier or arbitrary step.

For contrast, $u_n=2^n+1$ has no finite cover (choose a positive multiple of all proposed periods), but every four equally spaced exponents repeat a 2-adic valuation, hence share a divisor $2^{2^j}+1$ on two terms. Nonemptiness at every level is not enough. Conversely even arbitrarily long coprime packs would rule out only **finite** covers and would not prove the occurrence of a prime term.
