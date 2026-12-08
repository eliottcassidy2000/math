# An exact binary inverse and two scalar returns after re-seeding the lower child

Follow-up to [the physical two-flip carry](README.md) and [the sevenfold axes](SEVENFOLD-AXES.md). This separates three questions: exact inverse for an architecture, scalar return after re-seeding, and return by the same local moves. Chan–Pak remains open.

## Square-root inverse

For the plain one-apex board \(H=1+f(y)\), strip trailing ones from y, as \(f(2t+1)=f(t)\). Seek canonical even y. Set \(N=H-1>0\), and choose the least power of two \(B=2^r\) with \(B^2>4(N+1)\). Split \(y=Bt+j\), j even, and put \(u=B-1-\operatorname{rev}_r(j)\), \(e=[j<B/2]\). Since j is even, \(u\ge B/2\). The seam says
\[
N-f(j)=ut+f(t)+e(t\bmod2).
\]
In fact \(0\le f(t)\le t-(t\bmod2)\) by induction, so the remainder is between 0 and \(t\le N/u<u\). For each suffix the sole candidate is \(t=\lfloor(N-f(j))/u\rfloor\), and a single equality test decides. With tables of f and fixed-width bit reversal up to B, this is \(O(\sqrt H)\) unit-cost arithmetic and memory and returns **all** canonical addresses. H=1 is handled separately.

For a fixed positive-slope profile \(c+\ell y+\lambda f(y)+d(y\bmod2)\), \(\ell>0,\lambda\ge0\), use all suffixes, divisor \(D=\ell B+\lambda u\), and subtract the known suffix reading \(c+\ell j+\lambda f(j)+d(j\bmod2)\). If \(M=\max(0,H-c+\max(0,-d))\), take \(\ell B^2>M\) and \((\ell B)^2>\lambda M\), ensuring \(t<B\) and \(\lambda t<D\). This gives the same bound for fixed parameters. No monotonicity of f is assumed.

Two further crossed prime witnesses from the B lower exit:

| \(p\) | All canonical even plain-apex addresses at \(p\) | Carry realization of \(7p\) | Order at \(21p^2\) |
|---:|---|---:|---:|
| 56,686,219 | 56,851,712; 66,913,508 | 396,803,533 at \(s=14\) | 61 |
| 29,023,385,227 | 39,120,586,818; 50,982,666,870 | 203,163,696,589 at \(s=23\) | 80 |

Trial division certifies primality through the square roots. Neither septuple has **any** plain one-apex address, by the complete inverse, not merely by a failed search over a bounded address length. The balanced boards use a directed triangle, the plain-apex prime board, and the carry septuple board as the three nontrivial components.

## The finite no-return result, and a way around it

For the old fixed cores and the specified adjacent swap, finish checking an incoming return by inversion rather than bounding arbitrarily the width of the parent. The attached formulas from the carry proof tested 12,551,583 positive-u prefixes over target suffix widths 1 through 22; for u=0 use the even-prefix inverse and the separate odd-prefix formula. Target sources that could be an upper child must be \(8\bmod9\). There are thirteen in that sweep:
\[
25073,\ 28133,\ 37439,\ 129041,\ 6708617,\ 61725329,\ 323342855,\ 2020365593,\ 
19309131287,\ 202560889931,\ 10136269970891,\ 61030644297425,\ 68792466539933 .
\]
Only two of their putative parents \((H-2)/3\) have any source address for \(P=5+21y+3f(y)+3p(y)\): 8357 at \(y=377,391\), and 2236205 at \(y=96882\). None of these three addresses admits the required negative swap with the fixed lower core. Indeed the fixed lower profile \(17+63z+5f(z)+5p(z)\) misses both negative targets even if z is allowed to be arbitrary. This is a strict statement only for those cores and target widths.

**Changing the tags of the same ordinary core removes the scalar obstruction at both returns.** Keep the center core C's ordinary arcs but use apex mask 55 rather than 11. Its right-flank formula becomes \(31+207z+9f(z)+9p(z)\), checked by counting the tagged core and its short flank samples. At \(z=118\) it gives 25069. The old mask 11 core gives 25071 at y=377, and its old upper flip gives 25073. That absolute output is also \(P(1163)\), and the original adjacent-swap scheme supplies both children there. In particular the exact two stages are
\[
8357\ \mapsto\ (25069,25071,25073),\qquad
25073\ \mapsto\ (75217,75219,75221).
\]
All seven displayed heights and the repeated 25073 source were checked by literal subset path enumeration (orders 15, 17 and 19). At the larger return, the same alternate mask 55 gives 6708613 at z=31514; this fills the missing lower child of 2236205, and 6708617 has the verified outgoing carry at y=279680. A scalar return here means selecting a different board at exactly the same height. It does **not** assert that the upper child is already that board or that the move is neutral on all marked ports.

The alternate tagged profile makes the negative matching equation
\[
f(y)+7y+p(y)-\bigl(f(z)+23z+p(z)\bigr)=2.
\]
This is a \(7:23\) two-address equation, not merely coverage of the two residues. It suggests searching for families by varying both binary widths while controlling the absolute return.

## Why simple periodic repair is limited

The positive drift \(\gamma\) of a mixed repeated block from the preceding note proves a stronger barrier. For a fixed positive-slope profile with positive coefficient of f (including the plain-apex case), the successful **canonical** addresses along either exponential cofactor ray contain no infinite regular sublanguage. Pumping a nonempty block with fixed prefix and suffix gives a reading \(\alpha 2^{rk}+\beta+\gamma'k\), with \(\gamma'>0\) if the block is nonconstant. Matching unbounded cofactor heights \(a8^m/7+b\) even on a subsequence forces the leading coefficients to agree after a power-of-two shift, since the ratio of the leading exponentials lies in a discrete set of powers of two and converges to a nonzero finite limit. Then the nonzero linear drift cannot be present. For a constant block, the leading coefficient is an integer, whereas the cofactor leading coefficient still has denominator seven. For the ordinary count restrict to even canonical addresses; otherwise a fixed successful address could be extended by arbitrarily many neutral trailing ones.

Moreover, allow **any fixed finite collection** of repeated blocks whose repetition counts are affine nonnegative integers in k, separated by fixed words. On each segment the running binary value is an exponential sum in k. Iterating the seam law adds a pure exponential sum and the local constant drift times that segment's repetition count. Earlier drift is retained with coefficient 1 in f; no later segment subtracts it. Therefore the entire reading is a finite exponential sum plus one linear term, strictly positive in slope if a growing block is nonconstant. Matching a cofactor at infinitely many k then requires matching the leading exponential as above, canceling the smaller exponential terms, and eliminating that linear term, which is impossible. If all growing blocks are constant, all exponential coefficients are integers and the odd denominator still prevents matching. This does not constrain genuinely adaptive suffixes, independently chosen widths, or different core profiles.
