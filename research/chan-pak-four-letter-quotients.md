# A prescribed apex-edge difference costs more than one ternary step

**PROVED.** Let \(w\) be an arbitrary word of length \(n\) over
\(0,1,2,3\). The spine is transitive in word order, and the
letter \(2u_i+v_i\) records the wins of the two apices \(a,b\)
at site \(i\). Write \(H_+,H_-\) for the ordinary Hamiltonian path
counts with \(a\to b\) and \(b\to a\), respectively. For any integer
\(d\), over **all lengths**, the number of distinct ordered pairs
with both counts at most \(X\) and \(H_+-H_-=d\) is
\[
 O(X^\rho),\qquad \rho=\frac5{2\log_2 6}<0.968.                 \tag{1}
\]
The bound is uniform in \(d\). In the
[sevenfold splice](chan-pak-spliced-independent-apices.md) append
any fixed tournament \(D\) of order at least three, with the spine
beating \(D\) and \(D\) beating the apices. The corresponding bound is
\[
 O_D(X^\sigma),\qquad \sigma=\log_3\sqrt8<0.947.              \tag{2}
\]
This includes either of the two 275-vertex hosts separately.

Consequently the apex-edge edit misses almost all possible lower
heights, including almost all primes, even allowing arbitrary words
and no prefix restrictions. A list of \(O(\log X)\) differences, for
instance the [Pollock corrections](chan-pak-pollock-and-the-ternary-ladder.md)
up to \(X\), costs only that factor by a union bound. This rules
out a universal last step of this particular type. Changing other
arcs or changing the host between the two boards is outside (1–2).

## The exact dyadic response and the splice correction

A path affected by the reversal traverses the two apices consecutively.
Partition the spine into an increasing list before and an increasing
list after the adjacent pair. For a nonempty word define
\[
 B(u,v)=v_1+\sum_{i<n}(1-u_i)v_{i+1}
          +\sum_{i<j} 2^{j-i-1}v_i(1-u_j).
\]
This counts valid assignments for the order \(a,b\) with the second
list nonempty. If the first is empty the contribution is \(v_1\).
If the lists separate cleanly, there is a cut after \(i\).
Otherwise the first site of the second list is \(i\), the last site
of the first is \(j>i\), and each site between has two choices.
With \(R=B(u,v)-B(v,u)\), the bare difference is
\[
                         d=R+v_n-u_n.                          \tag{3}
\]
The final term comes from an empty second list.

Let \(h\) count paths through the host and \(K\) its ordered
two-path covers allowing empty slots. Let \(\nu\) read a binary
word. With this host the difference becomes
\[
                d=hR+(K-h)(\nu(v)-\nu(u)).                   \tag{4}
\]
In fact the host splits between the ends of the two lists.
If the second list of spine sites is empty, the host must all be
before the apices. This contributes \(h\) in either order.
Otherwise all \(K\) covers permit entry into \(a\), except that
the \(h\) covers with no preceding host run require a valid
spine endpoint there. Exit from \(b\) still requires its win at
the first site of the second list. The sum of that indicator over
assignments is exactly \(\nu(v)\).

**Correction to the original splice transfer at commit cbda3f4edf.**
In the notation of that note, the \(eE\) part of the run polynomial
is \(eE(1-X+t)(J+F+tJ)\). Its first and second coefficients are
\(eE(J+F+(1-X)J)\) and \(eEJ\). Substitution of \(Q_2=K_2-2H\)
leaves \(eE(F-XJ)\) at \(H\), correcting the former \(eE(F-(1+X)J)\).
A one-letter word 1 and a singleton host give five paths. The
former expression gave four. The sevenfold scaling survives since
the same corrected coefficients apply to both hosts. Formula (4)
was obtained independently by requiring adjacency from the start.

## A determinant at the central cut

Delete leading zeros as sources and, in the bare case, trailing threes
as sinks. This preserves each count. Bounded lengths cause no issue.
Cut at \(m=\lfloor n/2\rfloor\). Read \(x,y\) from the first \(m\)
sites of \(u,v\) and \(p,q\) from the reverse complements of their
remaining sites respectively. In (3) the exponential terms crossing
the cut give \(yp-xq\). All other terms total \(O(2^{n-m})\),
by summing the geometric weights on each half and the adjacent terms.
Thus
\[
                 |d-(yp-xq)|=O(2^{n-m}).                     \tag{5}
\]
For (4) use \(h(yp-xq)+(K-h)2^{n-m}(y-x)\) as center and allow
the implied constant to depend on \(D\). Since the first letter
is nonzero, \(\max(x,y)\ge 2^{m-1}\). Fix the first half and the
suffix coordinate with smaller absolute coefficient. Only \(O(1)\)
choices of the other coordinate satisfy (5). This already gives
\(O(2^{3n/2})\) words per difference at width \(n\).

## The price of delaying a second win

Let \(t+1\) be the first prefix length at which the two apices can
be assigned **distinct** sites they beat. Use \(t=n\) if impossible.
The prefix of length \(t\) has \(O(2^t)\) possibilities. If it starts
with 3, all its other letters must be zero. If it starts with a
single win, for example \(u_1=1,v_1=0\), the first \(t\) bits of
\(v\) must be zero. Either description applies also to a shorter
prefix. Combining with (5) bounds the number of words by
\[
                    O(2^{3n/2-\min(t,m)}).                   \tag{6}
\]

A second saving uses the **exact** difference. In the single-win
case, fixing all sites after a prefix of length \(j\le t\)
determines the first \(j-1\) bits of \(u\) uniquely once \(u_j\)
is fixed. For \(1\le i<j\) their coefficients in (3) are
\[
        -2^{j-i}\Big(1+\sum_{k>j} (1-v_k)2^{k-j-1}\Big).
\]
Indeed the initial or cut term supplies \(-1\), and the remaining
contributions up through site \(j\) supply \(-(2^{j-i}-1)\).
For (4) multiply by \(h\) and add \(-(K-h)2^{n-i}\).
These are nonzero multiples of successive powers of two with a
common factor, so the binary reading is injective. Interchange the
rows for the other first-letter choice. The prefix starting in 3
was already determined. Thus for a given remaining word there
are at most constantly many compatible prefixes.

## Summing over orders for the splice

The number for a fixed \(t\) is bounded by the minimum of (6) and
\(O(2^{2(n-t)})\) from prefix uniqueness. Meanwhile the larger height
is \(\gg_D 2^t3^{n-t}\). If \(t<n\), assign site 1 and site \(t+1\)
to the two slots after the two apices using distinct wins.
Between these sites use the first occupied slot or the slot before
both apices. Thereafter allow all three slots. End each slot with
a nonempty host path, obtained by splitting a Hamiltonian path of
\(D\) into three nonempty pieces. For \(t=n\) use the apex order
with the winning apex second, place site 1 after that pair and
distribute the rest before or after, with all of \(D\) immediately
before the pair.

Put \(\ell=n-t\). If \(t\le n/2\), (6) gives
\(O(2^{1.5\ell+0.5t})\), with an absolute rounding factor.
Otherwise \(2^{2\ell}\le 2^{1.5\ell+0.5t}\).
Sum first in \(\ell\) subject to \(3^\ell 2^t\ll_D X\),
then in \(t\). The residual factor \(2^{(0.5-\sigma)t}\)
is summable, proving (2).

## Summing over orders without a host

Let \(s\) be the analogous delay on reading from the right with
losses instead of wins. If \(t+s>n-2\), shorten one or both
delays to nonnegative lengths adding to \(n-2\). Call the resulting
lengths \(t,s\) below. All prefix and suffix restrictions on these
lengths persist. Reverse all arcs, reverse the chain order and
exchange the two apices as necessary to have \(t\ge s\).

For \(\ell=n-t-s\), the larger height is \(\gg 3^\ell2^{t+s}\).
When the delays were not shortened, site 1 and site \(t+1\)
can begin the two slots after the apices, in the appropriate
assignment, while site \(n-s\) and site \(n\) end the two slots
before them. Interior sites of each outer segment have at least
two choices, and the remaining \(\ell-2\) have three. For shortened
delays it suffices to show a bound of \(2^{n-2}\). Some apex
beats site 1 and some apex loses to site \(n\). If these apices
are distinct, one orientation allows the pair consecutively with
site 1 after and site \(n\) before, leaving the other sites free
on either side. If the same apex works, deleting the other gives
the same lower bound by splitting at that apex. Each path lifts
by insertion of the deleted vertex at a legal cut.

Write \(S=t+s,\ \delta=t-s\). When \(\ell\ge S\), (6) gives
\(O(2^{1.5\ell+S-\delta/2})\), since \(t\le n/2\).
When \(\ell<S\), prefix uniqueness and the \(O(2^s)\) choices
of the restricted suffix give \(O(2^{2\ell+S/2-\delta/2})\).
These bounds are at most
\[
 O\left((3^\ell 2^S)^\rho
        2^{-(1-\rho)|\ell-S|-\delta/2}\right),
\]
by equality of the main exponents at \(\ell=S\) and
\(\rho-1/2>1-\rho\). Hold \(\ell-S,\delta\) fixed and sum
the geometric progression in \(3^\ell 2^S\ll X\). Both remaining
exponential tails converge. This proves (1).

## A binary family through 61, and the obstruction at 23

**PROVED.** Start from \(w=110332\), whose two counts are 63 and
61. Prepend *any* word \(P\) over \(\{0,1\}\) and append its reversed
letterwise complement \(Q\) (replace \(x\) by \(3-x\)). The
signed difference remains exactly two. Thus taking \(P\) of length
\(k\ge1\) starting with 1 retains \(2^{k-1}\) normalized words.
Their heights are unbounded by the \(2^{n-2}\) lower bound for the
larger of the two counts. No distinct-height assertion is needed.

Indeed the internal exponential and cut terms in (3) on \(P,Q\)
cancel by reversal and complementation, as do the new extreme
endpoint terms. There are no exponential terms from \(P\) to \(Q\).
Those from \(P\) into \(w\) and from \(w\) into \(Q\) sum to
\[
 \nu(v(P))\left(\nu(\overline{u(w)})-\nu(u(w))\right)=0,
\]
where the bar denotes binary reverse complement. The row
\(u(w)=000111\) is its own reverse complement. The two new cut
terms are \(v_1(w)\) and \(-(1-v_n(w))\), restoring the old
endpoint terms. The same preservation works for any
self-reverse-complement first row starting in zero.

**FINITE-EXACT.** In the bare family, **23 and 25 cannot be paired
by the apex edge at any order**. Their normalized length is at
most six by \(2^{n-2}\le25\). Enumerating all normalized words of
lengths two through six with difference two gives respectively
\(2,5,8,24,54\) words and none of the required height. Lengths
zero and one give at most three paths. Yet \(1021,1121\) have
counts 23 and 25, differing at just one apex-to-spine contact.
Thus even a one-arc edit can evade the bound on this particular
arc. An ordering of square-sum graph vertices places no constraint
requiring that the edited arc join the two apices.

The [checker](../04-computation/experiments/chan_pak_four_letter_quotients.py)
tests (3), the central strip and the height bounds through length
seven, uses direct path counting on subsets through length four
including a cyclic host, and checks (4) for transitive hosts of
orders one through three through word length six. It tests all
binary wrappers through length eight.

    python3 -B 04-computation/experiments/chan_pak_four_letter_quotients.py
