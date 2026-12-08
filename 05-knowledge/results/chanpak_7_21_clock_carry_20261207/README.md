# A two-flip carry for the third ternary child

This extends the [direct ternary fork](../chanpak_ternary_buckets_20261122/DIRECT-FORK.md) and differs from its [single-reversal port classification](../chanpak_ternary_buckets_20261122/PORTS.md): the negative exit here may use two reversals, on disjoint pairs. Inspiration: the Cullen–Woodall [unique 7-to-21 phase](../cullen_woodall_abc_overlap_20261207/README.md) shows that the decisive question is which digit change remains legal after compatibility is imposed. All counts here are ordinary Hamiltonian path counts. [Chan–Pak, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) remains open.

## 1. Opening the third branch by swapping two adjacent tagged positions

Use the old four seven-vertex cores \(P,C,L,U\), apex out-mask 11 on the core, no left flank. In outgoing-mask notation \(P=(0,1,11,19,7,31,63)\); \(C\) reverses core arc \(\{4,6\}\) from \(P\), and \(L,U\) reverse \(\{2,3\},\{4,5\}\) respectively from \(C\). Adjoin a transitive spine *after* the core, with the apex beating the entries given by the reverse-complemented binary address. The [tagged-core formulas](../chanpak_ternary_buckets_20261122/DIRECT-FORK.md#four-seven-vertex-readings) at address \(y\) are
\[
P(y)=3f(y)+21y+3p(y)+5,\quad C(y)=3P(y),\quad U(y)=C(y)+2,\quad
L(y)=5f(y)+63y+5p(y)+17
\]
where \(p(y)=y\bmod2\), \(f(0)=0\), \(f(2v+1)=f(v)\) and \(f(2v)=f(v)+v+p(v)\).

Let \(y=t\,01\,j\) and \(z=t\,10\,j\) in binary, with t a positive prefix and j a suffix of width r (allowing zeros). Then \(C(y)\) reaches \(L(z)\) by just **two actual arc reversals**. Reverse \(\{2,3\}\) in the core and reverse the ordinary arc between the two adjacent spine vertices in question. The latter reversal changes their order in the spine, which exchanges their apex tags when the order is read again; no apex arc is changed. The other two branches, to \(P(y)\) and \(U(y)\), remain one flip each. Thus we need precisely \(L(z)=C(y)-2\), not a count interpolation between unrelated boards.

For replay, put \(B=2^r\), \(u=B-1-\mathrm{rev}_r(j)\) and \(e=[j<B/2]\) for \(r\ge1\). The weighted inversion recurrence splits as
\[
f(2^k t+a)=f(t)+(2^k-1-\mathrm{rev}_k(a))t+f(a)+[a<2^{k-1}]p(t).
\]
It follows by summing inversion weights across the binary seam (or induction using the displayed recurrence). In particular the exact negative-branch decoder is
\[
4f(t)+(16u-1)t+9p(t)=63B+14+u-4f(j)-9e-4p(j)\quad(r\ge1).
\]
Reversing the swap direction instead gives a nonnegative left side \(4f(t)+(16u+13)t\) and a strictly negative right side \(-63B-14-13u-4f(j)+5e-4p(j)+5p(t)\). This direction is impossible, also at r=0 where the right side is \(-67+5p(t)\). A fixed suffix with \(u>0\) bounds the prefix by the right side divided by \(16u-1\). This is a true bounded search for each such suffix, not a modular pseudo-inverse.

## 2. The only fixed suffix width supporting unbounded prefixes is zero

With r=0 the exact equation is
\[
4f(t)-t+9p(t)=68.
\]
Here \(f(t)\) is even and \(0\le f(t)\le t\), both by induction. For \(t=2v\), test \(2f(v)+v+2p(v)=34\) on \(0\le v\le34\); no values pass. For \(t=4w+3\), the left side is \(4f(w)-4w+6\le6\). For \(t=4w+1\), it is \(4(f(w)+p(w))+8\). So \(w\) must be odd and \(f(w)=14\). Strip its final 1s; the remaining prefix \(a\) is even and \(f(a)=14\). Checking \(a=2v\), \(0\le v\le14\), gives exactly 18 and 22. Therefore
\[
w\in\{19\cdot2^s-1,\ 23\cdot2^s-1\}\qquad(s\ge1).
\]
In terms of \(w\), \(y=16w+5,z=16w+6\) and \(P(y)=351w+164\). These yield exactly two source rays for this positioning test:
\[
h=6669\cdot2^s-187
\quad\hbox{or}\quad h=8073\cdot2^s-187,\qquad s\ge1 .
\]
The actual first two 18-vertex forks were independently counted by subset DP: \(13151\to39453\to\{39451,39455\}\) and \(15959\to47877\to\{47875,47879\}\). The negative move toggles \(\{2,3\}\) and \(\{7,8\}\) in both. This is classification for the specified cores and the specified last-pair swap, not all two-arc paths.

For every fixed nonempty suffix with \(u=0\), it is all ones and the equation becomes \(4f(t)-t+9p(t)=63B+10\). An even t is bounded by the same formula for \(2f(v)+v+2p(v)\). The \(4w+3\) branch is impossible; the \(4w+1\) branch has left side divisible by four, while \(63B+10\equiv2\bmod4\) as soon as \(r\ge2\). When r=1 the latter branch requires \(f(w)+p(w)=32\); w is then even, so \(w\le64\). Thus no fixed *nonempty* suffix supports unbounded prefixes. The finite tests above are short exact arithmetic, not bounds selected from samples.

A literal 7-phase survives: the first ray's source is divisible by 7 exactly for \(s\equiv0\bmod3\); the second ray is never divisible by 7. For instance \(s=12\) on the first gives \(27316037=7\cdot3902291\), with prime cofactor by trial division through its square root. The starting sources 13151 and 15959 are likewise prime. This supplies examples on both irreducible Chan–Pak lanes, not paired \(p,7p\) witnesses for all p.

## 3. Moving the suffix does survive: a quadratic family

The fixed-suffix result does not rule out a moving swap. Use \(r\ge3\), \(j=B-1\), and set \(t=56B+30\). Then \(f(t)=119B/4+10\): halve once, strip the four resulting terminal 1s to get \(7B/4\), and use the zero-appending formula on the initial word 111. Hence \(4f(t)-t=63B+10\), exactly the required carry. The swap is protected while moving \(r\) sites inward from the binary end. Substitution gives a different, quadratic-in-width source family
\[
h=75264v^2+11277v+107,\qquad v=2^{r-2},\quad r\ge3.
\]
The first source is 323717, and every \(h\) has the literal \(h,3h,3h\pm2\) diagram from §1. One can find isolated witnesses with nonconstant suffix patterns as well: r=6, \(t=4,j=32\) gives \(h=26807\). The general decoder specifies these directly.

## 4. Why this does not yet induct

In the half-index \((h-1)/2\), the three children append digits 0,1,2. The missing nodes 7 and 21 sit on the middle ray and its first recovered center is 63. The standard ordered triangle join supplies every middle digit; the [multiplicative reduction to primes and septuples](../chanpak_prime_atoms_paired_septuples_20261202/README.md) means the two outer digits matter most.

But the three proved source rays/families in this note are \(2,2,5\) modulo nine. Each of their three output heights is \(4,6,8\) modulo nine. Thus **not one child re-enters any of these three families**. The matched lower branch is a real gain over the one-arc condition, but a solver needs a compatible change of core (or another suffix regime) that returns from the new output classes, while retaining a prescribed absolute count. Finding more finite forks without that return does not close the induction.
