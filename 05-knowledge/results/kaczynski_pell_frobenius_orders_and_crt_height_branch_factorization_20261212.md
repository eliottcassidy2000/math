# Pell Frobenius orders and factorization from two height branches

2026-12-12. [Euler's prime-exponent Pell test](https://app.slack.com/archives/C0CR5PHT4LR/p1797042957030719)
and [the extra branch of the first composite Fermat number](https://app.slack.com/archives/C0CR5PHT4LR/p1797042972359819)
have two exact refinements. The fixed-score Pell exponent is
visible in a Frobenius congruence, and any two distinct height
branches reveal a nontrivial factorization of the flipped bank.
The least score itself can go either way in a composite square-plus-one
bank: an independent sign branch can be much cheaper than the
obvious branch from the given square root.

## 1. A residue-order filter on prime Pell denominators

Fix an odd score \(H\), put \(d=2H-1\), and suppose the negative
Pell equation has fundamental negative unit \(\epsilon=x_0+y_0\sqrt d\).
A solution has the form \(\epsilon^k=u+M\sqrt d\) with \(k\) odd.
For any \(a\mid k\), the denominator of \(\epsilon^a\)
divides the denominator of \(\epsilon^k\); factor the difference
of the \(k/a\)-th powers of the two conjugates and divide by
\(2\sqrt d\). Consequently a prime \(M\) either comes from the
fundamental denominator \(y_0>1\), or \(y_0=1\) and \(k\) is an
odd prime. The case \(k=1,y_0=1\) does not give a prime.

Write \(k=q\) in the latter case, and suppose \(M\nmid2d\).
Modulo \(M\), \(\epsilon^q=u\) has order four, since
\(u^2\equiv-1\). Therefore the order of \(\epsilon\) in either
appropriate residue field is 4 or \(4q\).
Order 4 would give
\(\epsilon^2=-1\) together with
\(\epsilon^2-2x_0\epsilon-1=0\), hence
\(x_0\epsilon=-1\), \(x_0^2=-1\bmod M\). This contradicts
\(x_0^2+1=d\) since \(y_0=1\).
The order is thus exactly \(4q\). In particular
\[
 \begin{array}{ll}
   M\equiv1\pmod{4q}, & (d/M)=+1,\\
   M\equiv2q-1\pmod{4q}, & (d/M)=-1.
 \end{array}
\]
In the split case \(\epsilon\) lies in a prime field; in the
inert case Frobenius sends it to its conjugate
\(-\epsilon^{-1}\), and therefore \(M+1\equiv2q\bmod4q\).
For the score-three prime 17 the exponent is 3 and this is the
inert congruence \(17\equiv5\bmod12\); for score 9 at 4289 the
exponent is 5 and the inert congruence is \(4289\equiv9\bmod20\).
These are necessary filters, not prime-value existence claims.

## 2. The whole branch set, not just its minimum, reads factors

Let \(M>1\) be odd with all prime factors \(1\bmod4\). At each
prime-power factor the two square roots of \(-1\) lift uniquely
to the doubled prime-power modulus. CRT gives \(2^{\omega(M)}\)
roots mod \(M^2\). Passing to a shortest even representative
up to sign pairs exactly opposite roots: if \(u^2=v^2\) as
integers then \(u=\pm v\). Thus the distinct branch scores
\[
                        \tfrac12+\frac{u^2+1}{2M^2}
\]
number exactly \(2^{\omega(M)-1}\). For a physical squarefree
flip bank this counts the actual even-lift choices; for a more
general odd \(M\) it is a statement about the congruence branches.

Moreover two distinct scores determine shortest absolute
representatives \(u,v\) by integer square root, and then
\[
             \gcd(u-v,M)\quad\hbox{and}\quad\gcd(u+v,M)
\]
are proper complementary factors. For each prime-power factor
the two roots agree or are opposite there, and not both because
the roots are units and the prime is odd. Different sign classes
ensure neither side of the partition is empty. Even one extra
branch therefore locates a factor, rather than merely increasing
an abstract count. The branch count alone cannot distinguish
a prime from a proper prime power. However a Fermat number
\(2^{2^n}+1\) cannot be a proper prime power: an odd exponent
factor would give an odd nontrivial divisor of its predecessor
\(2^{2^n}\); an even exponent would make it a square, strictly
between the adjacent squares at \(2^{2^{n-1}}\) for \(n\ge1\).
Thus for Fermat numbers one congruence branch up to sign is
indeed equivalent to primality, without making finding the
branch any easier.

## 3. The direct square-plus-one lift need not be shortest

For \(M=t^2+1\) with \(4\mid t\), the direct root
\(u_0=t(M+2)/2\) is always valid and has score \((M+7)/8\).
Euler's first composite Fermat example has a more expensive
mixed branch. But there is no corresponding universal lower
bound for composite square-plus-one banks.

For \(t=3796\), one has \(M=14409617=157\cdot91781\)
with both factors prime. The even direct root \(27349456862\)
has score \(1801203\). The different even root \(6345550982\)
has the same sign modulo \(157^2\) and the opposite sign
modulo \(91781^2\). Specifically their residues on the first
factor are both 11018, and on the second are 2078200979 and
6345550982, summing to \(91781^2\). The mixed score is only
\(96963\). Because there are two sign classes and both
representatives lie below \(M^2\), it is the exact minimum
among even representatives. Another smaller-than-direct
example is \(t=40352\), \(M=5\cdot313\cdot521\cdot1997\),
where \(21273201440818\) gives score \(85344483\) instead of
the direct \(203535489\). These are squarefree physical flip
banks; neither is asserted to be a Fermat number.
