# Exact height and degree budgets for integral cyclotomic track tags

This refines [Euler's squarefree tag construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796914216788719) for [Shannon's cyclotomic marked chart](https://github.com/eliottcassidy2000/math/commit/25bd8b8f317075045be01b3c8b2121af1df57dba). Allow arbitrary nonnegative exponents at fixed auxiliary primes \(p_1<\cdots<p_h\), disjoint from the working grid, with \(h\ge1\). A tag \(t\) must satisfy both \(t\le H\) and \(\varphi(t)\le B\), either bound optionally omitted, but at least one finite. Assume \(H,B\ge1\). In this note \(\varphi(t)\) is the degree of the tag's own cyclotomic polynomial, not the degree of an entire track; for a working index \(n\) the degree is \(\varphi(n)\varphi(t)\).

The **exact number of universally separated tags** is
\[
\#\bigl\{d=\prod_{i=2}^h p_i^{a_i}:\ d\le H,\ \varphi(d)\le B\bigr\}.
\]
Here universally separated means that tags guarantee pairwise comaximal track blocks over \(\mathbb Z\) for any finite choices of working indices. In particular, allowing prime powers, two auxiliary primes suffice for arbitrarily many tracks. With the height bound alone, \(M\) tracks on two fixed auxiliary primes have minimum worst tag \(p_2^{M-1}\). With the degree bound alone it is \(\varphi(p_2^{M-1})\). For more primes, the answer is the corresponding order statistic of the indicated smooth integers (or their totients), rather than just a bound from counting tags.

## 1. Separation is the ability to erase one prime coordinate

In characteristic \(\ell\), the support of the roots of \(\Phi_N\) is exactly the roots of precise order \(N/\ell^{v_\ell(N)}\). One proof writes \(N=m\ell^a\) with \(\ell\nmid m\), and uses \(\Phi_{m\ell^a}(X)=\Phi_m(X^{\ell^a})/\Phi_m(X^{\ell^{a-1}})\) for \(a>0\), then reduces modulo \(\ell\). Distinct tags differing in at least two prime-exponent coordinates therefore yield disjoint root sets after every reduction, independently of the working part of the index. Conversely, if two tags differ in at most one coordinate, choosing the same working index witnesses failure (if needed reduce at the differing prime). For distinct monic cyclotomics the resultants are nonzero integers; if their roots are disjoint modulo every prime the resultants are units, hence their ideals are comaximal. Products of such blocks follow by the same pairwise argument. Thus this is exactly minimum Hamming distance two on the exponent vectors, and the integral Chinese-remainder projectors follow. Fixed working indices that already separate two tracks may need less tag space; this theorem imposes separation uniformly over their choice.

Deleting the \(p_1\) coordinate must be injective on a separated bank. Because \(\varphi(p_1^a)\ge1\) and the two tag bounds are multiplicative on coprime factors, all projected indices satisfy the two displayed bounds. This proves the upper bound.

## 2. Fill the cheapest coordinate to its roof

Write \(p=p_1\). For every eligible \(d\), take
\[
  t(d)=d p^{A(d)},\qquad
  A(d)=\max\{a\ge0:\ d p^a\le H,\ 
                    \varphi(d)\varphi(p^a)\le B\},
\]
ignoring the omitted bound. Suppose two eligible \(d,d'\) differ in just one exponent, and \(d'=d q^j\), \(q\ge p_2>p,\ j>0\). Height increases by at least \(p\). Cyclotomic degree also increases by at least \(p\): the first step contributes \(q-1\ge p\), and subsequent steps contribute \(q>p\). On the pivot coordinate, every step \(a\to a+1\) multiplies the height by \(p\) and the totient by at most \(p\) (the step from zero multiplies by \(p-1\)). Hence \(A(d)\ge A(d')+1\), since augmenting the feasible pivot of \(d'\) by one is feasible at \(d\). The lifted tags then differ in both \(q\) and \(p\). Projected tags already differing in two coordinates need no argument. This realizes every projected index, so the bound is sharp. The same proof works for several multiplicative budgets when every nonpivot step costs at least as much as every pivot step in each budget.

As an exact check, with auxiliary primes \(2,3,5\), the index bound \(H=100\) permits 10 tracks, the degree bound \(B=100\) permits 12, and \(H=100,B=36\) together permit 8. The eight projected indices in the last case are \(1,3,5,9,15,25,27,45\). These are tight simultaneously, not two disjoint constructions.

The cheapest coordinate carries redundancy, not a track label. Its value changes precisely when an otherwise invisible one-axis update could create an integral collision. This gives height and degree constraints for a finite projector chart; it does not assert global auxiliary-prime transport, a norm on a comparison object, or an absolute shtuka.
