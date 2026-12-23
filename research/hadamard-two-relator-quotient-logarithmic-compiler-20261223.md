# Every nontrivial quotient retains an infinite and compressed clock

Circular pass 27, 000189. Source intro and balanced presentation. We use the displayed family
```
P=<p,t | p^-2 t^n p²=t^(n+1), (p W(t,p²))³=p²>,
```
with n>=1 and W a word in conjugates of t by powers of p². The source states that triviality for the constructed presentations is undecidable, while the nontrivial cases are infinite perfect. We prove the following additional uniform statements directly from the relations; no use of source's undecidability proof.

**Torsion fence.** If the image of t in any quotient has finite order m, equality of the orders of t^n,t^(n+1) gives gcd(m,n)=gcd(m,n+1)=1. Conjugation by p² therefore preserves <t>, acting by the unit α=(n+1)n^-1 mod m. W lies in <t>. Since pW commutes with its cube p², and p commutes with p², W commutes with p². But α-1=n^-1 is a unit, so W=1. Then p³=p² gives p=1 and t^n=t^(n+1) gives t=1. Thus every nontrivial quotient has t of infinite order; in particular no finite or torsion-group images. If p has finite order, some positive power of p² is identity. Iterating the first relation for L steps gives p^(-2L)t^(n^L)p^(2L)=t^((n+1)^L); hence t would be torsion. Therefore p too has infinite order in every nontrivial quotient.

**Exact two-rail crossing.** In any nontrivial quotient and for k>=0, conjugation by p^(2k) takes t^a to t^b if and only if
```
a=n^k c, b=(n+1)^k c for an integer c.
```
Here use conjugation convention x -> p^(-2k)x p^(2k). Necessity follows by raising to n^k and using infinite order of t; sufficiency iterates the defining relation. Negative k exchanges the two denominators. Thus a nonzero power of t never commutes with a nonzero even power of p, and therefore never with any nonzero power of p. Every nonzero generator power has infinitely many conjugates. This is a literal divisibility cutoff on the signed rational rail, valid in ALL nontrivial quotients, not a conjectured equivalence with Collatz.

**Logarithmic compiler and growth.** For every N>=0 write N=(n+1)q+r with 0<=r<=n. Then
```
t^N = t^r p^-2 t^(nq) p².
```
Here nq<=n N/(n+1); repeat recursively until exponent zero. The word has length at most (n+4)(1+log_(1+1/n) N) for N>=1 with respect to p,t and inverses. More exact: each step costs r+4 and gives the explicit word; no search. Negative powers use inversion. Therefore every nontrivial quotient has exponential growth: ball radius (n+4)(1+log_(1+1/n) N) contains distinct t^0,...,t^N. The exponential lower rate is at least log(1+1/n)/(n+4). No claim that the given upper bound on word length is optimal.

Consequences: the previously known finite-quotient blindness now comes with a strong geometric reserve. Every nontrivial quotient has an infinitely ordered rail with explicit accelerated words and exact denominator threshold; even passing to a quotient cannot eliminate it unless the entire group disappears. A finite Aut tower seed still cannot be obtained by taking finite quotients of this construction. This is an input-domain obstruction and positive compressed-clock theorem, not a solution of the finite Aut tower conjecture.

Archive: automorphism tower halting presentation boundaries (input distinction), halting readouts/tournament memory (canonical vs abstract stopping), product of nonlinear simple terminal basins (finite terminal class). Shannon's profinite symbolic-action obstruction establishes that no finite periodic action sees the nontrivial group. Here one can still read a full integer exponent rail with logarithmic intrinsic word size, so the missing direction is not an externally appended time register.
