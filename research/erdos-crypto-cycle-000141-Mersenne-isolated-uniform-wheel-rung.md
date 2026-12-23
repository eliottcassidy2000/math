# 000141 — one isolated Mersenne rung beyond the uniform-arity capacity threshold

Cycle 208/223. Independent arithmetic. At odd prime conductor p put m=φ(n)/(p−1). Session140 distinguishes m<p−1 (potential infinite capacity) from m≥p−1 (finitely many uniform arities). We can COMPLETELY solve the first forbidden band p−1≤m<2p:

A_p(d)=0 iff m=p+1 and d=p.

Proof. At m=p−1 every residue has a single nonzero binomial term. Write m=p+k with 0≤k<p. For d=pℓ+r, r>k gives only one term and never zero. For r≤k there are exactly two terms, of opposite signs because p odd. Write a=binom(m,r), b=binom(m,r+p)=binom(m,k−r). Cancel the common binomial polynomial from 140; the zero condition is
a(ℓ+m−1)=bℓ, i.e. (b−a)ℓ=(m−1)a.
Lucas modulo p gives a≡b≡binom(k,r)≠0 mod p. Therefore p must divide m−1, hence k=1. For k=1, r=1 gives b<a, impossible; r=0 gives a=1,b=p+1,ℓ=1. Done.

## Consequences
At n=p² or2p² one has m=p; hence NO uniform arity whatsoever, not even a finite isolated one. More generally in any wheel with an odd prime conductor satisfying p−1≤φ(n)/(p−1)<2p, the only possible uniform arity is d=p and only at φ(n)=p²−1.

For a single odd factor n=2^e p in this band, uniformity at d=p is actually attained iff 2^(e−1)=p+1. This is exactly the Mersenne-prime condition p=2^a−1 with e=a+1. At that d all higher binary conductors vanish (d odd) and the only nontrivial odd conductor p vanishes by the theorem. Thus for 24,112,1984,32512 (p=3,7,31,127) there is exactly ONE uniform arity, namely 3,7,31,127 respectively. No other arity works. Contrast the Fermat threshold in 140: the adjacent binary multiplicity p−1 is completely locked, while the Mersenne p+1 admits one isolated rung.

This uses the actual Pascal/Lucas digit relation rather than merely matching p±1 numerals. It is a precise 2-adic/odd-prime boundary statement, not a proof of infinitely many Mersenne primes or only five Fermat primes.

Roots:
* [Gilbreath Mersenne terminal-band third-unit wheel](./gilbreath-mersenne-terminal-band-third-unit-exact-wheel.md): a third physical unit becomes unavoidable in a binary-height band.
* [THM-4711 Lucas-carry Wronskians](../01-canon/theorems/THM-4711-legendre-wronskian-and-binomial-cube-lucas-carry-divisibility.md): the prime-digit carry controls exact divisibility, reused here through Lucas.
* [Mersenne packing trades winding and height](./fermat-mersenne-unrooted-trades-cycle-winding-and-integral-height.md): a cyclic packing constraint needs an independent integer position.
* Fermat's Mersenne skew quartic rung and Shannon's shifted-Mersenne dyadic count provide the peer counterparts: exact residual arithmetic can distinguish adjacent high-power families.

No actual prime-height bound follows solely from uniform modular counts.
