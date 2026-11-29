# Erdős 51: least totient lifts are odd in the first four 2-adic layers

November 29, 2026. [Conjectures.io target](https://conjectures.io/problems/erdos51-erdos-51).
For a totient \(a\), write \(n_a=\min\{n:\varphi(n)=a\}\). We prove:
\[
v_2(a)\le4 \quad\Longrightarrow\quad n_a\text{ is odd}.
\]
Consequently \(n_a/a\) is at most \(1,3/2,7/4,77/40,35/16\) at layers \(0,1,2,3,4\), respectively. The bounds at 0, 1 and 2 are attained, at \(a=1,2,588\), respectively. The last two bounds are support bounds, not claimed sharp. This is a low-layer restriction, not a resolution of unboundedness. For broader totient and preimage context see [Ford](https://arxiv.org/abs/1104.3264).

## The coprime replacement rule

An even \(n=2m\) with \(m\) odd cannot be least, since \(\varphi(2m)=\varphi(m)\). Otherwise write \(n=2^{k+1}m\) with \(k\ge1\), \(m\) odd. Its exact 2-adic budget is
\[
t=v_2(a)=k+\sum_{p\mid m}v_2(p-1).
\]
A block \(B\) consisting of entire prime powers in \(n\) can be replaced by \(C<B\) if \(\varphi(B)=\varphi(C)\) and \(\gcd(C,n/B)=1\). Thus every known cheaper replacement forces at least one blocking prime in the retained complement. Primes in the replaced block may occur in the replacement. The budget counts distinct primes, so proving that several must block simultaneously can give a contradiction.

If \(m=1\) and \(k\le4\), the odd numbers \(3,5,15,17\) replace \(2^{k+1}\) for \(k=1,2,3,4\), respectively. Suppose \(m>1\). Then \(k\le3\).

### \(k=1\): the \(4\)-block is guarded by \(3\)

Otherwise \(3\) replaces \(4\). Set \(b=v_3(m)\ge1\).

- If \(b=1\), \(5\) replaces \(4\cdot3\), so \(5\mid m\). The budget is exhausted at \(t=4\) and \(n=12\cdot5^e\), \(e\ge1\). Its totient is \(16\cdot5^{e-1}\). For \(e=1,2\) use \(17,123=3\cdot41\), respectively; for \(e\ge3\) use \(101\cdot5^{e-2}\). These are all smaller with the same totient.
- If \(b=2\), \(13\) replaces \(4\cdot9\), so \(13\mid m\). The budget is exhausted at \(t=4\), \(n=36\cdot13^e\). For \(e=1\), \(3\cdot73=219\) has totient 144. For \(e\ge2\), \(157\cdot13^{e-1}\) has the same totient as \(n\) and is smaller.
- If \(b\ge3\), both \(7\) and \(19\) must divide \(m\). Otherwise replace \(4\cdot3^b\) by \(7\cdot3^{b-1}\) or \(19\cdot3^{b-2}\), respectively. Each product is smaller and preserves \(4\cdot3^{b-1}\) as the totient of the block. There is no budget for a third odd prime besides \(3,7,19\). At \(b=3,4\), respectively, \(37,109\) replace \(4\cdot3^b\) without collision. At \(b\ge5\), \(163\cdot3^{b-4}\) replaces it without collision. All cases contradict leastness.

### \(k=2\): the \(8\)-block is guarded by \(5\)

Else replace \(8\) by \(5\). Then \(m=5^e\) by the budget \(t\le4\). The totient of \(8\cdot5^e\) is again \(16\cdot5^{e-1}\), and the same three replacements \(17,123,101\cdot5^{e-2}\) remain smaller.

### \(k=3\): the \(16\)-block is guarded by \(3\) or \(5\)

Else replace \(16\) by \(15\). Only one additional unit of budget exists, so \(5\) cannot occur and \(m=3^b\). Replace \(16\cdot3^b\) by \(17\) for \(b=1\), or by \(5\cdot7\cdot3^{b-1}\) for \(b\ge2\). This completes the proof.

## Ratio bounds and the path forward

For an odd lift its ratio is \(\prod_{p\mid n_a}p/(p-1)\). The cheapest odd primes with cost \(v_2(p-1)=1\) are \(3,7,11,19\), and the cheapest with cost 2 are \(5,13\). Cost 3 or 4 uses a prime at least 17, so checking the partitions of \(t\le4\) gives the stated bounds. For \(a=588\), the upper value is attained at \(n=1029=3\cdot7^3\), verified by a finite sieve of every \(n\) below the witness, regardless of structure.

At arbitrary layer \(t\), the number of odd support primes is at most \(t\), hence \(n/a\le2\prod_{i=1}^t p_i/(p_i-1)\) for every preimage, with \(p_i\) the increasing odd primes. Mertens and the prime number theorem make this upper bound asymptotic to \(e^\gamma\log t\). In particular unbounded least-preimage ratio cannot arise in a bounded number of residue layers, no matter how high the odd exponents go. A prospective large-ratio construction must prevent every overlapping cheaper replacement, not merely design one expensive inverse. This is the same local-versus-global distinction as the repository's two-port tournament inverse: one port contributes the right scalar, while the retained support decides whether the competing exit is actually usable.

Replay: `python3 replay.py` verifies minimum preimages that start by \(2,000,000\) by a sieve of all candidate \(n\), and checks the displayed examples and replacement formulas. Finite data at higher layers are not a proof of an odd minimum there.
