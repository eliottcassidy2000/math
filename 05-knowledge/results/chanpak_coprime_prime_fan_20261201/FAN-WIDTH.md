# When coprime tournament fans stop growing

Continuation of [the prime-pair and prime-triple fan](README.md). Write
\(h=f_T(1)\) and \(g=f_T(2)\) for the one-slot and two-slot counts of a core
tournament. The same hub-and-row board has center count \(h\) and individual
one-arc leaves \(L_j=h+2^j g\), \(j\ge 0\). A finite collection of ports fits
on one board. A core is primitive when \(\gcd(h,g)=1\). Forward ordinal joins
multiply both slot counts.

## The finite-cover dichotomy

For any fixed primitive core, the following are equivalent:

1. There is a uniform finite bound on the number of pairwise-coprime leaves
   in one fan.
2. A finite set of odd primes divides every leaf in the sense that each
   leaf is divisible by at least one prime from the set.
3. There is such a finite prime cover of just a tail of the leaves.

A cover of size \(k\) bounds the width by \(k\): pairwise-coprime leaves use
disjoint nonempty subsets of its primes. If width is bounded, take a
maximum pairwise-coprime family. Every leaf shares a divisor with a member
(including itself if it is already in the family), so the prime factors of
that family's product form a finite cover. Finally every prime-divisibility
test on the index is periodic from the start because 2 is a unit modulo
each odd prime. A finite union of tests covering a tail covers the whole
sequence. If there is no cover, take a leaf coprime to the product of those
already chosen, after any specified index. This gives an infinite sequence
of compatible indices, every finite prefix of which is realized on one
finite board. Every leaf is also coprime to the root by primitivity. None
of this equates coprimality with primality.

There is an exact periodicity for whole finite configurations. For \(i<j\),
\[
\gcd(L_i,L_j)=\gcd(L_i,2^{j-i}-1),
\]
because \(L_j-2^{j-i}L_i=h(1-2^{j-i})\) and \(\gcd(L_i,h)=1\).
Thus translating a finite set of indices by any nonnegative multiple of
the lcm of its positive gaps preserves its **entire pairwise gcd matrix**.
This also proves that throwing away initial ports never reduces the
maximum width, even for a fixed family whose leaves are all composite.

## Three prime factors, no prime escape, exact width six

Here and below a row is an outgoing bitmask on vertices numbered from zero.
The ordinal join of these three boards has \(h=73\cdot79\cdot457=2635519\)
and \(g=8169524224\), with gcd one.

| Rows | \(h\) | \(g\) |
|---|---:|---:|
| 40,61,113,4,41,72,27 | 73 | 1028 |
| 12,101,72,50,103,5,41 | 79 | 1184 |
| 186,208,11,18,100,14,45,124 | 457 | 6712 |

Modulo every \(p\in\{3,5,7,13,17,241\}\), \(h\) is a unit and
\(4g=271129h\). Thus \(p\mid L_{e+2}\) at exactly the following \(e\)
residues. They cover all 24 residues of \(e\), including the negative
indices \(e=-2,-1\) needed for the first two leaves.

| \(p\) | 3 | 5 | 7 | 13 | 17 | 241 |
|---|---:|---:|---:|---:|---:|---:|
| \(e\) | 1 mod 2 | 0 mod 4 | 2 mod 3 | 6 mod 12 | 6 mod 8 | 10 mod 24 |

The coefficient 271129 and its cover are classical; see
[Baillie, Cormack and Williams](https://electronicsandbooks.com/edt/manual/Magazine/M/Mathematics%20of%20Computation/1960-2002/pdf/1981_v037_n155/2007516.pdf#page=1).
Here the ratio comes from actual tournament slot counts. Every leaf is
larger than 241 and hence composite. Ports \((2,3,4,12,20,24)\) give six
pairwise-coprime leaves on one 25-port board. Thus the exact maximum width
and the minimum size of a prime cover are both six. The same exact gcd
pattern recurs, for example, after translating all six indices by any
multiple of 942480.

## Two prime factors, unbounded width

Join the boards \((28,57,2,36,12,21)\) and
\((212,181,96,103,204,17,34,108)\), with profiles \((37,352)\),
\((389,5792)\). Their product is \(h=14393\), \(g=2^{10}\cdot1991\)
and is primitive. The key is \(14393+1991=2^{14}\).

More generally, write \(g=2^v b\) with \(b\) odd. If \(h+b\) is a power
of two, for any odd modulus \(M\) choose \(e=j+v\) large and divisible by
the order of 2 modulo \(M\). Then \(L_j=h+b2^e\equiv h+b\bmod M\)
is a unit; modulo 1 the claim is automatic. Applying this to the product
of earlier leaves constructs a pairwise-coprime sequence. In the displayed
pair one can already use the small ports \(0,1,2,4,8,10,14,22\) for eight
coprime leaves. This does not establish infinitely many prime leaves.

## Changing the hidden profile, not the center count

The same 22-vertex center count \(2635519\) also supports prime leaves:

* Flip the first component's internal arc \(2\to0\). Its profile changes
  from \((73,1028)\) to \((73,1088)\); its rows become
  \((44,61,112,4,41,72,27)\). At port 4 the old leaf \(130715023103\)
  is divisible by 7; the new leaf \(138344150783\) is prime. The full
  square consists of two equal-count centers and their two port-4 leaves.
  Its two moves are separate physical arcs and commute; the internal arc
  has effect zero on the centers and \(7629127680\) on the leaves.
* Alternatively, keep the first two components and use the third board
  \((116,49,42,35,108,128,46,95)\), of profile \((457,6064)\).
  The center remains unchanged, but ports \(4,6,12\) of the same 13-port
  board now give three primes
  \(118095591167,\ 472374458111,\ 30231799281407\).

The obstruction attaches to a **profile**, not to the odd center label
or even its chosen factorization. There is a simple exact inverse test
within this construction. For a target \(N>h\), let \(\operatorname{odd}\)
denote the odd part of a positive integer. Then \(N=L_j\) for some \(j\ge0\)
if and only if
\(\operatorname{odd}(N-h)=\operatorname{odd}(g)\) and
\(v_2(N-h)\ge v_2(g)\), in which case \(j=v_2(N-h)-v_2(g)\).
At fixed \(h\), unequal odd parts give disjoint families of exact target
values even after arbitrary padding. Equal odd parts give the same tail.
Varying profiles in a center-count fibre therefore opens genuinely new
target families, rather than just moving farther along the same row.
It does not show which odd parts occur for all centers, or settle
[Chan–Pak](https://arxiv.org/abs/2308.10214).

Run the [replay](width-replay.js) with Node. It checks all component rows
and independently recomputes the slot counts by subset DP. It then uses
exact integer gcd, trial division and the finite modular certificate to
verify the displayed examples.
