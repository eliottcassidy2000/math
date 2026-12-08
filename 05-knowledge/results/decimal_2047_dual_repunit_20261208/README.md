# The 1024 carry, \(M_{11}\), and a shared binary–ternary prime

This continues the [decimal Collatz–cubic classification](../decimal_1024_extensions_20261116/EXACT.md),
the [marked 125/127 fork](../chanpak_63_binary_fork_clone_20261208/README.md),
and the [first-25 two-clock atlas](../zsigmondy_strong_packets_square_wedge_20261208/README.md).

## 1. The carry recovers an actual factor

The old identity gives both a small normalized gap and a large factor:
\[
1024=1000+24,\qquad 128=125+3,\qquad
2047=2(1000)+1+2(24-1)=2001+46.
\]
Here \(24-1=23\) and \(2001=3\cdot23\cdot29\). Consequently
\[
2047=23(3\cdot29+2)=23\cdot89.
\]
More generally, from \(2^a=B^3+3\cdot 2^r\), the candidate
\(q=3\cdot 2^r-1>1\) divides \(2^{a+1}-1\) exactly when it divides
\(2B^3+1\). One must check the latter condition; it isn't a generic
factorization from the shape of the carry.

The decimal synchronization has a second explanation. In the
Collatz exponent encoding \(a=3r+1\), ask for the carry candidate
to *also* equal the Euler safe-prime trial factor \(2(a+1)+1\).
That forces \(2^{r-1}=r+1\), with the unique positive integer
solution r=3. This singles out \(a=10\), \(a+1=11\), and \(q=23\)
without a search through large exponents.
For a prime exponent \(l\equiv3\bmod4\) and prime \(q=2l+1\),
\(q\equiv7\bmod8\), so Euler's criterion gives \(\mathrm{ord}_q(2)=l\).
This is the classical
[Euler factor mechanism](https://doi.org/10.3390/sym16050551).
Here the decimal carry lands on the same candidate independently.

The small normalization \(128=125+3\) also picks out the
old fork 125/127: subtract one from 128, not from the cube,
to get \(127=M_7\). Appending four ones to its binary repunit
gives \(M_{11}\). This is a relation of addresses, not an
induced extension from the particular marked 127 board of the
earlier fork.

## 2. A true Collatz transfer between two repunit bases

Let \(T(x)=(3x+1)/2\) on odd inputs and \(T(x)=x/2\) on even inputs.
Starting at \(M_l=2^l-1\), the first l steps are forced to be odd-input:
\[
T^j(M_l)=3^j2^{l-j}-1\qquad (0\le j\le l).
\]
Indeed whenever \(j<l\) the product on the right is even before
subtracting one, and the odd step gives the next formula.
The result at \(j=l\) is even; the next step gives the ternary
repunit \(R_l=(3^l-1)/2\). In particular
\[
2047\longrightarrow\cdots\longrightarrow177146\longrightarrow88573.
\]
No Collatz convergence assumption is used.

The exact clock reads for l=11 are:

| p | \(\mathrm{ord}_p(2)\) | \(\mathrm{ord}_p(3)\) |
|---:|---:|---:|
| 23 | 11 | 11 |
| 89 | 11 | 88 |
| 3851 | 3850 | 11 |

Thus \(M_{11}=23\cdot89\) and \(R_{11}=23\cdot3851\) retain
**23 and only 23** across the transfer. Both complementary factors
are prime (trial division suffices). Return at the same exponent in
one base does not determine the return in the other.

More generally if \(l,q=2l+1\) are both prime with l odd, then
2 and 3 both have exact order l modulo q **iff** \(q\equiv23\bmod24\).
The two orders divide \(q-1=2l\); they equal l precisely when both
numbers are squares in the field (neither is 1 modulo q).
The supplementary laws give \(q\equiv7\bmod8\) for 2 and,
because \(q\equiv3\bmod4\), \(q\equiv11\bmod12\) for 3.
Their intersection is 23 mod 24. The safe-prime chain
\(11,23,47\) therefore gives this synchronization at both steps.
The other factor 79 examined below has orders 39 and 78, not a
synchronized step.

## 3. A physical common tournament component

An ordered join multiplies Hamiltonian path counts. Use the same
strong \(H=23\) component with outgoing row masks
\((14,60,56,48,33,1)\) in both witnesses. To realize \(M_{11}\)
join it to the \(H=89\) component with rows
\((54,92,120,113,96,66,1)\). To realize \(R_{11}\) change the
second component only: use the transitive 13-site spine
\(0,\ldots,12\) with one apex beating \(\{0,3,5,6,9,10\}\).
Its count is **3851**, checked both by the
[exact apex formula](../cullen_woodall_carmichael_spokes_20261208/README.md)
and subset DP. It is strong because the apex beats the first vertex
and loses to the last. This yields a literal common \(23\)-packet:
the Collatz transfer of counts is implemented by keeping that
component and replacing its partner. It is not an induced-growth
rule and does not identify individual Collatz steps with changes of
arcs. The binary count 2047 also has the earlier single strong
witness, so the choice of packet split is meaningful.

## 4. Both factorizations on the circle of radius 65

There are exactly two primitive positive first-octant points
on radius 65, namely \((16,63)\) and \((33,56)\).
They come from the two primitive Gaussian choices of norm
\(65=5\cdot13=64+1\), squared:
\[
(8+i)^2=63+16i,\qquad(4+7i)^2=-33+56i .
\]
Indeed \(8+i\) and \(4\pm7i\), up to the Gaussian units and conjugation,
come from splitting \((2+i)(3\pm2i)\). Alternatively, check the
64 candidate positive smaller coordinates directly. Apply the
sum-and-difference chart:
\[
(63-16,63+16)=(47,79),\qquad
(56-33,56+33)=(23,89).
\]
In the first chart the product is 3713, in the second 2047.
Thus \(63\)'s neighbor 65 in the earlier repunit boundary supplies
not just one matching Pythagorean triangle but the second prime pair
on the *same* Gaussian circle. All four primes are in the first
25. In their [square-sum graph](../gamma99_first25_prime_detours_20261201/README.md),
23, 47 and 79 are linked to 2 by the squares 25, 49, 81;
89 instead joins 11 by the square 100. These are different graph
contacts from sharing a clock; the Gaussian map itself selects
neither primality nor a common order at both ends.

Replay: node replay.cjs checks the carry, the two clocks, the exact
Collatz transfer at finite exponents, the two primitive lattice
representations, and all displayed tournament components.
