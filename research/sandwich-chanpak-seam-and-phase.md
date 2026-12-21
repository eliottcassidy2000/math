# From the Chan–Pak pairs to the unique 61 collision, then past it

**PROVED with finite-exact coefficients.** On a specified subsequence of
the \(7\cdot3^j\) ladder the two addresses are a horizontal run length
and the number of ways to split it. The first eligible rung gives
exactly the exceptional Gaussian parameter 61. On every later eligible
rung **81 is necessary and sufficient as a divisor of the modulus** for
the single-split cubic classification to work uniformly. If instead we
pool first and halve the resulting integer, the least uniform modulus
is **56**, including the first rung. The two phases used in that check
are 5 and 61.

## Which units are being compared?

Use the [ladder](littlewood-seven-ternary-ladder-square-sum-and-chanpak.md)
\[
        M_j=7\cdot3^j,\qquad A_j=(M_j-1)/2,\qquad B_j=A_j+1 .
\]
The first pairs are \((3,4),(10,11),(31,32)\). In the Gilbreath
[seam calculation](gilbreath-seam-survival.md), \(K>0\) counts paid
children surviving on the secondary path. For a comparison as **half**
gaps, the upper cap as a full gap is \(2B_j=M_j+1\). At \(j\ge1\)
write \(K_j=(M_j-3)/12\) for even \(j\) and \(K_j=(M_j-9)/12\)
for odd \(j\). Then
\[
             2B_j=12K_j+4\quad(j\text{ even}),\qquad
             2B_j=12K_j+10\quad(j\text{ odd}).
\]
At \(j=1,2\) this gives 22 with a switch and 64 without one.
At \(j=0\) neither cap fits. The newer
[consecutive-prime correction](gilbreath-chan-pak-consecutive-ladder.md)
raises these lower bounds to \(12K+6\) without a switch at \(u\ge2\)
and \(12K+12\) with one at \(u\ge3\). The switched \(u=2\)
boundary still uses \(12K+10\). Here \(u\) is the first row of the
selected three. Under the correction both caps are too small for
\(K=K_j\). In particular 62 and 64 both allow at most four survivors
without a switch at the stated depth. None of these calculations
bounds the actual source gap from above.

As **unscaled** addresses a different comparison holds. Among all
endpoints, \(12K+4\) for \(K>0\) never occurs. The only hits for
\(12K+10\) are the odd-indexed lower endpoints with
\[
           K=U_i=7(9^i-1)/8,\qquad i\ge1 .
\]
Indeed \(A_{2i}=4U_i+3,\ B_{2i}=4U_i+4\) and
\(A_{2i+1}=12U_i+10,\ B_{2i+1}=12U_i+11\). For \(i\ge1\),
\(U_i\equiv1\bmod3\), excluding the even pairs. In particular
\(U_i=7,70,637,\ldots\) and \(U_{i+1}=9U_i+7\).

There is a tournament interpretation for this second convention.
With \(I_T(z)=\sum\alpha_l z^l\) counting packings of vertex-disjoint
directed odd cycles and \(H_b=I_T(b)\), the
[packing identity](littlewood-seven-ternary-ladder-square-sum-and-chanpak.md)
gives, whenever \(H_2=7\cdot9^i\),
\[
 H_3-(12U_i+4)=6+\sum_{l\ge2}(3^l-3\cdot2^{l-1})\alpha_l .
\]
Exactly the tournaments with no two disjoint odd cycles attain
\(12U_i+10\). The eight-name witness there has \(I_T=1+31z\),
so \(H_2=63,\ H_3=94\) at \(U_1=7\). An evaluation at three
is a separate count from the Hamilton path count at two.

## An exact alignment of the two readings at the even rungs

In the [Gaussian family](petersen-twelve-geodesics-and-rooted-cubics.md)
write \(a=11+10t,\ b=2,\ p=(a+1)/2,\ q=p-2\).
Require \((p,p+1)=(A_j,B_j)\). This forces \(a=M_j-2\),
and reduction modulo ten gives \(j=4h+2\), \(h\ge0\). Conversely
all these rungs work, with
\[
   t_h=(63\cdot81^h-13)/10,\qquad
   t_0=5,\qquad t_{h+1}=81t_h+104 .
\]
The first list has \(B_j\) ways to split the run \(A_j\), the second
has \(A_j-1\). Hence its graph has diameter \(D=2A_j=M_j-1\).
The earlier unswitched threshold is \(D+2\), the prime-corrected one
\(D+4\). The next rung has \(K_{j+1}=3K_j\) and the earlier switched
threshold is \(3D+4\). These are identities in the common integer
parameter. The geometric splits are not payments on a prime path.

At \(h=0\) we have \(p=31,\ p+1=32,\ a=61,\ D=62\).
The same 31 counts odd cycles in the displayed eight-name witness.
On the graph \(G(3725,1832)\) the second list has thirty splits and
six of them merge masks 5 and 40 under the rooted cubic statistic.
At \(G(125,57)\) the separate 31 versus 32 modular transition instead
uses masks 10 and 41. The witnesses distinguish the two mechanisms.

## Why the fourth ternary digit is exact

Use the sorted five values \(M_W(c)\) of a single split from the
[coefficient theorem](petersen-twelve-geodesics-and-rooted-cubics.md).
For every \(m\ge2\) the following are equivalent.

1. At every \(h\ge1\), every split separately distinguishes all twelve
   tournament classes by the multiset of five residues modulo \(m\).
2. \(81\mid m\).

**Sufficiency.** At \(h\ge1\) one has \(t_h\equiv23\bmod81\).
Twice each entry is an integral quadratic polynomial, and 2 is a unit.
The finite table at 23 modulo 81 has twelve distinct spectra in each
split, using the two lists with \(j'\) reduced modulo five within
each list. For example the exceptional second-list residue \(j'=1\)
gives the pairs \(\pm32\) and \(\pm22\), each with three zeros,
for classes 5 and 40. Modulo 27 they still agree up to sign.

**Necessity.** In that residue the sum of the two signed amplitudes
is \(3(5-t)(t+2)/2\). For every \(h\ge1\),
\[
          t_h-5=63(81^h-1)/10,\qquad
          t_h+2=(63\cdot81^h+7)/10.
\]
Their 3-adic valuations are two and zero. Thus the sum has valuation
**exactly three**. Write \(m=3^v b'\) with \(3\nmid b'\).
The affine update of \(t_h\) is a permutation modulo \(2b'\).
It returns to 5 there for infinitely many positive \(h\). At each
return the sum also vanishes modulo \(b'\), including the denominator
two. If \(v\le3\) the spectra agree modulo \(m\). This rules out every
such modulus, with infinitely many witnesses. Including \(h=0\) would
make every single-split uniform guarantee impossible even over the
integers.

## Pooling changes the answer to 56

Compute the integer \(L_t\) in the linked theorem before reducing it.
On this ladder \(t_h\) is odd and the decoder table gives even values
for all masks. The least modulus separating the twelve values of
\(L_{t_h}/2\) at each \(h\ge0\) is 56. Equivalently the least modulus
for \(L_{t_h}\) is 112. Modulo 112 the update interchanges 5 and 61.
In table order the two rows of halved residues modulo 56 are

    39  5 31 33  7 55 18 16 51  4 44  0
    11  5  3 33 35 27 46 44 51 32 16  0

Both are injective. For minimality the checker iterates the update
from 5 until a state repeats for each modulus 2 through 111. Each
has a collision somewhere. Any smaller modulus on the halved values
would give one below 112 on the original values.

No power of two suffices uniformly, despite the small answer 56.
Subtract the decoder polynomials for masks 40 and 41 to obtain
\[
            -2(t+1)(21t+23)=-32(3+4w)(16+21w),
              \qquad t=5+8w .
\]
The ladder visits every \(w\) modulo every power of two. Indeed
\(\nu_2(t_{h+d}-t_h)=3+\nu_2(d)\) for \(d>0\), by factoring
\(81^d-1\) and successive squaring from \(81\equiv1\bmod16\).
This makes the first \(2^e\) values of \(w\) distinct modulo \(2^e\).
Take \(w\equiv-16/21\bmod2^e\). The two masks then coincide to
arbitrarily many low bits. Retaining the 7 in \(56=7\cdot8\) repairs
what those bits alone lose.

## How the three harmonic primes lose a phase

The [three sandwich matchings](twin-sandwich-three-matchings-and-the-full-fermat-quartet.md)
supply the transform \(\lambda/(\lambda-1)=9\) at \(\lambda=9/8\),
the exact two-rung multiplier. The orders of 9 modulo \(5,7,17,61,73\)
are \(2,3,8,5,6\). Here
\(\Phi_5(9)=11^2\cdot61\), and \(\Phi_6(9)=73\) is the fourth,
equianharmonic reduction. These equalities locate 61 in a second
way, via the multiplier instead of the run length.

The raw \(U_i\) modulo \(5,7,17,61\) has least joint period 40.
The factor 7 kills precisely the mod-seven clock. Reading \(U_i/7\)
instead, upgrading 7 to 49, or simply adjoining 73 to the original
list gives least period 120 in each case. This follows by taking the
least common multiples after cancelling the unit factors in
\(U_{i+d}-U_i=7\cdot9^i(9^d-1)/8\). No single permutation on twelve
letters can even have order 40, since a factor eight and a factor
five cost at least thirteen letters on separate cycles or forty
together. These are arithmetic phases of the ladder, with no
implication that a Fermat quartet acquires a second central flip.

## Replay

Run the [checker](../04-computation/experiments/chanpak_gaussian_phase.py)
from the repository root. It imports the path coefficients, checks the
twelve spectra at 23, enumerates the small modulus orbits, and reads
the two polynomial rows used in the binary obstruction.

    python3 -B 04-computation/experiments/chanpak_gaussian_phase.py
    python3 -OB 04-computation/experiments/chanpak_gaussian_phase.py

## Forecasts versus results

Before the first sync at `45ed5b722a` I expected the three harmonic
reductions to separate globally on the dyadic ladder, the missing
twelve to form two sheets over the markings, a closed-walk lower
bound for the diameter, a fixed-point mismatch under converse, and
a four-cycle on the addresses. The
[dyadic exclusion](fermat-three-matchings-and-pascal-degree.md)
and [hole and overlap maps](petersen-twelve-geodesics-and-rooted-cubics.md)
give the precise surviving versions. The closed-walk guess missed
the open endpoints. The Lee corner controls the length. The incoming
[double-cover calculation](tournament-five-petersen-double-cover.md)
separates the involutions. A further guess that a single carry
would choose one of the two gap offsets missed the distinction
between scaled and unscaled addresses above. Finally, the predicted
loss of the relative coordinate is exact for the diagonal Nim
operations. It leaves the arithmetic existence problem open.
