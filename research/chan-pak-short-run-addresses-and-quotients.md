# Logarithmic-width Zeckendorf residues and the price of exact quotients

**PROVED.** For every \(N\ge2\) and at **every** common width above
an explicit threshold \(n_*(N)=O(\log N)\), a transitive chain and
one apex realize every class modulo \(N\) containing an odd integer.
The word of apex wins starts in one, ends in zero and has no consecutive
ones. All resulting tournaments are strong. A single distribution on
such words gives each allowed class probability between \(3/(4M)\)
and \(5/(4M)\), where \(M=N/\gcd(2,N)\). The first possible common
width is thus \(\Theta(\log N)\), including for odd moduli.

The [previous Zeckendorf construction](chan-pak-zeckendorf-construction.md)
used \(O((1+\log N)(1+\log m))\) places with \(m\) the odd part of
\(N\). Its dyadic part suffices here. The extra logarithm in the
odd part can be removed by averaging the forward and reverse
moments together. The needed bound concerns the collision probability
of these two coordinates. Exact uniformity of the coordinates would
already be impossible modulo three.

In particular the ordinary count giving each desired class can be
taken **polynomial in \(N\)**. The exponent from the proof is large.
Forcing quotient zero is a separate obstacle. Even at the *least*
possible common width for this language, every count has quotient
\[
        \lfloor H/N\rfloor=\Omega(N^{1/\log_2\varphi-1}),
        \qquad \varphi=(1+\sqrt5)/2 .
\]
Allowing variable widths removes that uniform floor but retains an
address deficit. Below we quantify the necessary number of distinct
mixed-cycle corrections for any scheme using short runs, even to
reach primes alone. Unrestricted Chan–Pak remains **OPEN**.

## The ordinary count and its two moments

Count positions \(i\) from the right starting with zero. One means
the apex beats that chain vertex. Chain arcs point from left to
right. The endpoint bits give a spanning cycle. Write \(P\) for
the set of occupied positions and \(Y=(H-1)/2\). By the
[one-apex identity](chan-pak-zeckendorf-construction.md),
\[
           Y=\sum_{i\in P}2^{i-1}
               -\sum_{\substack{i,j\in P\\i>j}}2^{i-j-2}.       \tag{1}
\]
The endpoint zero and the absence of adjacent ones ensure integer
powers throughout. A Zeckendorf address is a word in this
no-adjacency language, with the endpoint conditions imposed separately.
The digits in (1) use **binary** place values.

Write \(M=2^a m\), with \(m\) odd, \(B=2^a\). For an odd divisor
\(t\mid m\) and any block of positions set
\[
        p=\sum 2^i,\qquad q=\sum 2^{-i}\pmod t
\]
over its occupied sites. The cross contribution of an earlier block
and a later block to (1) is \(-p_{\rm earlier}q_{\rm later}/4\bmod t\),
using global exponents. For the dyadic part, blocks separated by
occupied-site distance at least \(a+2\) have zero cross contribution.
We also arrange that each occupied position is at least \(a+1\)
so the linear sum vanishes modulo \(B\).

## A logarithmic block with small collision probability

Put \(L(t)=3+\lfloor\log_4(5t)\rfloor\). Inside a pattern of
length \(4L(m)+2\), use the sites
\[
    2j,\qquad 2L(m)+1+2j,\qquad 0\le j<L(m).
\]
Here and below offsets in a pattern are from its right edge.
Each site is an independent fair bit, and all other sites are
zero. Even consecutive patterns leave distance at least three
between their nearest sites. An ordinary random block consists
of 400 consecutive independent patterns. For every odd
\(t\mid m,\ t\ge5\), we claim that two independent draws satisfy
\[
            \Pr((p,q)=(p',q')\bmod t)\le t^{-23/16}.            \tag{2}
\]

For one pattern at any global shift, the squared absolute Fourier
coefficient at frequency \((u,v)\bmod t\) is
\[
            F(u,v)=\prod_i \cos^2(\pi x_i),
\]
the product over allowed sites, with \(x_i\) the centered real
representative modulo one of \((u2^i+v2^{-i})/t\).
For each of the two progressions retain its first \(L=L(t)\)
sites, in increasing exponent order. Write their phases \(x_j\)
in that local order. Then
\[
             e_j=4x_{j+2}-17x_{j+1}+4x_j\in\mathbf Z,
               \qquad 0\le j<L-2 .
\]
Indeed the two geometric ratios four and one quarter are roots
of \(4z^2-17z+4\), and all denominators are odd.

The two lists of integers \(e_j\) determine the frequency with
multiplicity at most \(\gcd(3,t)\). To see this, take two
frequencies with identical lists, and set \(y_j=t(x_j-x'_j)\).
These integers have absolute value less than \(t\) and satisfy
the corresponding homogeneous recurrence. The integers
\(4y_{j+1}-y_j\) grow by a factor four at each step, and
\(y_{j+1}-4y_j\) shrink by the same factor. Each has absolute
value less than \(5t\). Since \(4^{L-2}>5t\), both lists vanish
identically by integrality. Thus the phases agree. Differences
\(U,V\) of frequencies satisfy \(U4^i+V=0\bmod t\) at every
retained site. The steps of size two give \(15U=0\bmod t\)
and the gap between the first sites is odd. Since
\(4^d-1\equiv3\bmod15\) for odd \(d\), the latter gap gives
\(3U=0\bmod t\), with \(V\) uniquely determined.

On each progression \(\sum e_j^2\le625\sum x_j^2\), by the
triangle inequality for Euclidean norm and \(4+17+4=25\).
Also \(\cos^2(\pi x)\le \exp(-\pi^2 x^2)\) on the centered
interval, by integrating \(\tan z\ge z\) on the positive half.
It follows that
\[
 \sum_{u,v}F(u,v)^{400}
 \le \gcd(3,t)
 \left(\sum_{j\in\mathbf Z}\exp(-400\pi^2 j^2/625)\right)^{2(L-2)}
 \le t^{9/16}.
\]
For the last inequality \(400\pi^2/625>5.7\) and \(e^{5.7}>257\)
by the first eleven Taylor terms. The inner sum is less than
\(1+1/128\) by a geometric bound. Also \(2(L-2)\le6\log_e t\)
for \(t\ge5\), and \(\gcd(3,t)\le\sqrt t\) here. This proves the
claimed exponent since \(6/128<1/16\).

Over 400 independent patterns the squared coefficient is a product
of the individual \(F\)'s. Apply Hölder over frequencies with 400
equal exponents. The last bound holds uniformly under every shift,
so the sum of these products is at most \(t^{9/16}\). Fourier
orthogonality divides that sum by \(t^2\) to give (2).

## Keeping the quadratic correction

Process blocks from left to right. Fix an odd character of order
\(t\ge5\) on \(\mathbf Z/m\), written as \(e_t(cy)=\exp(2\pi i cy/t)\)
with \(c\) prime to \(t\). Keep the accumulated forward moment
\(x\bmod t\) and accumulated dyadic count \(d\bmod B\).
A block has its own value \(Z\) of (1) at the global offsets
and \(D=Z\bmod B\). Its action from before to after is the matrix
\[
 T_{(x,d),(y,f)}=\mathbb E\left[
  {\bf1}_{y=x+p,\ f=d+D}\ e_t(c(Z-xq/4))\right].
\]
The product of these phase factors is the character of the
actual \(Y\), cross terms included. The \(d\)-coordinate is
updated by translation. Fourier transforming that coordinate
gives blocks
\[
 K_{x,y}=\mathbb E\left[
     {\bf1}_{p=y-x}e_t(c(Z-xq/4))\,\rho(D)\right],
\]
one per unit-modulus character \(\rho\) of the dyadic group.
Holding \(p=y-x\) fixed and summing squares over \(x\) gives
by orthogonality
\[
 \|K\|_{\rm Frob}^2
   =t\sum_{p,q}
       \left|\mathbb E[{\bf1}_{(p,q)} e_t(cZ)\rho(D)]\right|^2
   \le t\,\Pr((p,q)=(p',q')) .
\]
Here the indicator means the moment pair realizes the specified
value. The odd character is primitive at its order, so every
distinct \(q\bmod t\) is resolved. Consequently the operator
norm of each ordinary random block is at most \(t^{-7/32}\),
even with arbitrary internal correlations between the moments,
\(D\) and \(Z\).

## The two end blocks and the order-three exception

Use two independent copies of the low-bit construction in the
[Zeckendorf note](chan-pak-zeckendorf-construction.md), one
before and one after all ordinary random blocks. When \(a>0\)
each copy uses \(k=\lceil a/3\rceil\) and eighteen rows of
length \(3k+a+7\). This is the cited low-bit construction
with \(t_{\rm low}=a+1\). Vary the input uniformly on
\([0,B)\). Its internal pair contribution to \(Y\bmod B\)
is a constant minus the input, hence uniform. In more detail,
the three row patterns have products of moment changes
\(1,-1/2,-1/2\), giving zero pair interaction between variable
bits in their sum. Pairing each row with its complement removes
the remaining linear dependence. The three markers reintroduce
exactly minus the input by bit positions modulo three. All rows
are zero-padded and the corrections are integral as in (1).
For \(a=0\) take both end blocks empty.

Before the first end block put a header of length \(5J\),
\(J=2a+3\), with a one at the leftmost site. Independently
choose uniformly \(h=0,1,2\). For \(h\ge1\) also occupy offsets
\(J,2J\) from the left and for \(h=2\) also \(3J,4J\).
Each added pair has both moments zero modulo three since \(J\)
is odd. Its internal contribution to \(Y\bmod3\) is the
nonzero constant \(-2^{J-2}\), and all its contributions
modulo \(B\) vanish. Thus every character of order three cancels
even conditional on a dyadic target.

Use sixteen ordinary random blocks if \(m\ge5\), and none
otherwise. Put \(J\) blank sites after each of the two end blocks
and after every ordinary random block. These gaps, together with
the end of the header, enforce all the dyadic separations above.
This gives the explicit threshold with \(r=16[m\ge5]\)
\[
 n_* = (7+r)J+36[ a>0 ]\,(3\lceil a/3\rceil+a+7)
                         +400r(4L(m)+2).
\]
Any extra sites may be blank at the right. The proof only
used estimates uniform in the global shifts.

## Counting with an exact low part

Fix \(d_0\bmod B\). After the header and the first end block
the vector of odd-character-weighted probabilities over \((x,d)\)
has Euclidean norm at most \(1/\sqrt B\). For each \(d\) the sum
of the absolute values over \(x\) is at most the probability
\(1/B\). At the other end the column of character-weighted
terminal probabilities for landing on \(d_0\), indexed by the
state before the final end block, has entries of modulus at
most \(1/B\) by its uniform dyadic output. Its norm is at most
\(\sqrt{t/B}\). Thus
\[
 \left|\mathbb E[{\bf1}_{Y=d_0\bmod B}\,e_t(cY)]\right|
       \le B^{-1}\sqrt t\,t^{-16(7/32)}
       =B^{-1}t^{-3}.
\]
The trivial character contributes \(1/B\) and the order-three
characters contribute zero. Summing the remaining bounds over
all orders, using at most \(t\) characters per order, costs at
most \(B^{-1}\sum_{t\ge5}t^{-2}<1/(4B)\). Fourier inversion
on the odd component proves the two probability bounds.
Finally \(H=1+2Y\) identifies these \(M\) joint classes with
exactly the desired classes modulo \(N\).

For deterministic construction at any such width one may use
the [apex recurrence](chan-pak-intersecting-triangle-cores.md)
and keep one witness per state consisting of the prefix integer
modulo \(2N\) and \(H\bmod N\). The prefix parity forbids a
second successive one and computes the adjacency correction.
Discarding duplicate states preserves every future transition.
This gives \(O(nN^2)\) transitions with predecessor storage.
The proof of existence uses no computation with complex numbers
at implementation time.

## What this says about exact integers

A strong word of length \(n\ge3\) has
\(1+2^{n-2}\le H\le1+2^n\) from the endpoint inversion
and (1). There are at most \(F_{n+2}\le2\varphi^n\) admissible
words. Hence common coverage of all \(M\) classes needs
\(2\varphi^n\ge M\), proving the lower bound on the quotient.
The constructed threshold gives the polynomial upper bound.
At small scales the first common widths for \(N=16,32,64,128\)
are exactly \(9,11,12,15\) respectively by the finite checker.

There is a tradeoff at *variable* width even with new cycle
interactions. Suppose each labeled binary address of width \(n\)
has runs of ones of length at most \(s\ge1\). Suppose also
that it supplies at most \(K(X)\) distinct counts at most \(X\),
including all allowed extra choices, and each extension retains
the strong one-apex parent on that address as an induced
subtournament. Either side may grow with \(X\). The retained
parent forces \(n\le2+\log_2 X\), by the endpoint inversion
and path insertion. The same argument applies whenever this
width bound holds independently, for instance at an edit
deleting the marked apex and replacing it while retaining a
strong cut on the same chain.

Let \(\lambda_s\) solve
\(\sum_{i=1}^{s+1}\lambda_s^{-i}=1\) in \((1,2)\).
The number of addresses of width \(n\) is at most
\(2\lambda_s^n\), by splitting at the first zero for
\(n>s\). For the initial widths \(n\le s\), use
\(\lambda_s\ge 2-2^{-s}\), which follows by substituting
into \((2-\lambda_s)\lambda_s^{s+1}=1\) and
\((1-2^{-s-1})^{s+1}\ge1/2\).
This gives \((2/\lambda_s)^s\le2\).
Thus the distinct output count up to \(X\) is
\[
 \ll K(X)X^{\log_2\lambda_s}
 \le K(X)X\exp(-2^{-s-2}\log_2 X),
\]
uniformly since \(\lambda_s\ge\varphi\).
The last inequality uses
\(2-\lambda_s=\lambda_s^{-s-1}\ge2^{-s-1}\).

Even to cover only the primes from 23 to \(X\), the output
count must be \(\gg X/\log X\). Indeed
\(\binom{2n}n\ge4^n/(2n+1)\) and each prime power in its
factorization is at most \(2n\), by subtracting the factorial
valuations one level at a time. Taking logarithms proves
the claimed elementary prime floor. Consequently
\[
 K(X)\gg\frac{X^{1-\log_2\lambda_s}}{\log X},
 \qquad
 2^{-s-2}\log_2 X\le\log K(X)+\log\log X+O(1).
\]
In particular at the Zeckendorf cap \(s=1\) some address must
have at least order \(X^{0.305758\ldots}/\log X\) distinct
outputs. A polylogarithmic bank requires
\(s\ge\log_2\log X-\log_2\log\log X-O(1)\).
For example changing only a bounded number of arcs at bounded
additional order supplies at most polynomially many choices in
\(n\) when all other comparisons are fixed by the address.
Free new-vertex comparisons or unrestricted mixed-cycle choices
can exceed that budget. A lower bound on their required variety
does not show that they realize a prescribed quotient.

## Controlling the high quotient and the low residue simultaneously

For unrestricted outer comparisons there is an additional absolute
consequence. Let \(P\ge1\) be an integer target, set
\(n=\lfloor\log_2 P\rfloor+2\), and assume \(n\ge n_*(N)+8\).
For every allowed class \(z\bmod N\) there is a strong one-apex
tournament on \(n+1\) vertices satisfying
\[
            H\equiv z\pmod N,\qquad
            P\le H\le P+O\!\left(\sqrt P\,2^{n_*(N)/2}\right).
\]
In particular when \(P\) is odd take \(z=P\bmod N\). The remaining
excess is **exactly** \(jN\) with
\[
          0\le j\ll\sqrt P\,2^{n_*(N)/2}/N .
\]
For some absolute \(\delta>0\) this is \(O(P^{3/4}/N)\) for
\(2\le N\le P^\delta\) and sufficiently large \(P\), since
\(n_*(N)=O(\log N)\). The bound controls the range of \(j\).
It cannot force \(j=0\) for every odd target in this single-apex
class, by the [known density obstruction](chan-pak-single-feedback-vertex-distinct-density-ceiling.md).

To prove the bound, put \(k=\lfloor(n-n_*)/2\rfloor\).
Prescribe the first and last \(k\) bits arbitrarily, with first one
and last zero. Apply the construction in the middle \(n-2k\) places,
**omitting the initial one of the header**, since the prefix now
ensures strongness. The first \(J\) header positions are blank.
There are also \(J\) trailing blanks. The only possible adjacent
ones lie in the prescribed parts. In (1) an adjacent pair would
subtract one in place of \(1/2\), by the extra adjacent inversion
term. These corrections are fixed. More precisely, evaluate both
outer parts by their own linear and pair sums with the corrected
adjacencies. They are fixed integers since the last site is zero
and all other exponents are nonnegative. Their cross terms with
other blocks still use the same two moments, and vanish modulo
\(B\) by the gaps. Thus the prefix merely initializes the two
registers and the suffix gives a fixed terminal translation and
a phase of modulus one. The initial and terminal norm bounds are
unchanged. Consequently all the residues are still available.

Read the whole word as bits \(b_0,\ldots,b_{n-1}\) from the left.
Define
\[
 u=\sum_i b_i2^{-i-1},\qquad v=\sum_i(1-b_i)2^{i-n}.
\]
Expanding \(2^nuv\) on pairs \(i<j\) gives the ordinary inversion
weights \(2^{j-i-1}\) before the adjacency bonus, and the sum on
\(i>j\) is at most \(n\). Hence \(|H-2^nuv|\le2n+1\).
Choose the prefix and reverse-complemented suffix to be the first
\(k\) binary digits of
\[
             \alpha=\sqrt{P/2^n+3\cdot 2^{-k}},
\]
using terminating expansions if needed. Since \(1/4\le P/2^n<1/2\)
and \(k\ge4\), \(\alpha\in[1/2,1)\). Thus both required endpoint
bits hold. Each of \(u,v\) differs from \(\alpha\) by at most
\(2^{-k}\), so the normalized product differs from \(P/2^n\)
by between \(2^{-k}\) and \(5\cdot2^{-k}\). The slack absorbs
\(2n+1\le2^{n-k}\) here, yielding the stated one-sided bound.
This selects a short interval of possible *integer* quotients
before filling the residue, allowing arbitrary runs only in the
two outer parts.

## Reproduction

The [checker](../04-computation/experiments/chan_pak_short_run_addresses_and_quotients.py)
uses independent path recursion through width nine, the
dyadic block through nine bits, exhaustive frequency and exact
moment-distribution checks at small odd orders, and the first
common widths from the state recursion. It includes the failure
of contraction at order three and checks all six middle bits at sampled outer targets for prefix lengths four to six. The general bounds follow from
the proofs above.

    python3 -B 04-computation/experiments/chan_pak_short_run_addresses_and_quotients.py
    python3 -OB 04-computation/experiments/chan_pak_short_run_addresses_and_quotients.py
