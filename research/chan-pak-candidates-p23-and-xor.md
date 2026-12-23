# One unordered Chan–Pak candidate per complementary block, including its mirror

**PROVED.** The single-candidate test from the [three-tenths window](chan-pak-uniform-three-tenths-window.md) extends to **every** complementary block, even the central one. One nearest-value test covers both orders of the addresses and both ends of the literal switch.

## Inheritance and predictions

At 56352e449d before the pull to cc83fc85a8 the working predictions were that guaranteed crossings would be too sparse for primes, a larger slope range would allow one candidate, a fixed suffix would freeze the Nim weight and initial Collatz carry, and mod 29 would remove whole lines. The working counterexample to free ternary recursion was [23 → 73 → 221](chan-pak-consecutive-tripling-obstruction.md). Two possible repairs were asymmetric addresses and retaining the positions of the carries. The latter gives the theorem here. The incoming Cayley orbit and directed-list counts concern other observables.

Write $H$ for the ordinary number of directed Hamilton paths. The [prime-atom reduction](../05-knowledge/results/chanpak_prime_atoms_paired_septuples_20261202/README.md) asks for $p,7p$ separately for every prime $p>3$ other than 7. The [six-site construction](../05-knowledge/results/chanpak_literal_square_shells_20261128/README.md) for $a,b\ge1$ has heights $L,L+2$ on strong tournaments differing by one arc, where
$$L=111+1280ab+287a+353b+29(f(a)+f(b)+(a\bmod2)+(b\bmod2)),$$
$$f(0)=0,\qquad f(2u+i)=f(u)+(1-i)(u+(u\bmod2))\quad (i=0,1).$$

Put $m=a+b$ odd, take $D=2^k\mid m+1$, $k\ge1$, and let $a=Du+v$, $b=Dw+D-1-v$ for fixed nonnegative $u,w$. Trim to positive addresses. Pair this block with its reflection $u\leftrightarrow w$. Use only $a<b$, interchanging the quotients if necessary. This gives a consecutive interval $I$ of smaller addresses. Discard empty intervals.

## A carry has a signed price

At a step $a\mapsto a+1$ in $I$, let $d=b-a$, $z=\nu_2(a+1)=\nu_2(b)<k$, $A=\lfloor a/2^{z+1}\rfloor$, $B=\lfloor(b-1)/2^{z+1}\rfloor$. Equality of valuations follows from $a+1+b=m+1$ and the step staying inside the block. Write $\epsilon=(A\bmod2)-(B\bmod2)$ and
$$S(a)=L(a,b)-33d=140+1280ab+320m+29(f(a)+f(b)).$$
Then
$$S(a+1)-S(a)=1280(d-1)+29\big[(d-1)c_z-\epsilon\big],\qquad c_z=-1+3/2^{z+1}.$$

Indeed the increment of $f$ at $a$ is $(2^{z+1}-3)A+2^z-1+[z>0]-(A\bmod2)$. Change the suffix $01^z$ to $10^z$ and sum the new zero prices. Subtract the same expression at $b-1$, using $2^{z+1}(B-A)=d-1$. This is the paired version of the [trailing rail calculation](hadamard-sharp-trailing-rail-hamilton-square-root-coverage-20261223.md).

At $a$ the four possible heights, in increasing order, are
$$S-33d,\quad S-33d+2,\quad S+33d,\quad S+33d+2.$$
They all precede the next four. Indeed the center step is at least $1251(d-1)-29$, whereas separation needs just $66(d-1)+2$ and $d\ge3$ on a step.

## One quadratic inversion, even at the peak

Put $r=\max I$ and
$$P(x)=S(r)+1280[x(m-x)-r(m-r)].$$
For target $N$, choose the integer $x\in I$ minimizing $|P(x)-(N-1)|$. This takes a clamped quadratic inversion and comparison of the two neighboring values. In a tie either choice works. **Every hit uses exactly this unordered address.** Test the four numbers there for actual equality.

For the proof, on any subinterval the sum of the $c_{\nu_2(a+1)}$ has absolute value at most $3/2$. In fact
$$c_z=\tfrac12-\sum_{j=1}^z3/2^{j+1}.$$
The mean term cancels since $\sum_{j\ge1}3/2^{2j+1}=1/2$. The discrepancy in the number of multiples of $2^j$ is at most one. Partial summation against the positive decreasing weights $m-2a-1$ from $a$ to $r-1$ now gives
$$|S(a)-P(a)|\le29\big(3(d-1)/2+(r-a)\big)\le58(d-1).$$
Thus a hit requires $|P(a)-(N-1)|\le58(d-1)+33d+1$. This is strictly less than half either available spacing $1280(d\pm1)$, including at $d=1$ where only the larger spacing is possible. This proves the test. Freezing at the **innermost** address and subtracting the reflection bias allow a small absolute error near the peak.

## What Nim and the Collatz step know

The maximal $k$ equals $\nu_2((a\mathbin{\rm xor} b)+1)$. In the low $k$ positions the bits are complementary, with Nim sum $D-1$, zero pairwise AND and combined Hamming weight $k$. Conversely, trailing ones in the XOR mean no carry was created in adding the low parts, hence $D\mid m+1$. The [cycle-packing read](chan-pak-8-9-and-the-two-k63-counts.md) returns $3m+1$. For $m=2^k h-1$ with odd $h$ the shortcut odd step $T(x)=(3x+1)/2$ gives
$$T^j(m)=3^j2^{k-j}h-1\qquad(0\le j\le k).$$
Exactly $k$ consecutive inputs are odd, and $\nu_2(3m+1)=1$ for $k\ge2$. The entire trajectory of the sum forgets the split. The step formula reads the changing carry **at the address**, which does retain it. For a further filter use $m^2+m+28-L=(2a-m+2)^2\bmod29$ from the cycle-packing note, testing $L=N,N-2$ separately.

For $m=23$ the run is $23,35,53,80$. The central block pairs $(8,15),(9,14),(10,13),(11,12)$ and their reflections. At $(10,13)$ the upper count is $174349=7\cdot24907$. At $(13,10)$ it is $174151$. Both have the same unordered weights and sum trajectory. At $m=127$ the address $(12,115)$ gives the prime $1811507$ beside $1811509=7\cdot258787$ with prime cofactor. Those are different primes. A same-prime example on one sum line is $m=797$, with upper counts $28761401$ at $(768,29)$ and seven times this prime at $(440,357)$.

## Why the good crossings cannot suffice

For $X\le N\le 14X$, the blocks guaranteed by the earlier window have $D\asymp X^{1/10}$, $m\ll\sqrt X$, $|a-b|\le X^{3/10+o(1)}$. Even granting every site in this region, there are $O(X^{2/5})$ possible sum lines and $X^{3/10+o(1)}$ sites per sum. Their union covers at most $X^{7/10+o(1)}$ targets. So for almost all primes $p$ in $[X,2X]$ **neither** $p$ nor $7p$ occurs there, by the prime number theorem. The same counting argument without the divisibility filter gives exponent $4/5$.

The unrestricted problem must change the supply of candidates. Different block pairs on a sum line can jump at the boundary. The nearest-value proof never crosses such a jump. Even $m$ has no complementary first bit. Nothing here restricts other tournament constructions.

**FINITE-EXACT.** Run `python3 -B 04-computation/experiments/chan_pak_p23_candidates.py` for the [test](../04-computation/experiments/chan_pak_p23_candidates.py) of all block scales for odd $3\le m\le255$, the examples above and long addresses.
