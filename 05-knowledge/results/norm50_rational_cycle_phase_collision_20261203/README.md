# The norm-50 move synchronizes a rational three-cycle

This is a literal connection, followed by a separation theorem.
Use the numerator coordinate g(t)=(t^2-29)/4 for
f(x)=x^2-29/16, so x=t/4. See
[Morton–Raianu](https://arxiv.org/abs/2105.07435) and the
[repository's earlier AP rigidity and order-six lift](../../../01-canon/theorems/THM-4146-rational-three-cycle-order-six-lift-horizontal-divisor-fibre-firewall.md).

## The same norm, different future

The Gaussian rotation (3+4i)/5 takes (1,7) to (-5,5).
For any integer c>=9 it preserves the four-term tetrahedral
sum Theta(c+u)+Theta(c-u)+Theta(c+v)+Theta(c-v) because it
is 4Theta(c)+c(u^2+v^2), with Theta(x)=(x^3-x)/6. Any
untouched singleton can be added.

Now feed the offsets themselves, not the translated
tetrahedral indices, into g. The states and ordered pair-sums
are

| time | first packet | second packet | sums |
|---:|---|---|---|
| 0 | (1,7) | (-5,5) | 8,0 |
| 1 | (-7,5) | (-1,-1) | -2,-2 |
| 2 | (5,-1) | (-7,-7) | 4,-14 |
| 3 | (-1,-7) | (5,5) | -8,10 |

Repeat the last three rows periodically. If one instead feeds
the full reflected packets (+/-1,+/-7) and (+/-5,+/-5), their
time-zero sums both vanish, and the displayed sums for
positive times double.

It is the only collision of the form "two distinct cycle
phases versus a repeated one" on a real monic quadratic
3-cycle. Indeed the two distinct phases must average to the
third (otherwise equality makes them equal). By the old AP
rigidity, a real 3-cycle in arithmetic progression is
m-d,m,m+d with m=-1/4,d=3/2 and c=-29/16. For a quick
check, in either cyclic ordering the image of the high point
minus the image of the low point is -d, so 4md=-d. Comparing
the images of the middle and low then gives 2m-d=-2 or 1.
Taking d>0 forces the former. Over any field of characteristic
not 2 or 3 the calculation forces the same unordered set
and parameter (switch d to -d when needed). For our example
the sums differ by 18 at the second step, so every prime
reduction other than 2 and 3 still detects the hidden phase at
the second step; p=5 only obstructs reducing the rotation's
matrix itself, not testing the two given packets.

On this cycle the squared preimages of the three phases
are 1,49,25. Their six unordered pair sums with repetition
are 2,26,50,50,74,98. Thus the dynamical synchronization
collision singles out exactly the same norm 50 as the
tetrahedral move in numerator coordinates.

## A two-probe recovery theorem and a moment hierarchy

For a pair of states x,y write m=(x+y)/2 and V=(x-y)^2/4.
Under the numerator quadratic map,

    m'=(m^2+V-29)/4,       V'=m^2 V/4.

In particular m and m' recover V=4m'-m^2+29, and hence
recover the unordered pair {x,y}. After the first step
above, both means are -1, but the variances are 36 and 0.
The next means differ by 9. The pairs are not equivalent
under iteration; they merely look identical to a single probe.
The same formula with a general monic quadratic f_c is
m'=m^2+V+c, V'=4m^2 V. The Jacobian of this polynomial update is singular at
m=0 or m^2=V:
its determinant is 8m(m^2-V). These cases respectively
mean the two inputs are opposites or one input is critical.
This computation is a comparison in a quotient coordinate
space, not a Keller-map counterexample.

For reflected packets use the squared offsets s_i=u_i^2.
After j>=1 iterations each observed sum is the sum of
evaluations of a fixed polynomial in s_i of degree 2^(j-1),
since g(u_i)=g(-u_i)=(s_i-29)/4. Thus preserving ordinary
power sums of the s_i through degree r preserves the first
1+floor(log2 r) positive-time observations. In the two-offset
case just two observations suffice: the first determines
s_1+s_2, the second determines s_1^2+s_2^2 and hence the
unordered squared offsets. The present fourth-moment
difference is 1^4+7^4-2*5^4=1152, divided by 64 at the
second step (and doubled if all four reflected inputs are
counted). This gives a systematic recipe for constructing and
auditing delayed-separation examples. It is only a sufficient
bound for longer packets, not a claim that the converse holds.

## Three phases are not a Gaussian rotation

The period-three phase permutation is realized on its marked
rays by the old Möbius map m(t)=(t-13)/(t+3), whose
normalized lift has order six and preserves
X^2+2XY+13Y^2=U^2+3V^2 (U=X+Y, V=2Y).
In (U,V) it multiplies U+V sqrt(-3) by (1+sqrt(-3))/2.
The Gaussian motion lives in Q(i), and (3+4i)/5 has infinite
order (a root of unity is integral, while its trace 6/5
is not integral). The fixed rational hexagon has squared
norm 48 in the old normalization; its rational rescalings
have norm in square class 3. No value in that square class is
a nonzero Gaussian rational norm: v_3 of a sum of two rational
squares is always even. In the opposite direction 50 is not
a norm of U+V sqrt(-3) over Q: if U^2+3V^2 has 3-adic
valuation zero, U is a 3-adic unit, V is integral at 3, and
the value is 1 modulo 3, whereas 50 is 2. The two models
therefore meet by an observation collision, not by identifying
their rational norm shells.

The exact interpolation defect is

    g(t)-m(t)=(t+7)(t-5)(t+1)/(4(t+3)).

They agree on the three marked phases, but even their return
derivatives disagree: g^3 has multiplier 35/8 on the cycle
and m^3 is the identity. This is a concrete firewall for
matching a divisor versus matching the dynamics. It also
explains why the six-point sign cover is not a rational
period-six orbit of g.

## Reuse the proof pattern, not the invariant blindly

1. Moment problems and observability: label a packet by mean
   and variance, or a longer packet by a sufficient moment
   list. A second observation can distinguish states that the
   first cannot; degree doubling says how much moment
   information a deeper observation can demand.
2. Tournament two-move probes: bit marginals alone miss the
   difference between {00,11} and {01,10}; the mixed readout
   differs by 1/2 in covariance. This is a two-bit counterpart
   to the mean/variance split, not a claim about Hamiltonian
   counts following the quadratic dynamics.
3. Three-phase signal or three marked branches: a uniform
   phase average misses both the synchronized and separated
   outputs on the same cycle; the nonconstant three-phase
   Fourier readings distinguish them. On Moore matching charts
   this suggests keeping simultaneous phase labels / transport
   rather than just taking a block average. It does not couple
   the arithmetic cycle to any particular Moore graph.
4. Pairs of polynomial branches: after a common nonlinear
   update, equal aggregate values need not define identical
   fibers. The exact interpolation defect above provides a
   finite sanity check before interpreting divisor agreement
   as monodromy agreement. The old repository theorem already
   emphasizes that distinction for the planar Jacobian problem.

Replay: node check.js.

### Thue–Morse gives arbitrary observation delays

For an intended first separating step j>=2, set m=2^j.
Divide offsets 1,...,2^m by the parity of the binary digit
sum of u-1; optionally include both signs of every offset.
The signed power-sum generating polynomial is
z*product_(r=0 to m-1)(1-z^(2^r)). Its zero at z=1 has
exact order m, so the packets agree through moment m-1
and differ at moment m. Since g^h has degree exactly
2^h, the arithmetic means under g are identical through
step j-1 and differ at step j. If both signs are included,
the initial sums are zero as well. The fixed-center
tetrahedral score agrees because the squared moments
agree (take a center bigger than every offset). This is
an explicit delay for every j, at a growing slot budget;
it does not provide a five-slot arbitrary delay. The
norm-50 example gets its first separation at step 2
with just two offsets instead of the generic eight.
