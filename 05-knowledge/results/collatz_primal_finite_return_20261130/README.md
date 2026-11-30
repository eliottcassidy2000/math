# The primal Collatz chain: exact finite returns and the modulus-to-integer gap

**Status:** the unaccelerated spatial Markov model and its return laws are
proved here. The universal return of positive integers to the literal
integer 1 is exactly the open Collatz conjecture.

## 1. What is deterministic and what is Markov after sampling?

The primal map is F(x)=3x+1 when x is odd and F(x)=x/2 when even.
It is a deterministic Markov chain on positive integers, with kernel
delta_(F(x)). From 1 it cycles 1->4->2->1, so the first positive return
is exactly 3. Requiring every initial positive integer to hit this
cycle is the [classical conjecture](https://arxiv.org/abs/math/0309224);
renaming the transition kernel does not change it.

In fact there is no nontrivial deterministic congruence quotient of
this primal map modulo a single integer M. If M is even, two even
inputs separated by M have outputs separated by M/2. If M>1 is odd,
inputs M and 2M agree modulo M but give outputs 1 and 0 modulo M.
In particular a finite model that remembers an odd modulus and parity
cannot be a pointwise factor (it would be a modulus-2q model).

There is instead an exact spatial model. Independently specify an odd
modulus q and a Haar-uniform 2-adic lift of the chosen initial parity.
Equivalently take limiting natural densities of positive integers in
the specified residue-and-parity progression. States are
(O,x),(E,x), x in Z/q. Write L(x)=3x+1, D(x)=x/2 mod q. The rules are

    (O,x) -> (E,L(x))                        with probability 1,
    (E,x) -> (O,D(x)) or (E,D(x))            with probabilities 1/2.

Indeed 3u+1 takes Haar on the odd class bijectively to Haar on the
even class (3 is a 2-adic unit). Halving takes Haar on the even class
to Haar on all of Z_2; conditioning on the new parity leaves Haar
on that parity class. CRT makes the fixed odd-modulus information
independent of these dyadic classes. Induction works conditioned on
every observed finite history. This proves the spatial Markov law,
not a random parity rule on a particular deterministic integer.
See [Kontorovich–Lagarias on stochastic models](https://arxiv.org/abs/0910.1944)
and [Bernstein–Lagarias on the exact 2-adic conjugacy](https://websites.umich.edu/~lagarias/doc/bernstein.pdf)
for the surrounding context.

## 2. The accelerated chain is the odd-state return kernel

From an O state, the number k>=1 of successive halvings up to the
next O has probability 2^(-k), and the raw excursion length is k+1.
The next O residue is D^k L(x), exactly the
[weighted odd multiplication row](../collatz_odd_table_weighted_inverse_20261130/README.md).
Thus the old model has mean tick length 3 in the new primal clock.

Here is also an exact return-time generating function, not merely
a mean. Put U_g f(x)=f(g(x)) for a residue map g, and use z as a
formal time marker. The odd-excursion matrix is

    B(z)=z^2 U_L U_D (2I-z U_D)^(-1).

The (1,1) entry of (I-B(z))^(-1) gives the generating function U(z)
of all visit probabilities to (O,1), including the visit at time 0:
a visit at positive time is a composition of successive excursions.
Writing R(z) for first positive return, the first-return decomposition
gives U=1+R U, so R=1-1/U. Thus the entire finite-model return law
is rational and is determined by the multiplication table and shift.

## 3. Exact expected raw return: 21 mod 7, 33 mod 11

Let nu_q be the stationary odd-to-odd distribution from the companion
note. If q=3^a m with gcd(m,3)=1, it is uniform on the m-coordinate
times a law rho_a on the ternary coordinate. For a>=1 the support
of rho_a is all units: 2 generates the units mod 3^a, since its
order is 2 mod 3 and v_3(2^2-1)=1, and every input has L(x) a unit.
The companion proves uniqueness by exact collapse at the ternary
coordinate and contraction away from 3. Thus the odd-to-odd chain
has one recurrent class, with positive mass at residue 1; all states
reach it almost surely. The primal chain has the same class on odd
sites; even sites become odd almost surely. Its recurrent class is
aperiodic: it contains odd 1 and odd -1, with respective return words
of lengths 3 and 2 (each has positive probability).

In the primal stationary distribution the probability of an odd
time is 1/3 from the two-state parity chain, and its conditional
odd residue law is nu_q (stationary for the embedded return chain;
equivalently solve the two parity-block balance equations). Hence

    pi(O,1)=nu_q(1)/3,
    E_(O,1) first positive return = 3/nu_q(1) = 3m/rho_a(1).

Use rho_0(1)=1. For the mean identity one may use
[the standard finite-chain return formula](https://doi.org/10.1090/MBK/107),
or count visits to each state over a return excursion and normalize
to obtain the stationary law; the return state contributes one visit.
In particular the expectation is 3q for gcd(q,3)=1, in **raw**
steps, not accelerated steps. Thus it is literally 21 mod 7 and
33 mod 11, but this 21 is a mean return time, not a tournament path
count. The first possible return is 3 with probability 1/4 for
q>=3 (the k=2 excursion from 1), not probability one as on the
fixed integer cycle.

At q=9, rho_1(1)=1/3 and rho_1(2)=2/3. For an odd-to-odd
arrival at 1 mod 9, k=2j mod 6 and the source modulo 3 must be
(4^j-1)/3=j mod 3. The weights on j=1,2,3 are 16/63,4/63,1/63,
so rho_2(1)=(16/63)(1/3)+(4/63)(2/3)=8/63. The expected primal
return is 189/8, not 27. The replay solves the return system over
exact rationals and checks the short spatial distributions against
actual positive integers.

## 4. All finite shadows can recur without one exact return

There is a compatible spatial model on the inverse limit over odd
moduli: take an independent odd-profinite starting coordinate
and dyadic Haar lift, and use the same parity choices for all q.
The maps L,D act coherently in every odd modulus. With probability
one, **for every fixed odd q** its projection visits (O,1 mod q)
infinitely often; take the countable intersection of the preceding
finite recurrence events. But if the starting 5-adic coordinate
is Haar-uniform and independent, then at each raw time this coordinate
is still Haar, even conditional on the branch history, because every
branch is a 5-adic affine bijection. The event that it is exactly 1
at one time has probability zero; the union over all integer times
still has probability zero. Hence in this very model all finite
recurrences coexist with almost-sure non-hitting of the exact
profinite point 1. The order of the quantifiers matters.

A second boundary is visible in a real-valued random analogue.
For independent k with weights 2^(-k), the odd-step affine
multiplier A=3/2^k has E log A=log(3/4)<0 but E A=1.
The backward series X=(1/3) sum_(j>=1) A_1...A_j converges almost
surely by the strong law and solves the stationary equation
X=(distribution) A(1/3+X') with X' independent of A. Its expectation
is infinite, since the E of every product is 1. Negative logarithmic
drift is real evidence about that stochastic scale, but neither
it nor the finite recurrence results enforce the actual sequence
of parity guards of a positive integer.

Replay: python3 replay.py (exact standard-library arithmetic).
