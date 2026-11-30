# Exact behavior quotients: Collatz bits, prime errors and two-flip tournament tomography

**Status:** elementary reconstruction theorems and finite replay. No fast
ordinary Hamilton counter, Collatz convergence, or Chan–Pak coverage.

## 1. What can be discarded without altering future observations?

For a state x, let actions be the permitted operations (time steps or arc
flips) and o the observable. Call two states equivalent if every finite
word of actions, including no action, gives the same o from both.
Equivalence is preserved by every action by prepending that action to a
word. It is the coarsest quotient on which both all actions and o can be
computed exactly: any such quotient must identify only behaviorally
equivalent states. This definition does not claim the quotient is easy to
compute. The following three readouts have very different exact quotients.

**Collatz.** Use the shortcut map S with S(x)=x/2 on even x and
S(x)=(3x+1)/2 on odd x, and observe parity at each time. The first k
observations are exactly a coordinate system on the 2^k residues, as in
the [Bernstein–Lagarias conjugacy](https://websites.umich.edu/~lagarias/doc/bernstein.pdf).
More precisely two distinct integer starts share exactly v_2(x-y)
initial parities: at each same-parity step the difference is divided by
2 and multiplied by an odd integer (1 or 3); when its valuation reaches
zero the next observed parities differ. This proves that no two integer
states can be identified while retaining their whole exact future tape.
A uniform dyadic residue makes that finite tape an iid fair sample,
without making any bit stochastic once x is specified.
A fixed odd-modulus residue provides no restriction on a finite parity
tape (CRT). See the [prior finite return](../collatz_primal_finite_return_20261130/README.md)
and [coin/carry](../amm12592_collatz_carry_guard_20261130/README.md) packets:
integer endpoints need a further ternary carry guard even when word
length and bias weights agree.

**Prime counting.** Retain B(n), the rounding-safe integer baseline in the
[exact error register](../exact_prime_error_register_symmetry_20261129/README.md),
and Q(n)=pi(n)-B(n). Then the next prime bit is

    1_prime(n+1)=Q(n+1)-Q(n)+B(n+1)-B(n).

Exact Q and exact pi are algorithmically equivalent up to the cost of
the baseline. A sufficiently accurate signed real error, to strictly
less than 1/2 with exact arithmetic, also suffices by rounding; an
envelope is different from an approximation of this accuracy. Even
monotone 0/1 jumps and error bounded by 1 from li do not characterize
the staircase: for n>=3, floor(li(n)) has 0/1 jumps; both occur
infinitely often since li is unbounded and o(n). Swapping an adjacent
01 to 10 at any arbitrarily late such corner changes the staircase at
exactly one integer by 1, still within 1 of li. This is a model
obstruction, not a false prime count asserted to satisfy all prime laws.

For the shift action on the integer cursor and observable prime bit,
no two positions have the same infinite future. In fact for a<b set
d=b-a and choose any prime P>=a. At one of the offsets
P-a+j*d, 0<=j<P, the two readings must differ: equality at all those
offsets would propagate primality from P along the progression to
P+P*d, composite. On the other hand no horizon independent of a,b
suffices, since factorials give arbitrarily long composite blocks.
This proof deals with distinguishability, not an improvement to the
time bound for evaluating Q.

## 2. Two adjacent flips recover relative arc direction

For a labelled tournament T let h(T) be its ordinary Hamilton path
count. Updates are named reversals of unordered pairs (not
isomorphism quotient moves). Write T^e for a reversal. Fix distinct
u,v,w, let e={u,v}, f={v,w}, and put

    M(e,f;T)=h(T)-h(T^e)-h(T^f)+h(T^(e,f)).

Write s_T(a,b)=+1 if a->b, and -1 otherwise. The exact theorem is

    sign M(e,f;T) = s_T(u,v)s_T(v,w),
    |M(e,f;T)| >= 2 h(T-{u,v,w}),                 (A)

using h(empty)=1. It extends the
[one-arc response](../tournament_batched_arc_responses_20261130/README.md)
from a numerical count comparison to reconstruction of the hidden arcs.

**Why the sign cannot cancel.** In the alternating sum a Hamilton
vertex word cancels unless it needs both e and f. Such a word contains
the consecutive block (u,v,w) or its reverse. For each word whose other
arcs are satisfied, exactly one of the four toggle states satisfies the
two selected arcs. Its contribution is the product of their two
orientation agreement signs. This is the same product for the reverse
block. The magnitude is therefore the number of these valid block joins,
without cancellation.

**Why the magnitude is never zero.** Fix any Hamilton word z_1,...,z_k
of the outside tournament. Allow either orientation of the three-site
block and any insertion gap. Put a_i=[z_i->u] and b_i=[z_i->w].
For k>=1 the two end gaps contribute (2-a_1-b_1)+(a_k+b_k);
the interior gap after z_i contributes
a_i(1-b_(i+1))+b_i(1-a_(i+1)). Adding and telescoping gives

    2 + sum_(i=1)^(k-1) (a_(i+1)(1-b_i)+b_(i+1)(1-a_i)) >= 2.

All these words are distinct, and deleting the block recovers the
outside word. For k=0 there are the two block orientations directly.
This proves (A) and also shows why the orientation of the chord
{u,w} does not enter.

**Reconstruction.** Choose a spanning tree of the line graph of K_n
whose vertices are the m=binom(n,2) unordered pairs. It is connected
when n>=3. Query h at the base, after each individual flip, and after
the m-1 incident-pair flips on the tree. This uses at most 2m queries
and no mask of size above two. Convert the sign in (A) to relative
signs in a fixed numbering of the unordered pairs. One arbitrary
root sign propagates all the others. Reversing that one choice
reverses every arc. Conversely T and its converse have the same
h after every named mask, by reversing Hamilton words. Thus the
coarsest exact behavior quotient for this action and observable
is **precisely the converse pair**, not the scalar h. The statements
at one or two vertices are immediate separately. This is a proof
about black-box values; it does not make the oracle efficient.
The margin makes it robust: for a given wedge, each of its four
values may even have absolute error strictly below
h(T-{u,v,w})/2 and the sign is still correct.

One-flip data do not suffice in general. At order four, with
lexicographic unordered pairs and a set bit meaning reversed,
masks 2 and 9 (not converses) both give the tuple
(3;1,1,5,1,5,5) of base and single-flip values. Flipping (0,1)
and (0,3) together gives respectively 1 and 5. This counterexample
does not assert a collision at every order.

## 3. Why fair-looking local statistics are not that oracle

For orientation signs x_e in {+1,-1}, expand h in Walsh monomials
product_(e in F) x_e. A monomial can appear only if F is a linear
forest (a disjoint union of paths and isolates). Contract its
nontrivial paths; there are n-|F| blocks. The two traversals
of a component of odd edge length cancel, while a component of
even edge length supplies a factor 2 with fixed sign. Thus the
raw coefficient is zero unless every component has even edge
length, and otherwise is

    +/- 2^r (n-|F|)! / 2^(n-1)

where r is the number of nontrivial components; the sign reads any
chosen traversal against the reference pair orientations. The empty
term is the mean n!/2^(n-1). Compare the different, cut-quotient
[forest expansion](../tournament_cut_fourier_squares_20261020/FOURIER_MODES_AND_COMMUTING_SQUARES.md).
The observation theorem used local conditional square responses, not
a global Fourier sample.

For any such nonempty F, choose uniformly among tournaments with
product_(e in F) x_e=+1, or among those with product=-1. Every marginal
on fewer than |F| arcs is iid fair in both ensembles, yet their mean
Hamilton counts differ by twice the coefficient, since all other
nonempty Walsh characters average to zero. Taking a longest even-edge
path gives |F|=2 floor((n-1)/2). Thus "all small samples are fair"
can miss an exact global response, even though carefully controlled
two-flip queries reveal all relative directions.

Replay with python3 replay.py: 31,512 incident-pair checks,
1,096 Fourier coefficient checks, and the one-flip counterexample.
