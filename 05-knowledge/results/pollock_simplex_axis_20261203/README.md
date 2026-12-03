# Polygonal and simplex axes: sharp staircases, local budgets, and cubical unit edits

Let S_d(n)=binom(n+d-1,d), n>=1. Write h_d for the minimum universal
budget, retaining multiplicities and permitting at most that many
positive pieces.

## A sharp contrast between axes

The Fermat–Cauchy theorem gives the upper bound r for r-gonal
numbers (https://isa-afp.org/entries/Polygonal_Number_Theorem.html).
It is forced by 2r-1: the first three values are 1,r,3r-3 and
2r-1<3r-3 for r>=3. Only 1 and r can be used, and the cheapest
partition is r+(r-1) ones. Thus the polygonal axis has exact budget r.

On the simplex axis, suppose 1,...,k all divide d. Then
S_d(j+1)=(1+d/j)S_d(j) for j=1,...,k. All numbers from 0 to
S_d(k+1)-1 have a unique mixed-radix digit vector on the first k
simplex sizes with digit at position j at most d/j. From any
decomposition, consolidate (1+d/j) copies at level j into one
copy at level j+1. The operations only decrease the count, and
terminate in the unique normalized representation. Therefore
the exact maximal minimum in this entire prefix is d*H_k, with
H_k the kth harmonic number, attained at the upper endpoint.

In particular d=lcm(1,...,k) gives h_d/d>=H_k, which grows without
bound. There can be no universal linear formula on the dimension
axis, let alone d+2. Some computed consequences (d,k,target,min):
(12,4,1819,25), (24,4,20474,50), (60,6,90858767,147),
(420,7,488761105565009,1089), (840,8,6415993564871716253,2283),
(30240,10,176540613491580714904674165747840485724,88572).
These are exact prefix maxima and lower bounds on h_d, not global
upper bounds. In every fixed dimension finiteness follows from
Waring–Kamke for integer-valued polynomials, but this does not give
a sharp number of pieces. See Ford, https://doi.org/10.1112/S002461070000884X .

## Exact local budgets on prime powers

Put d=p-r for p prime and 2<=r<p. View S_d(n) as binom(x,d) with
x=n+d-1. Since d<p, reducing x modulo p gives values zero for
x<d, and for x=d+j, 0<=j<r, values
(-1)^j binom(r-1,j) modulo p. This follows directly by expanding
binom(p-r+j,j). In particular the integer palettes for r=2,3,4
are respectively {0,+/-1}, {0,1,-2}, {0,+/-1,+/-3}.

For each a>=1, the exact minimum number of d-simplex terms to
cover every class modulo p^a is:
- r=2: (p-1)/2;
- r=3: ceil((p+1)/3);
- r=4: ceil((p+1)/6).

Indeed with k slots the integer sumsets of these palettes are:
[-k,k]; [-2k,k] minus -2k+1; and [-3k,3k] minus +/- (3k-1)
(for k>=1). For the second statement vary the number of -2
terms; all but the bottom gap are filled by the overlapping
intervals coming from the 1 terms. For the last statement use
residues 0,1,-1 modulo 3 and fill the rest with +/-3, which
explains the two gaps just below the extremes. Fold the ranges
modulo p to obtain the displayed budgets. For example the r=3
range needs length at least p+2 to fill its bottom gap, and the
r=4 ranges at odd primes p>=5 either need one more step when
the range length is p, or exactly p+2 already suffices because
each of the two missing positions is copied at the far end.

Higher prime powers require no additional slots in these three
cases. The zero value has a regular root (all falling-factorial
roots modulo p are simple). At x=d+j the logarithmic derivative
of binom(x,d) is H_(r-1-j)-H_j modulo p. For r=2 all nonzero values
lift regularly. For r=3 the only singular nonzero value is -2;
the all--2 sum can be replaced modulo p by the integer sum obtained
by adding p to its bottom value, since 3k>=p for the sharp k.
The new sum has a regular slot. For r=4 only p=11 can have
singular nonzero values, namely +/-1. The two-slot residues 0,
+/-1 can use a zero slot, +/-2, +/-3, +/-4 can use a +/-3 slot,
and +/-5 use two copies with the opposite sign
(that is, +5=-3-3 and -5=3+3 modulo 11). Thus in all cases
one coordinate can be lifted to the prescribed residue by Hensel.
Lower bounds at p necessarily persist. All lifts can be chosen
with positive indices, by adding multiples of p^a.

For example dimension 57 has exact budget 29 modulo every power
of 59, and 11 modulo every power of 61. These are congruence
budgets, not representation theorems for integers.

For any fixed r, put D_r=max A_r-min A_r where A_r is the
signed Pascal palette with 0. The local budget at p as p tends to
infinity is p/D_r+O_r(1). The width kD_r supplies the lower bound.
For the upper bound shift the palette to contain 0,D_r. The
differences generate every residue modulo D_r since original 0
and 1 differ by one. Choose one bounded sum per residue and fill
with copies of D_r and then zeros. This proves that a k-fold
sum covers every integer of [C,kD_r-C] up to the overall shift,
for a fixed C depending on the palette. One additional zero slot
always suffices to Hensel-lift to prime powers when no shorter
regular choice is guaranteed.

## The cube that executes one unit of arithmetic

S_d(n) counts weakly increasing d-tuples of labels from n choices.
Adjoin d distinguished new labels and alternate over which subset
is enabled. By inclusion-exclusion the only remaining tuple uses
all d new labels exactly once. Thus the two colors of the d-cube
give Delta^d S_d=1, with 2^(d-1) pieces on either side.

This term budget is optimal among every odd-gap move that preserves
the first d-1 index moments (and preserves the number of slots).
If A,B are the two index multisets with k slots, their signed
polynomial P(z)=sum_A z^a-sum_B z^b is divisible by (z-1)^d,
say (z-1)^d Q(z), in Z[z]. The actual difference in simplex sums
is Q(1), since their coefficient of n^d is 1/d!. If the gap is
odd then Q(-1) is odd. Hence 2k>=|P(-1)|>=2^d. Equality also
forces the two packets to use opposite index parities throughout.
For an arbitrary integral gap h, any prime l not dividing h gives
2k>=l^(d/(l-1)): the cyclotomic norm of zeta_l-1 is l, and
Q(zeta_l) has nonzero integer norm, since its reduction modulo
(1-zeta_l) is h mod l. This recovers parity for l=2.
For an integer-valued degree-d figurate polynomial with leading
coefficient t/d!, the same bound applies when the gap divided
by t is odd; preserving the lower moments forces that gap to
be a multiple of t.

For tetrahedral five the unit edit thus consumes at least four
slots; for pentatope eight it consumes all eight. The explicit
pentatope stencil is (m-2 once, m six times, m+2 once) versus
(m-1 four times, m+1 four times), with difference 1 for m>=3.
But its centers hit only O(X^(1/d)) distinct levels up to X.
Even a finite bank of translated four-term tetrahedral unit
edits plus one arbitrary tetrahedral filler can hit only
O(X^(2/3)) start heights; it cannot be a complete five-term proof.

Octahedral f(n)=(2n^3+n)/3 shares the cubic shapes but its top
difference is 4, so a common translation of a fixed packet
cannot give a constant odd gap: constancy forces equality of
the first two moment sums, then the gap is divisible by 4.
Unit edits still exist with an asymmetric choice of indices,
already O(1)+O(7)=232 versus O(5)+O(6)=231. This is a reusable
two-slot seed but alone gives no coverage theorem at seven.

## Finite geometric extension for Kim's eight-pentatope problem

For four-dimensional simplex numbers, the sharp candidate eight
is due to Kim; see https://doi.org/10.1007/s00025-025-02498-z .
The certificate here covers a finite prefix, not the conjecture.

1. Exact shortest-path DP through 10,000,000 uses the recurrence
   M(n)=1+min_{S_4(i)<=n} M(n-S_4(i)), M(0)=0.
   The only values needing eight within this range are 64,99,119,
   189,314,774; no larger budget occurs. The last value needing
   more than six is 1,575,319.
2. To cover targets from 10,000,001 through 256,000,000 with six
   pieces, first translate the five-term set in the DP window by
   each possible pentatope (bitset shifts). For each of the
   1,661,278 targets not covered that way, search a two-pentatope
   sum in [N-10,000,000,N] whose residue uses at most four pieces
   in the DP. All succeeded; the largest number of failed candidates
   before a witness was 634. This proves a six-piece interval
   1,575,320 through 256,000,000.
3. The interval is a terrace: if an entire interval [L,H] has a
   budget b, then translate it by consecutive S_4(i), including
   S_4(0)=0. These integer intervals overlap or touch whenever
   S_4(i+1)-S_4(i)<=H-L+1. The gap is the cardinality of one
   three-dimensional simplex facet layer (Pascal subtraction).
   Therefore the merged terrace costs only b+1 pieces, independent
   of how many translates it uses. From the six-piece interval
   the last translate has index 1150, giving seven through
   73,512,085,600 above L. The already checked prefix extends that
   seven-piece interval downward to 775. Another lift with last
   index 7611 gives eight through 139,999,364,774,101.
   The original computation covers the small bottom prefix.

Thus EVERY integer up to 139,999,364,774,101 has an eight-piece
certificate, and 64 needs eight. Nothing in this verification asserts
that no further exception to the eight-piece budget exists.

Replay: node invariants.js (short) and node pentatope.js (larger scan).
