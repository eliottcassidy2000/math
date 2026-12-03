# Three-color Fibonacci stripes on the Ferrers staircase

## Which convention is being colored?

Use F_0=0,F_1=1, with unit slots A=F_(-1)=1, B=F_1=1,
C=F_2=1. In the older color naming these were A=black, B=blue,
C=red. Keep the zero at index 0 present and forced off:
A,B may occur jointly, while B,C may not. Deleting the zero
and joining its former neighbors instead forbids A+B.
In particular the value 2 has legal marked realizations A+C
and (with the zero retained) A+B, in addition to the singleton F_3.
The zero is invisible to lengths but not to adjacency.

The recovered canonical rule takes the lexicographically largest
proper nonconsecutive support at every level. This never uses
A+B together, so its actual stripe is unchanged by zero removal,
even though the space of alternatives changes. Nonconsecutivity
alone does not select a unique stripe. In particular the earlier
human-supplied letter at position 35 was B, while canonical has C.
The prior shared-dictionary and occurrence-dependent analyses
distinguish what survives at that address:
../zeckendorf_target_selection_20261113/history/SHARED_DICTIONARY.md
and ../session41_owned_attachments_fibonacci_20261023/fibonacci/RESULTS.md .
Do not silently treat the canonical continuation as the only legal
continuation or the user's final intended selection.

For an ordinary length-N row, use positions j=1,...,N left to
right. Its color at j is V[N-j+1] where V is the right-edge word.
Thus every N-j diagonal is constant. When the literal list is
1,0,1,1,2,3,... and the top row is numbered r=1, the normal
length-N row is r=N+3 and the same address is r-j-2.
The exceptional A and B rows and the colorless empty row are
separate seed rows. This is a coordinate shift, not a fourth
color or an assertion that the zero creates a cell.

The exact canonical word has
V_3=CA, V_4=CAB, V_i=V_(i-1)V_(i-2).
It is fixed by C->CA, A->B, B->CA, or by Fibonacci substitution
U->UV,V->U on the macrotiles U=CA and V=B. Write
alpha=phi^(-2)=(3-sqrt(5))/2 and beta=phi^2=3-alpha.
Positions of the k-th occurrences are
  A_k=floor(k beta), C_k=A_k-1, B_k=2 floor(k phi)+k.
Equivalently the color of n is C for least Zeckendorf index 2,
A for least odd index, B for least even index >=4.
Proof and inherited exact Ferrers counts:
../session41_owned_attachments_fibonacci_20261023/COLORED_GRID_AND_PHASE_QUOTIENT.md .
The three stripe frequencies are alpha, alpha, 1-2alpha
in order A,C,B. Fibonacci parity, by contrast, repeats 0,1,1
by the ordinary modulo-two recurrence. In particular all three
seed units are odd but carry different colors.

## Exact local pattern count and balance

For n>=1 let x={n alpha}, delta=1-2alpha. The rotation color
intervals are B:(0,delta), C:(delta,1-alpha), A:(1-alpha,1).
There is no boundary equality at positive n. This follows from
the two cumulative counts:
  # A<=n = floor((n+1)alpha);
  # C<=n = floor((n+2)alpha).
So any two length-t factors have their A counts differing by at
most one, and likewise for C. For B the bound is two and sharp:
positions 4 through 7 contain no B, positions 8 through 11
contain two. The color frequencies therefore do not need to
be inferred by sampling.

Exactly t+2 distinct length-t stripe factors occur for every
t>=1. The preimages of the three cut points under steps 0
through t-1 are precisely {-j alpha : j=0,...,t+1} on the
circle, so they give t+2 phase intervals. The phase set for any
fixed word is connected if nonempty: it is an intersection of
arcs each shorter than 1/2, and on any one such arc all the
others intersect in intervals when the intersection is nonempty.
Thus two separated phase intervals cannot give the same word;
adjacent intervals differ at the crossing cut. Irrational orbit
density realizes every open interval. For each fixed color the
same density of phases holds on either parity progression,
because 2alpha is irrational. The Fibonacci parity cycle is
not the three-color stripe.

## Fixed targets: classifications for three of the pair lanes

The following classifies existence of sums of two positive
addresses with repetitions allowed. Let a_j=A_j, b_j=B_j.
A+A has candidate totals a_m or a_m-1 (m>=1); B+B has b_m or
b_m-2 (m>=1). In each family inspect a unique such candidate,
if any, since the base gaps separate them. The m=1 candidates
are not sums of two positive terms.
For m>=2, the upper value in either family is absent exactly
when m=F_i for odd i>=3, and its lower value is absent exactly
when m=F_i for even i>=4. Indeed in each case the presence of a
carry for a split m=i+j is controlled by comparing {i beta}
to {m beta}; {k phi}={k beta}. One side is missing exactly
at a running minimum and the other at a running maximum.

Here is a direct proof of those records. Use the consecutive
basis (F_s,F_(s+1)), (F_(s-1),F_s) of Z^2 (Cassini).
Their signed errors F_s phi-F_(s+1)=-(-phi)^(-s) and the
previous error have opposite signs. For any 0<m<F_(s+1),
an integer point (m,p) written in this basis cannot have two
positive coefficients (that makes m at least F_s+F_(s-1))
or both nonpositive. In the remaining cases the signed error
has the sign of the positively weighted basis vector and
magnitude at least its error. The unique attainment is that
basis vector. Thus for F_s<=m<F_(s+1) the two one-sided records
are exactly the indicated consecutive vectors; at m=1 both
records are initial. This also identifies the extrema for
{x alpha} with the two signs exchanged.

On the A+A geometric window (target color A or C), the exact
missing totals >=2 are odd-index F_i and even-index F_i-2.
On the B+B geometric window ({N alpha}<2delta), the exact
missing totals >=2 are even-index F_i and odd-index F_i-4.
These expressions incorporate the trivial m=1 candidates
at N=2 and N=3 respectively. The formulas follow by
beta F_i=F_(i+2)-(-phi)^(-i) and
b_(F_i)=F_(i+3)-2*(i even).
A+C and C+C are exact translates of A+A by -1 and -2.

For A+B the phase window is exactly target color A or B.
Its missing targets >=2 within that window are
odd-index F_i-2 and even-index F_i-1. Check N=2,3 directly.
For N>=4, if theta={N alpha}>1-alpha, the B summand can have
any phase in (0,min(delta,theta-(1-alpha))) among the
observed phases 1,...,N-1. Since {3alpha}<delta, absence
means N+1 makes a new low rotation record; phase N itself
is high and cannot obstruct the comparison. If theta<delta,
the permissible phases of the B summand are (theta,delta).
Add 2alpha to that interval; this tests whether phase N+2
is a new high among indices 3,...,N+2. The full high-record
test is equivalent, since index 5 is already available and
higher than indices 1 and 2. The Fibonacci record lemma above
gives the claimed two exceptions. B+C is precisely A+B shifted -1.

Thus all six lanes have explicit existence filters. For example
A+B has no split at 7, B+B none at 21 or 55, while 63 has B+B
splits. These are structural facts about this coloring, not an
analogy that proves any tournament or prime-spectrum gaps.
For the related general literature on Wythoff sumsets see
https://doi.org/10.3934/era.2022121 ; the record proof and this
three-color application above give the criteria used here.

## All six counts via one logarithmic computation

Use ordered counts R_XY(N), with the first summand in X.
For unequal colors this is also the number of unordered
pairs of that color type. Put S(t)=sum_{i=1}^t floor(i alpha).
The earlier floor-sum recurrence is
S(t)=u(t+1)-3u(u+1)/2+S(u), u=floor(t alpha).
It follows by transposing the lattice points below the line
and using ceil(i/alpha)=3i-floor(i alpha). Arguments shrink by
a constant factor. For t>0 use
floor(t alpha)=(3t-isqrt(5t^2)-1)//2, entirely in integer arithmetic.

For R_AA(N), find m= floor((N+2)alpha), the last A occurrence
up to N+1. If m<2 or a_m is neither N nor N+1 the answer is zero.
Otherwise let T=m-1 and U=sum_{i=1}^T a_i
=3T(T+1)/2-S(T)-T. The number of i with sum a_m-1 is
T*a_m-2U (sum the carry indicators); the complementary count
T-(T*a_m-2U) is the number with sum a_m. This is logarithmically
many floor-sum steps, with no scan along the target diagonal.

Put v=R_AA(N), w=R_AA(N+1), z=R_AA(N+2);
a=# A<=N-1 and c=# C<=N-1. Then:
  AA=v, AC=w, CC=z;
  AB=a-v-w, BC=c-w-z;
  BB=N-1-2(a+c)+v+2w+z.
Mixed formulas are just row subtraction from the complement.
For distinct unordered pairs of the same color, first remove
the possible equal pair (N/2,N/2), then divide by two.

The exact selector is usable as a fast necessary prefilter for
shared-port or fixed-target problems and can enumerate allowed
color capacities without enumerating pair cells. It does not
test primality, realizability as a tournament, or a shared
unmarked dictionary. For example exactly two unordered BB
splits of 63 occur: 8+55 and 21+42.

Replay node check.js --check, or node check.js 63 to ask the
fast exact formula for the six counts.
