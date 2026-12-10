# A Legendre-phase query gap at a single occupied p-adic address

**PROVED**, in the independent scalar model with exact complex Fourier
queries. This concerns variable odd prime p, not the fixed-prime
constants in the occupied-trie magnitude decoder. It separates a phase
that measures a digit from a magnitude that can only test equality.

Let p be odd, Q=p^J and S_i=X_i²+Y_iZ_i for independent Haar inputs
in Z_p. There are N>=1 copies, all assigned the same unknown weight
u mod Q. Observe the joint law of U=sum S_i, W=uU through adaptive
queries of its Fourier coefficients. Assume N is known (or read it
from one nonzero coefficient of U). Then:

- At J=1, odd N costs Theta(log p) queries in the worst case, even
  with arbitrary (adaptive) joint-frequency choices. A deterministic
  nonadaptive shift set of this size suffices.
- At all J, even N has exact worst-case deterministic cost (p-1)J.
- At all J, odd N is decoded in O(J log p) queries by lifting digits.
  No all-depth sharp lower bound for odd N is claimed.

## 1. The phase reads one quadratic character

At modulus p, averaging the YZ phase forces Y=0 and gives 1/p
times the normalized quadratic Gauss sum. With χ the quadratic
character and χ(0)=0, the number of roots of x²=y equals 1+χ(y).
For nonzero frequency r this gives the scalar factor
φ_p(r)=Cχ(r), where C=φ_p(1), |C|=p^(-3/2). For the magnitude,
squaring the quadratic sum and differencing two arguments kills
every shift except zero, because 2r is invertible.
The joint shift at (a,b)=(1,-z) is φ_p(u-z)^N:
it is 1 when u=z, and otherwise C^N χ(u-z)^N.
When N is odd the three symbols recover χ(u-z); when N is even
the two nonzero-character outcomes coincide.

For v≠w the correlation over shifts satisfies
```text
sum_z χ(v-z) χ(w-z) = -1.
```
To see this, ignore z=w (zero term): the ratio (v-z)/(w-z)
runs over F_p excluding 1, and χ(w-z)²=1. Thus exactly
(p-3)/2 of the p shifts give the same symbol to v and w:
the two zeros at different shifts themselves disagree, and the
correlation computes agreement on the remaining p-2 shifts.

Given unresolved candidate pairs, average over shifts: some shift
keeps fewer than half the pairs indistinguishable (or no pairs at all
for p=3). Choose a best shift greedily until no candidate pair
remains. The selection depends only on p, not on the oracle outcomes.
At J=1 any joint probe with a≠0 is just a shifted test with a known
quadratic-sign multiplier. One probe has at most three answers;
therefore an adaptive decision tree with depth k distinguishes at
most 3^k candidates. These upper and lower bounds establish the
single-digit odd-N order. For deeper lifts, after prefix u_0 mod p^j
is known, take shifts u_0+p^j z at modulus p^(j+1). The argument is
p^j times the unknown next digit minus z; the effective conductor
is p or 1. The same finite-field code therefore works at every digit.

## 2. Why even multiplicity reduces to searching a p-ary prefix

At conductor p^h, the YZ contribution is p^(-h). For odd p and
unit r the normalized quadratic sum G_h(r) satisfies
G_h(r)=p^(-1)G_(h-2)(r) for h>=2, with G_0=1. Split x modulo p^h
as x_0+p^(h-1)z; the z-sum forces p|x_0, and the remaining quadratic
sum is the one at depth h-2. Thus even h has no r dependence;
odd h has only χ(r) times the common Gauss phase. When N is even,
all r dependence disappears. The magnitudes p^(-3hN/2) distinguish
each conductor (including the conductor-one value 1).

For arbitrary (a,b), if a=0 or v_p(b)<v_p(a), the probe gives
no information on u. Otherwise divide by the common power of p
in a and b; inversion of the reduced a shows that the only datum
is the length of the common low-digit prefix of u and one proposed
address, possibly truncated. The digit search querying p-1
children per known prefix attains (p-1)J.

For the lower bound use an adversary. Maintain a fixed prefix and
all completions with the next digit in a set A of candidates, initially
all p. A query that stops within the fixed prefix or disagrees with it
gives no information. A query to an already excluded next digit likewise
gives no information. For a proposed digit in A while |A|>=2,
answer that the prefix ends immediately before that digit, removing
exactly one possibility and leaving every deeper continuation of
the other digits. Once A is a singleton, fix that digit, open the
next level, and reset A to all p digits. This forces p-1 eliminations
at each of J depths before a unique residue is possible.

Exact checks of the correlation for every nonzero shift and greedy
pair separation used p=3,5,7,11,31,101,251. The respective greedy
shift counts were 1,2,3,3,5,9,11. Those finite counts are not claimed
optimal. The proof is the character-correlation and prefix adversary.

The question for multiple occupied addresses is different: a phase is
a product of several quadratic signs, and even multiplicities drop
out of it. A viable extension needs to keep that parity sidecar
coupled to the magnitude-based child counts, rather than assuming
independent character tests across branches.
