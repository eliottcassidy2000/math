# Prime-pruned positive and negative Collatz graphs

Use the full step F_e(n)=n/2 for even n, 3n+e for odd n, n>0,
e=+1 or -1. The negative graph is obtained by negating magnitudes on
the e=-1 sheet. Delete the outgoing arc iff 4n+e is prime. This rule
matches all the specified surviving arcs. The two odd moduli exposed
at address n are 4n-1 and 4n+1; this is the previous multiplication-table
seam convention with the canonical odd lifts 2n-1 (plus seam) and
2n+1 (minus seam), respectively. Do not confuse the seam sign with
the name of the integer trajectory whose edge is deleted.

## Paired cuts and protected parents

Both arcs are cut iff (4n-1,4n+1) is a true twin pair. Apart from n=1,
this requires n=0 mod 3, and the twin-center index k defined by
6k=4n is even. Thus only lanes 0 and 2 from the mod-24 classification
appear in synchronized cuts. In the remaining rows one side is
always protected: plus at n=2 mod 3, minus at n=1 mod 3 for n>1.
A root (a vertex without an outgoing edge in the infinite pruned
graph) occurs at each prime in the corresponding class 1 or 3 mod 4,
so its prefix count is asymptotic to 2X/log X per sheet. A weak
component containing a root contains exactly one root: two different
terminal vertices on a joining undirected path would force a vertex
on the path to have two outgoing arcs. The rooted components are
trees, not necessarily finite.

At target v, the even predecessor 2v is cut iff 8v+e is prime.
An odd predecessor j=(v-e)/3 exists exactly at v=4 mod 6 on the
plus side, v=2 mod 6 on the minus side (v>0). There v=e mod 3,
so 8v+e is a multiple of 3 greater than 3. Thus a branch location
always keeps its even predecessor. Exactly:
- indegree 0 iff 8v+e is prime;
- indegree 2 iff v is in the branch class and (4v-e)/3 is composite;
- all other targets have indegree 1.
For the full graph restricted by target v<=X (parents need not be
inside the range), let B_e(X) count v<=X in the relevant branch
class. The numbers of leaves and splits are respectively
pi(8 floor(X)+e;8,e) and
B_e(X)-pi((4 floor(X)-e)/3;8,4+e).
The latter formula starts with odd predecessor j=1 and prime
arguments 5 or 3; no lower-endpoint correction is needed.
PNT in fixed residue classes gives (2+o(1))X/log X leaves, and
X/6-(1/3+o(1))X/log X splits.

If v=3u+e is produced by an odd source u, let h=v_2(v). The
subsequent halving sources are v/2^j, 0<=j<h. Every odd j is
protected: v/2^j=(-1)^j e mod 3, hence 4(v/2^j)+e is a
multiple of 3 greater than 3. This cuts roughly half the tests
out of every odd-to-odd segment, not merely the test at v/2.

## Paired powers-of-two spine

At n=2^j the two tests are 2^(j+2)+1 and 2^(j+2)-1. The former
can be prime only when j+2 is a power of two, and the latter
only when j+2 is prime, by elementary factorizations. Thus after
j=0 the two spines are never simultaneously cut. Every even
exponent not a power of two is protected on both sheets.
An additional Fermat prime or Mersenne prime corresponds exactly
to another missing edge on its respective spine, not to an entire
new Collatz cycle.

## A logarithmic simultaneous survival estimate

Let S_e denote the shortcut map that bundles an odd step with
the first halving. For fixed H and X/2^H>=4, the number of starts
n<=X for which at least one of the two unpruned trajectories
would hit a deleted arc in its first H shortcut blocks is
O(H*X/log(X/2^H)+2^H), with an absolute implied constant.
In particular for H=o(log X), density tends to one for surviving
all H blocks on both sheets (a block contains one or two full steps).
No stochastic independence is assumed.

Proof. At block j, partition n by its class mod 2^(j+1).
In a class the first j branch bits and the current parity are
fixed. This follows by induction since shifting input by
2^(j+1) shifts S_e^j(n) by 2*3^a, where a is the count of odd
branches among the first j. A candidate cut is at the source y
of the block (primality of 4y+e), or, if the block is odd, at the
intermediate even source 3y+e (primality of 12y+5e).
Thus values to test form arithmetic progressions with differences
q=8*3^a or 24*3^a and length at most ceil(X/2^(j+1)).
In a reduced residue class, the interval Brun-Titchmarsh bound
gives O((X/2^(j+1))/log(X/2^(j+1))) primes, since q/phi(q)<=3.
In a nonreduced class at most one value is prime. Sum over all
classes, the two tests, both signs, and j<H, using the geometric
sum for the exceptional single-prime terms.
Source: Montgomery and Vaughan, https://doi.org/10.1112/S0025579300004708 .

A constructive counterpart: any compatible finite prefix of parity
bits on either or both sheets can be made to survive at infinitely
many integer starts. After fixing a dyadic class for the chosen
prefixes, every tested value is a linear function of the progression
parameter with nonzero coefficient of the form +/-2^u 3^v up to
irrelevant constants. Assign a different prime above 3 to each
test and use CRT to make each tested value divisible by its chosen
prime. For sufficiently large parameter every tested value exceeds
its assigned prime. This proves arbitrariness of finite protected
patterns, not existence of an orbit that avoids every cut forever.

## Reproducible prefix

For n<=1,000,000 counts of cut patterns are 730,324 neither,
128,033 plus only, 128,174 minus only, 13,469 both. The induced
prefix on 1..1,000,000 (no outside edges) has 570,338 plus and
570,206 minus arcs, and no directed cycle on either side. Thus
the induced forests have 429,662 and 429,794 components.
The four familiar cycles lose respectively 2 of 3 arcs on the
plus sheet, and 2 of 2, 2 of 5, and 8 of 18 on the minus sheet
(based at magnitudes 1, 5, 17 there). This exact search does
not rule out undiscovered cycles or prove eventual pruning.
