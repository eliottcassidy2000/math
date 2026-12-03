# Prescribed lanes for twin-center sums and the three-pair cube

Let K consist of positive centers k with both 6k-1 and 6k+1 prime.
Let C consist of positive centers with 6k-1 prime and 6k+1 an integer
having at most two prime factors, counted with multiplicity.
Use a subscript a for k=a mod 4. A pair (or triple) is compatible
with m iff its lane labels sum to m mod 4. Repetition is allowed.

## Exact replay

Through m=1,666,666 the last missing compatible prime-only pair is
(2,2) at m=30,684. All ten unordered types were enumerated, with
670 failures when counted by (pair,target), versus only eleven
unrestricted target failures. The six C failures (pair; target)
are (00;4),(00;28),(02;2),(03;3),(22;8),(33;2). Thus all compatible
pairs are realized from 29 to the limit. All compatible C triples
are realized for 11<=m<=1,666,667: for m>=33 fix one center among
(4,1,2,3) in its prescribed lane, and use the two-lane census.
Direct enumeration covers the small values, with last failure at
m=10, lanes (2,2,2). See check.js.

## Ternary analytic lift (all sufficiently large compatible targets)

Matomäki–Shao's proof of Theorem 1.2 in
https://arxiv.org/html/1512.03213v2#S5
can be used with the wheel V=4W where W is their squarefree
primorial. Here are the details of the finite-modulus change.

For m and a compatible triple a_i choose b_i mod V so that
b_i=6a_i-1 mod 24, gcd(b_i(b_i+2),V)=1 and sum b_i=6m-3 mod V.
At each prime q>=5 dividing W the allowed set excludes just 0,-2,
so its two-fold sumset is all of F_q, and the required triple
exists. The phases guarantee the 2- and 3-parts; CRT combines them.
Then N=(6m-3-sum b_i)/V is an integer. Use the same three
support windows and the same Bohr-cutoff argument as their Section 5,
now with the forms Vn+b_i and Vn+b_i+2.

To justify the two analytic inputs: Proposition 5.1 already takes
general admissible linear forms. Its singular series is unchanged
from the W-wheel case because V and W have the same prime divisors,
so the same weight normalization and restriction constant apply.
For Theorem 2.6 put b_i=W r_i+b_i' with 0<=r_i<4 and 1<=b_i'<=W.
The substitution n=4u+r_i in the original W formula forces the
specified V progression by the mask 1_(n=r_i mod 4). Every
nonnegative Fourier-complexity weight on u (including the shifted
Bohr cutoff) becomes a nonnegative weight on n by extending its
finite Fourier expansion through (n-r_i)/4 and multiplying by that
four-frequency mask. On the nonselected residues define the product
as zero, so no positivity is needed for the formal extension there.
The Fourier complexity rises by at most a constant factor; the
sum on the selected progression is the original u-sum, and the
error length in the N/w^(1/3) term is at most a constant factor
larger. Intervals [L,2L) become [4L+r_i,8L+r_i), differing from
[4L,8L) in O(1) points, negligible in both sides. One may take
t=0 in Theorem 2.6 after incorporating the desired translation
into the test function; the theorem then applies to the reflected
test function n -> weight(-n). The roughness requirements on the
larger interval still imply the weaker cutoff in Section 5.
Hence the mass and Bohr-density conditions follow as in the proof,
choosing w large in terms of the same bounded complexity. The
transference gives all three lower endpoints in their fixed classes.
This is a fixed-modulus corollary of the cited proof, not a theorem
with a freely growing wheel.

Choosing lower or upper endpoint independently in each of three
pairs gives eight labelled choices on the four consecutive odd
targets 6m-3,6m-1,6m+1,6m+3 with multiplicities 1,3,3,1. The three
complementary pairs among the middle six vertices are precisely
the same incidence pattern as the three opposite edges of K4.
These are choices of representation, so repeated summands can
identify outputs even when the labelled Boolean choices differ.

## Binary analytic lift: separate proof route

The analogous claim (every compatible C pair except a power-saving
set) should follow from Grimmelt–Teravainen,
https://arxiv.org/html/2508.16400v2 , via the following checks.
The finite census and the ternary corollary do not rely on this
binary adaptation.

In Definition 2.4 moving the lane indicator R(p) on a restricted
convolution to R(t-q) in the test weight preserves its pointwise
bound. Take the finite union over t mod 24 and lane choices.
This handles the convolution replacements of Section 8. In the
CRT count of Proposition 6.3 the compatible indicator replaces
X/(6*lcm(d_i))+O(1) by X/(24*lcm(d_i))+O(1). The error power
is unchanged by this fixed loss. For the exceptional character
in Proposition 6.5 use lcm(24,r). The 2- and 3-parts of the
character are constants on the lane, and at an odd prime of the
conductor q>=5 the local model is uniform away from
0,-2,t,t+2. This follows in the divisor expansion because all
four divisors must avoid q on any admitted residue. The odd
part of a primitive quadratic conductor is squarefree, and its
largest prime tends to infinity for a sequence of exceptional
zeros approaching 1. The single means and the mixed means
E(BC), E(ABC) for A=chi(p), B=chi(q), C=chi(q+2) vanish in the
limit: their polynomials at that largest prime are linear,
quadratic with distinct roots, and cubic respectively. Apply the
Weil character sum bound after excluding at most four residues.
For U=E(AB), V'=E(AC), both bounded by one, the lower sign cell
A=B=-1 has fraction (1+U)/4+o(1) when U>=-1/2; otherwise
A=-1,B=C=1 has fraction (1-U-V')/8+o(1). This recovers the
same dichotomy in the main term as Section 8.2. A fully expanded
binary proof must track the same exceptional-zero factor through
the pre-sieve errors and prime-power removal; this note records
the adaptation as a route, not as an independent finished proof.

## The carry between the two groups

Writing k=u+2v mod 4, the two Jacobi sign exponents of the endpoints
are (u xor v,v). When adding two centers, the carry u_1*u_2 flips
both exponents relative to their XOR, exactly when both centers are
odd. The four tournament switches, by contrast, compose by XOR
without this carry. This explains why there are four common labels
but two different group laws.
