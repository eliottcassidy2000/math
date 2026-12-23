# All finite Rule210 seeds: stationary sparseness and the unique candidate zero column

Cycle 36/223, 000021 (encryption/random-code method excluded). A stronger theorem from our [sharp moving zero wave](https://github.com/eliottcassidy2000/math/commit/e41119894a55ecf9fb7e8528b1e8a22a65c962e0). This is the genuine deterministic finite-seed automaton, not the stationary random inverse-stack model.

Normalize leftmost initial one to coordinate 0. Every fixed spatial column of Rule210 has only O_seed,column(log T) live times through time T. We can calculate its exact asymptotic bursts from one periodically moving right-rim entry word. At most one column can be eventually identically zero; its candidate position is completely determined by the entry word, and a finite polynomial test decides whether it actually vanishes.

## Right-tail entry register
Use pairs from previous proof: update f(prev,current) on alphabet 0=00,A=10,B=01,C=11. Define tail P_t(r)=pair at index t+r, r>=0. Then P_(t+1)(r)=f(P_t(r),P_t(r+1)). This has finite support in r,t uniformly bounded by the initial rightmost pair index. At fixed current, the maps on predecessor are: identity (current 0), transposition (0 A) (current A or C), double transposition (0 B)(A C) (current B). The generated group is dihedral of order 8: the product of the two involutions has order 4. The tail update is a triangular bijection on a finite state carrier and all periods are powers of two (rightmost fixed, each successive left pair has period multiplying by at most 4). Hence d_j=e_j(j), the first bit of P_j(0), is periodic from j=0 of some dyadic period P. Its generating series over F2 is A(z)/(1+z^P), deg A<P. Cancel the maximal power of 1+z, leaving
 D(z)=B(z)/(1+z)^R,   deg B<R,  B(1)=1, B_0=1.
Here R>=1: d_0=1, so series nonzero and strictly proper. This boundary register retains its entire periodic phase, not just a period length.

## Pascal interior and finite Rule90 transport
In the left-moving zero-wave region put F(j,s)=e_j(j+s), j,s>=0. From the exact odd reset,
 F(j,s)=F(j,s-1)+F(j-1,s) for s>=1,
 F(j,0)=d_j, F(0,s)=1.
Its generating column over j for fixed s is D(z)/(1+z)^s = B(z)/(1+z)^(s+R). Thus
 F(j,s)=Σ_(r=0..R-1) B_r binom(j+s+R-r-1,j-r) mod2.
At fixed physical column x, large t has zero state if t+x odd; otherwise j=(t+x)/2,s=(t-x)/2. Consequently its exact value (once these indices permit) is
 u210(t,x)=XOR_(r:B_r=1) u90_impulse(t+R-r-1, x-R-r+1).
The binomial lower index is exactly the one for that shifted Rule90 impulse; when t+x odd each translated term also has forbidden parity. The finite number of shifted Rule90 columns each have O(log T) live times by the Stern/burst theorem. This proves deterministic zero density for every fixed Rule210 column of every finite seed, not merely under an averaging model.

## Candidate and finite zero test
Put k=R-1 and G_d(z) the finite tail-offset polynomial for the impulse Rule90 column d>=0 from the earlier burst theorem. G_0=0 and for d>0, deg G_d=d-1 with leading coefficient 1: the low signed digits all negative give that last-offset extreme. In sufficiently late shells, u210 at column x has recurring burst polynomial
 Q_x(z)=Σ_(r:B_r=1) z^(k-r) G_|x-k-r|(z).
Here offsets measured backward from the shell's final time; finite time shifts translate offsets, and for sufficiently large shells no bursts cross boundaries. Therefore u210 eventually zero iff Q_x=0, otherwise infinitely many bursts with unbounded intervening zero intervals, hence not eventually periodic.

If x<k, all summands have degree 2k-x-1, with odd number of terms since B(1)=1, so Q_x!=0. If x>k, the r=0 term has degree x-1, strictly above all others since B_0=1. Thus ONLY column x=k can be eventually zero, and Q_k is the deciding finite polynomial. No claim that Q_k always vanishes. Origin shift restores physical coordinates for arbitrary normalized seeds.

Exact replay: all 128 finite nonzero seeds of width <=8 with leftmost bit1, several off-center columns through time90, checked 164,094 stationary sample identities, including 42 seeds with R>1. The finite-state tail, zero-wave and Pascal formulas are all-order proofs.

## Archive joins
- [Random inverse-stack stationary Rule210 observer](https://github.com/eliottcassidy2000/math/commit/61fa208ce45510f9b1abfb54de960a00d1ff5f86): distinguish genuine deterministic finite seed columns from random stationary observer law.
- [Frozen-prefix diagonal Pascal accounting](https://github.com/eliottcassidy2000/math/commit/596e447ec73398e4800d5e0b63226a0c40f2eb5e): the actual two-coordinate row/column transfer carries scale precisely.
- [Mixed-prime permutation-clock Smith probes](https://github.com/eliottcassidy2000/math/commit/1dedbebe14ba47b19a72c830c33f9ae82f522b76): a periodic permutation carrier alone does not determine the interior; its reduced boundary numerator and pole order do.
- Peer affine-flat direction receipts: equivalent local traces need the exact direction/boundary register, here B and R. No Rule30 conclusion; its paired zero-wave invariant already fails.
