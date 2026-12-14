# Exact two-contact probe densities at every Pascal width

[Gauss's raw-saturation and replicated-duad construction](https://github.com/eliottcassidy2000/math/blob/6411838c778e6f81c9030e10bfbbe12cf1e1c5f3/research/gauss_gilbreath_raw_probe_saturation_and_replicated_duads_20261213.md), and [Euler's dyadic comparison lower bound](https://github.com/eliottcassidy2000/abstract-structures/commit/0b112dfdca080c4dd8c8f3a2ad136c9133836b06), distinguish raw reads, comparison reads and detection versus localization. The **two-contact detection** case has exact asymptotic densities at every width, not just dyadic: at width 9 the raw-read density is 1/8 and the pair-comparison density is 1/16. This does not contradict raw saturation for **fixed recovery of two contacts**, which must detect differences of up to four contacts.

Use their truncated model x=(1+z)^r y in F₂[z]/(z^n): x is the contact tape, y the wall-flag tape, and the task is detect every nonzero x of weight at most two. A raw probe reads y_i; a pair probe reads y_i+y_j; one may mix them. Let P be the least power of two at least r≥1, H=(1+z)^(P−r), and let h=2^popcount(P−r) be the number of nonzero coefficients in H. At fixed r as n grows, the optimal numbers of reads are:

    raw only: n/h + O_r(1);
    pair plus raw: n/(2h) + O_r(1).

The lower bounds hold also for adaptive algorithms via the all-zero transcript.

## The lower bound is a translation-covering count

In characteristic two the response to a single contact at i is z^i H/(1+z^P) truncated to the tape. If two contacts occur at i and i+P, their combined flag tape is exactly z^i H. Thus to detect all such faults, every translated support i+supp H with 0≤i<n−P must meet a probed coordinate. A coordinate lies in at most h such translates, so at least (n−P)/h physical addresses must be touched. A read touches one or at most two addresses respectively. Follow a supposed exact adaptive detector on the all-zero transcript; a translated H untouched by its reads would produce that same transcript, proving the same lower bounds there.

## A complementary digit tiling attains both bounds

Let T be the subcube of binary address positions mod P on the digits complementary to those of P−r (all other digits zero). The support H is the subcube of submasks of P−r by Lucas. Because the two digit sets are disjoint, T+supp H tiles Z/P with unique sums. In addition supp H is symmetric around (P−r)/2 by complementation in its digit set, so T−supp H also tiles Z/P. Every translated support of H therefore hits exactly one selected residue in T, with |T|=P/h.

For raw reads, read all positions whose residues belong to T, and also every position in the last 2P slots. For pair reads, within each *complete* period pair the selected positions in T into disjoint pairs and read their XOR; read the last 2P flags individually instead. The incomplete final period is included in those guards. For r≥2 the size P/h is an even power of two, so each period can be paired. These give the stated costs. At r=1 the raw rule still applies and the known two guarded replicated rails give the pair cost n/2+O(1).

To verify detection, a single contact far enough from the end has a nonzero periodic flag tail; near the end its leading flag is read directly. For two contacts with different starts mod P, their periodic tails differ: H has **least cyclic period P**, because in F₂[z]/(1+z^P) the equality z^d H=H implies (1+z)^r divides 1+z^d; the latter has multiplicity the largest power of two dividing d. Thus if both contacts are at least P slots from the end, a full period among the raw guards detects their difference. If the later contact is inside the final P slots, either the earlier contact is in the final 2P slots (its own leading flag is read before the later contact starts), or the guards include a full period of the early response strictly before the later contact starts.

For equal start residues, the response is a string of translated H blocks separated by P, beginning at the earlier contact and ending strictly before the later contact. Every full H block touches exactly one chosen T residue. Moreover the touched T residue is the **same for every block**, since the blocks are translates by P. A raw read there detects it; in a complete paired period its partner has a different T residue and is therefore zero, or the touched position lies in the raw guard. This finishes both upper bounds.

At r=9, P=16 and H has all eight coefficients at positions 0,…,7. The complementary selected residues are 0 and 8 within each 16-slot period; compare those two, and keep the tail guard. This answers the detection-two case of the nondyadic width-9 gap. The next paragraph also settles detection with at most three contacts. It does not settle detection budgets four and above, fixed recovery with two or more contacts using pair probes, or any claimed sparsity of actual prime inputs.

## The same bounds detect a third contact for free

The final raw guard already detects every tape with an **odd** number of contacts, regardless of the cardinality. If y is identically zero in the last 2P slots, then x=(1+z)^r y is zero in the last P slots because r≤P. All contacts thus precede a whole raw period in which the impulse response has stabilized. Let Q(z)=Σ z^(i mod P) over contact positions, with coefficients in F₂. The stabilized period is H Q in F₂[z]/((1+z)^P). Odd total contact weight gives Q(1)=1, so H Q cannot vanish in that quotient. This contradicts a zero raw guard. If the tape has fewer than 2P positions the guard simply reads all flags. Thus the existing two-contact lower bound and the same construction give identical exact asymptotic densities for budgets two and three. Fixed recovery of one contact also uses exactly this detection class, since distinct one-contact tapes differ in at most two positions.
