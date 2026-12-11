# An activated sieve with opposite Haar-typical and Baire-typical behavior

[Parmenides' common-shift argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796967008226449) shows that for any fixed congruence system, almost every common profinite shift gives natural density. This does not extend from measure to category. For every ε>0 there is one system of distinct moduli, one residue per modulus, and a number 0<h<ε such that:

* The activated **hit** frequency has liminf h for **every** common profinite shift.
* For Haar-almost every shift, the hit frequency converges to h.
* For a residual, Haar-null set of shifts, the hit frequency has full limit set [h,1].

Equivalently the avoidance frequency has limit set [0,1−h] on the residual set, but converges to 1−h almost everywhere. One can require any prescribed countable set of shifts to belong to the exceptional set in the third item. This concerns **natural** density only. [Erdős #25](https://www.erdosproblems.com/forum/thread/25) asks whether logarithmic density exists and is not contradicted by this construction.

## Cheap finite packets from the multiplication-table estimate

A finite packet of all modulus values b<q≤2^k b, centered at a common profinite point, has Haar mass tending to zero as b→∞ for each fixed k. By translation invariance center does not matter. Split the interval into k dyadic intervals. For each, the Haar mass of the union of unshifted multiples is its density (the packet is finite periodic). Letting x→∞ in [Ford's dyadic divisor estimate, (1.1)](https://www.ford126.web.illinois.edu/wwwpapers/hxy2y_2012.pdf) shows that the density of multiples of any number in (y,2y] is O((log y)^(-δ)(log log y)^(-3/2)) with δ>0. The finite sum tends to zero. Thus absolute counting and normalized Haar mass see different geometries: near activation the whole packet can hit, though its typical density is arbitrarily small.

## Schedule the packets across profinite neighborhoods

Enumerate the countable collection of tasks (C,k) with C a nonempty basic congruence cylinder in the profinite integers and k a positive integer, with arbitrarily late tasks of arbitrarily large k in every C. Include tasks with center at each of the prescribed exceptional shifts for arbitrarily large k and at arbitrarily late times. At stage j choose a center α_j in C (or the specified shift), and let Q_j be all b_j<q≤2^k b_j. Choose b_j larger than the preceding waiting interval, and so large that the Haar mass of the packet is less than ε·2^(-j-1). For each q in that packet put the base residue a_q=−α_j mod q. This is one singleton rule for each distinct q. The base unactivated union U has Haar mass h at most the sum of packet masses; it is positive since a packet is nonempty.

Let X_j=2^k b_j. If a common shift α agrees with α_j modulo the least common multiple of the packet moduli, then every integer n in (b_j,X_j] is an activated hit: its own modulus q=n is in the packet and its shifted residue is zero. The matching shifts form a nonempty clopen cylinder around α_j. The union of such cylinders over j≥m and k≥m is open dense for every m: in any basic cylinder choose a stage with a center in it and, if necessary, refine by its modulus too. The Baire intersection is residual, and its limsup hit frequency is 1. The same holds at each prescribed shift by the tasks centered there.

## Synchronize the lower subsequence for all shifts

After setting packet j, take Y_j to be a multiple of the least common multiple of **all** moduli through this packet, with Y_j>j X_j. Start the next packet strictly after Y_j. At cutoff Y_j no later rules are active. The unactivated union of the first j packets has exactly h_j Y_j hits in this prefix for every common shift, since the prefix consists of full periods. Activation changes at most X_j of those positions. So the activated proportion at Y_j differs from h_j by at most X_j/Y_j, uniformly over shifts, and h_j increases to h. Conversely every finite packet union is fully activated past its largest modulus, giving the lower bound h_j for each shift's liminf. This proves liminf=h everywhere.

For Haar-almost every shift, apply Birkhoff to membership in U along translation by 1 (ergodic by its full cycles on all finite quotients). This bounds the activated limsup by h, proving the almost-everywhere claim. The Baire set must therefore have Haar measure zero. Finally successive prefix proportions differ by at most 1/(N+1), so when liminf=h and limsup=1 all intermediate values are also subsequential limits.

The purpose of the synchronized waiting intervals is to distinguish the two opposite reads on the *same* arithmetic configuration, rather than comparing two choices of residues or treating an activation cutoff as Haar truncation.
