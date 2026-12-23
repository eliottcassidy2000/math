# Noisy comb density: D=1 versus D>=2, exact leading discontinuity

2026-12-23. Extends [fixed spine and unrestricted noiseless comb](https://github.com/eliottcassidy2000/math/commit/a5395bd309d21f807ebf95da2c2f087493bce7af) using the peer [even-distance parity tariff](https://app.slack.com/archives/C0CR5PHT4LR/p1798037106405149) and [irregular weighted noisy compiler](https://github.com/eliottcassidy2000/math/commit/d6ee0b6251b8e55deb5ecfbef6c9fcf5ed7271a1). For fixed effective modulus q>=2 and required distance D=2e+s+1, allowing arbitrary repeated spine/pendant probes on an N-leaf equal-depth comb with H>=N, the exact leading read density (known OR unknown common offset) is

    lim_(N->infinity) optimal/N =
      1/q          D=1,
      D/(q+1)      D>=2.

The D=1 line was proved in the previous note. The novel second line costs fewer than D independent noiseless banks, even though it guarantees larger Hamming distance. All estimates here have an O_q,D(1) additive error. In fact for D>=2 and N>=2
    D floor(N/(q+1)) <= optimal <= D floor(N/(q+1)) + 3D,
and the upper additive constant reduces by D for a known offset.

## Lower bound for unrestricted arbitrary probes

For two targets i,i+q of same residue, a probe anywhere whose spine index lies strictly outside [i,i+q] gives the same normalized difference at equal offset: at index t the projection is min(i,t) and min(i+q,t), unless the probe is on a pendant of one of the targets, which cannot occur outside this interval. Therefore at least D reads must have spine index in [i,i+q]. This conclusion needs no constraint on the depths or weights within that interval.

Take floor(N/(q+1)) consecutive disjoint intervals of q+1 integer indices, each testing its two endpoint targets. Their requirements add, proving the lower bound. It holds even when offset known and all possible probes allowed.

## Upper bound by a nonuniform periodic packet

Pick ANY integer vector a_0,...,a_q>=0 with sum D and maximum a<=floor(D/2). Such a vector exists for every D>=2,q>=2: distribute D as evenly as possible, since ceil(D/(q+1))<=floor(D/2). At index t put a_(t mod(q+1)) copies of the one-edge-down pendant query. This is a fixed periodic packet, not a real weighted relaxation. Add D reads of the final spine word, and D of the first spine word if offset unknown, for the same endpoint calibration argument as the previous theorem.

Let targets i<j differ by a multiple of q, j-i=l q with l>=1. For the only dangerous offset shift, zero modulo q, the pendant queries at positions i and j always distinguish (their exceptional depth-one LCA changes that target's normalized reading by one); every interior position t not congruent to i modulo q also distinguishes. Thus among the l q+1 positions [i,j], precisely the l-1 inner points i+q,...,i+(l-1)q must be excluded.

Enlarge this interval on its right to length l(q+1), conceptually continuing the periodic bank beyond the actual comb if needed. The enlarged interval has weight exactly lD because it is l complete periods. We remove l-1 positions at the right to get [i,j], and exclude its l-1 inner same-residue positions. Each removed position has weight <=a. Consequently the number of distinguishing physical reads inside the actual interval is at least

    lD - 2(l-1)a >= D.

The conceptual extension contributes no actual queries; it is only a counting device to bound the weight of the retained interval. This argument treats ALL multiples l, not just the nearest alias pairs. Nonalias target pairs are distinguished by final-spine reads at known offset, and by first or final reads at any unknown offset. For alias pairs with nonzero offset, endpoint queries distinguish; in even m an offset difference outside the subgroup of even residues rejects all probes. Hence the bank achieves distance D universally. Its periodic part costs at most D floor(N/(q+1))+D, giving the displayed upper bounds including endpoint reads.

For q=3, D=2 use periodic packet (1,1,0,0) (density 1/2 rather than 2/3); D=3 use (1,1,1,0) (density 3/4 rather than 1); D=4 all ones (density1 rather than 4/3). For q=2 (mod4) D=2 use (1,1,0), density2/3. The phenomenon is not a parity of D alone: every integer D>=2 has a suitable bounded peak.

For D=1 such a packet has a=1>D/2. The failure is genuine, not a proof artifact: the previous result rules out two q+1 probe-index gaps separated only by q gaps, forcing average gap <=q+o(1), and achieves that by periodic residue-class probes. Thus an additional erasure can increase the required distance from 1 to 2 while enabling more efficient per-unit redundancy.

This is an exact leading fixed-budget result, not the exact finite additive endpoint correction. Weighted irregular trees, adaptive query schedules and actual Collatz inference are separate models.

## Archive routes

* [One-error quadratic Gilbreath probe budget](https://github.com/eliottcassidy2000/math/blob/6659c580149dce33855c832c3628db3b272ba177/research/gilbreath_quadratic_apex_one_error_exact_probe_budget_20261214.md): repetition versus geometrically distinct named read locations is the relevant distinction here too.
* [Affine syndrome seam stopping](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-syndrome-seam-stopping.md): the exact two losses per extra period are a modular alias and a physical endpoint slit; the peak constraint controls both simultaneously.
* [Clock seam slit versus split erasure](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/clock-seam-slit-versus-split-erasure.md): the error/erasure budget translates to a distance threshold, and sharing a periodic packet changes its density rather than uniformly duplicating probes.
* [Guarded Zeckendorf seam](https://github.com/eliottcassidy2000/math/blob/999bdb2143261fe24be08d259e186205524ac282/05-knowledge/results/curried_euler_zeckendorf_seam_20261209.md): the noiseless gap carry correction disappears once two distinct losses can be balanced by the peak bound.

No assertion about solving a global conjecture follows.
