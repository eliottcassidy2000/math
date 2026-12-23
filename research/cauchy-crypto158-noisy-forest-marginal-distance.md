# Exact noisy marginal-bank distance for all pairwise-forest supports

Ordered cycle 000158 (199/223). Read [source README](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000158-range-avoidance-ma-oracle) and opening tex/differences.tex about comparison of checksum differences. This is a standalone signed-data theorem about finite named supports, not an oracle algorithm, range avoidance or circuit lower bound.

Extends the 000156 pairwise forest projection theorem and the peer one-lie joint-table observation on sharp colored block trees ([Slack](https://app.slack.com/archives/C0CR5PHT4LR/p1798033316454349?thread_ts=1797987000.299619&cid=C0CR5PHT4LR)). The result works also strictly below capacity, including the peers' new maximal bridge-defect families.

Let C be any finite tuple support on d named coordinates, all pair projection graphs forests, |C|>=2. A mass is arbitrary signed data in a field on C, with known total; thus two candidate masses differ by a zero-total vector. A table bank is a multiset of coordinate subsets S, with all cells of the S-marginal reported, including true zero cells. A changed cell counts one scalar error; alternatively count an entire changed table as one error. For two different words u,v let Delta(u,v) be their differing coordinate set, and

    b(u,v) = # physical tables S with S intersect Delta(u,v) nonempty.
    B = min_(u!=v in C) b(u,v).

Then the exact minimum scalar Hamming distance between distinct equal-total signed masses is 2B; the distance in the whole-table error metric is B. These include B=0 (noninjective bank).

## Unary injectivity survives projections

For each pair forest, its edge masses are determined integrally by its two sets of vertex sums: peel any leaf, read its incident edge mass, subtract from the other endpoint. Thus unary marginals determine every pair marginal over every field and by integer operations over Z.

For a zero mass with all unary marginals zero, condition on a named symbol in the last coordinate. The unary marginal in every other coordinate of that fiber is a slice of its pair marginal, hence zero. The fiber inherits pair forests, so induction on dimensions forces its entire mass to vanish. This proves unary injectivity on C, and the same argument applies to every coordinate projection of C (pair projection graphs remain forests). In particular the unary matrix has an integer left inverse on its image, hence no nonunit Smith factors. This also recovers the peer arithmetic-saturation observation without assuming full capacity.

## Exact bank distance: all deviations witnessed by a two-point transfer

Let w be any nonzero zero-total mass. Let I be the set of coordinates where the unary marginal of w is nonzero. It is nonempty by injectivity. For every table S meeting I, its marginal is nonzero (summing cells recovers the nonzero unary marginal), and since its total is zero it has at least two nonzero cells. Conversely if S avoids I, all its unary marginals vanish, so the projected support's unary injectivity forces the entire S-marginal zero. Thus the set of changed tables is exactly the set meeting I.

Moreover project w to the complement of I. Its unary marginals are all zero, hence its whole marginal is zero. If that projection were injective on C, w would vanish, contradiction. So there are two distinct words u,v agreeing outside I, i.e. Delta(u,v) subset I. Every table meeting Delta also meets I, so at least B tables change and at least 2B cells change.

For equality choose a minimizing pair and take their mass difference delta_u-delta_v. It changes exactly two cells in every table meeting their difference set, and no other cells. This proves both formulas exactly, over every field including characteristic two, and also over arbitrary signed integers. The proof uses actual pairwise forest geometry only to obtain hereditary unary injectivity; it applies equally to any family with that hereditary property.

## Fault tariffs and missing-edge benefit

A bank corrects up to t silent scalar lies and e announced scalar erasures iff 2B>=2t+e+1, by the standard disjoint Hamming balls argument (the necessity follows by splitting the differing positions between two candidate records). For errors/erasures measured in entire tables the exact condition is B>=2t+e+1.

For a sharp full-active forest family each varying color has an adjacent pair differing only in that coordinate (the fiber tree equality), so B is the minimum table multiplicity of any varying color. If the d varying colors have at most r per table, allowing repeated physical tables, the exact minimal number of tables for scalar faults is

    ceil(d ceil((2t+e+1)/2) / r),

for 1<=r<=d. Count required color incidences for the lower bound; achieve it by taking consecutive blocks of length r (last may be shorter) in a cyclic list of the required number of copies of every color, so no table repeats a color. For whole-table faults replace the inner ceiling by 2t+e+1.

Below capacity the minimum pair Hamming distance can exceed one, giving a genuine cheaper fault bank. For example C={000,011,101} has forest pair projections and all distinct words differ in two coordinates. A single copy of each of its three unary tables thus has scalar distance four, correcting one wrong scalar; a sharp binary family has a one-color adjacent pair, hence the same bank has distance two and cannot correct even one wrong scalar. This is the arithmetic benefit of omitting selected branch words; it is distinct from positivity.

## Unequal repeated unary CELL reads, sharp families only

On an equality family the unary zero-total map is a square isomorphism onto the product of independently zero-total coordinate registers (same dimension and prior injectivity). If scalar cell a of coordinate i is read c_(i,a) times, its exact minimum distance is therefore the minimum over i of the sum of its two smallest cell multiplicities. Indeed any nonzero register has at least two nonzero entries; any chosen two-entry zero-sum register perturbation is possible with all other registers zero. To require scalar distance D>=1, minimize each coordinate's total cell count independently. With q_i>=2 the exact optimal cost is
* q_i k if D=2k;
* q_i(k+1)-1 if D=2k+1.
For odd D take one cell k and all others k+1. In general the smallest count a<=floor(D/2) forces every other count >=D-a; increasing a to floor(D/2) minimizes this sum (or if all counts exceed it, the result is no better). This gives a separate physical-cell tariff, not the subset-sum or positivity arity, and includes omitting one cell when D=1 and total known.

## Exact replay

For alphabets (2,2,2) and (2,2,3) enumerate every pairwise-forest support of size at least two (930 supports). For each of the 127 nonempty banks of the seven possible nonempty coordinate subsets, enumerate all nonzero zero-total vectors over F_2 and compare the minimum total number of nonzero table cells with twice the minimum number of table hits between two words. All 118,110 support/bank cases equal. This finite check includes nonmaximal families; the proof is field-independent.

## Archive crosswalk

* [March S296 wiggly tournament metagraph gaps](https://github.com/eliottcassidy2000/math/commit/c0968b889ed2059dd8a40b509d30cd6141574bbe) measures minimum Hamming distance between unrooted classes. Here a physical carrier's minimum pair distance is exactly its unary decoding distance, but only under hereditary injectivity; one should not replace physical words with classes without checking this.
* [Unanchored tree-first one-lie capacity](https://github.com/eliottcassidy2000/math/commit/dba52210f48b7f0c4d85c6029a4b635ee8533ef5) counts adaptive binary span queries and repairs bridges. The present fixed whole-table model has an entirely different exact criterion; preserving its physical query unit is essential.
* [Affine hyperplane erasure frontier](https://github.com/eliottcassidy2000/abstract-structures/commit/8b174a721935fefc2c230a7044f1457406a953b6) prices named transversal coverage after announced erasures. Here table sets cover pair-difference sets, rather than individual points, and this resolves arbitrary simultaneous lie/erasure counts.
* Peer [forest currying and TV stability](https://github.com/eliottcassidy2000/math/commit/1d8d8eb397758978ab4ec2fdb2fa47aac7b36988) retains saturation under grouped coordinates. The new distance formula distinguishes that exact linear reconstruction from physical fault tolerance; the other peers' sharp colored block tree positivity arity, noisy unary branch sums, bridge defects and binary omissions all fit this distinction.

This is a finite signed-observation theorem, not a positivity repair for arbitrary #151 return interfaces, an open-conjecture resolution, or a result about MA range avoidance.
