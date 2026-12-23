# Exact one-batch common-depth comb capacity, every residue modulus

2026-12-23. Peer calibrated adaptive comb work [5c18484](https://github.com/eliottcassidy2000/math/commit/5c18484a0cba03b2e7b470ea4f70ab937d364fc3) and general irregular-tree noisy compiler [d6ee0b6](https://github.com/eliottcassidy2000/math/commit/d6ee0b6251b8e55deb5ecfbef6c9fcf5ed7271a1) motivate the exact noiseless *one-batch* endpoint. This is not a result about optimal adaptive unknown-offset search.

## Model and result

Spine positions i=0,...,N-1 each have a private pendant path ending in target leaf i at common height H>=N. Query any vertex, obtaining its graph distance to the target modulo m, with either known or common unknown additive offset. N>=2. Put q=m/gcd(m,2). For q=1 all target distances agree mod m after known probe-depth normalization, so no bank works. For q>=2 the exact number of fixed queries needed is

    known offset:   ceil(N/q)
    unknown offset: 1+ceil(N/q).

In particular the fixed bank remains linear in N at any fixed modulus, even though the adaptive calibrated comb has logarithmic cost. The unknown offset costs exactly one extra probe, not merely at most one.

Subtract probe depth and common target height from each observed distance, then divide the resulting even difference by -2 into Z/q. With unknown offset, equality of possible transcripts is precisely equality of normalized LCA vectors up to a common Z/q translation. This holds also for even m: any two matching raw transcripts must have offsets differing by an even residue, and the map from Z/q to even multiples of -2 mod m is bijective.

Any probe at spine attachment i has normal response f(j)=min(i,j) mod q. A probe on its pendant can alter this at only j=i, to the probe's own depth mod q. Call it marked if the exceptional residue actually differs. The depth i+1 probe always gives a nontrivial mark; no deeper pendant assumption is needed.

## Upper construction

Read the terminal spine vertex N-1 in all cases: it returns target residue j mod q. Additionally read the depth-(i+1) pendant vertex for every i=q-1,2q-1,... strictly less than N-1. Count exactly ceil(N/q) probes. Two distinct targets of the same residue are separated as follows. If the residue is q-1, at least the earlier occurrence is marked, so its named query distinguishes it from the other. Otherwise there is a strictly interposed mark of residue q-1, whose normal readings differ. Distinct residues already differ at the terminal probe. For unknown offset add the root, which has normal LCA zero for every target and calibrates the common offset.

## Lower bound by the endpoint quotient of q chains

Let a bank have k probes and p distinct spine attachments (1<=p<=k). First ignore all exceptional values, even if a probe is physically on a pendant. For each formal target residue r in Z/q, allow a normal row vector as j moves continuously past the p attachments, with coordinates already passed equal to their attachment residues, and future coordinates all equal r. Disregard whether a formal residue r occurs in the relevant interval: this only enlarges the available set of rows. At each attachment of residue r nothing changes; at others a group of coordinates changes together. Thus the r-chain has at most p-p_r+1 states, where p_r counts those attachments of residue r. The two endpoints are the constant r vector and the common attachment-residue vector L.

For known offset, the q chains share L, so their union has at most (q-1)p+1 vectors. At most p named exceptional targets can add new vectors. If p<k, the resulting bound qp+1<=qk suffices. If p=k, the last attachment cannot add a new vector: its actual marked response is an ordinary formal chain just before the last attachment, with residue equal to that mark's exceptional value. Thus at most p-1 new vectors, giving N<=qp=qk. This also covers p=k=1.

For unknown offset, identify vectors under simultaneous translation by a constant. All initial chain endpoints coalesce to one class O, and all final endpoints coalesce to L. If O!=L, each chain contains both classes, so the union has at most

    2 + sum_r (p-p_r-1) = (q-1)p-q+2.

If O=L, every attachment residue has the same value s. The s-chain contributes just O. Each other chain has at most p+1 states before quotient but its endpoints agree, hence at most p classes, of which one is O. The identical bound 1+(q-1)(p-1) results.

For p<k, allow every one of the p exceptional targets to add a class; N<=(q-1)p-q+2+p=qp-q+2<=q(k-1), because q>=2. If p=k>=2, there is one probe per attachment, and BOTH extreme attachments contribute no extra class. Last as in the known-offset argument. For the first attachment of residue r with exceptional reading a, take the formal chain of residue 2r-a immediately AFTER this attachment. Its first coordinate is r and every later one is 2r-a. Adding the constant a-r gives the actual target row (a,r,...,r). This is why a left endpoint mark becomes free only after quotienting the unknown offset. The other p-2 exceptional targets contribute at most p-2 classes, hence N<=qp-q=q(k-1). If k=1 every vector is a single coordinate and all possible rows are equivalent, so N>=2 is impossible. This completes the exact proof.

The same counting proof handles multiple distinct probe depths at one attachment; it does not assume one probe per mark before deriving the p<k case. The lower bound even admits arbitrary special residues on pendant probes. The construction needs only one-step marks and ordinary spine queries.

## Verification

Replayed the constructive bank for every q=2..20, N=2..100: 1,881 setups and 3,166,350 distinct target pairs (rows verified unique). Independently brute-forced all smaller fixed subsets of the 2N probe types for q=2, N=2..13, with both possible differences required for each target pair. The exact unknown-offset optima were 2,3,3,4,4,5,5,6,6,7,7,8, matching 1+ceil(N/2). The structural chain bound gives all q, not only these tests.

## Three distant mechanisms, and peer distinction

- [Berggren non-backtracking branch character and pole frame, THM-4808](https://github.com/eliottcassidy2000/math/blob/6659c580149dce33855c832c3628db3b272ba177/01-canon/theorems/THM-4808-berggren-tree-is-non-backtracking-branch-character-pole-frame-every-modulus-obstruction-cusp-pairing.md): a fixed conductor cannot reconstruct the full branch character. Our finite comb identifies precisely how many named depth exceptions are needed after the conductor has compressed every ordinary branch.
- [October session73 same-source modular observations](https://github.com/eliottcassidy2000/math/blob/6659c580149dce33855c832c3628db3b272ba177/05-knowledge/results/session73_paid_root_exception_budgets_20261027/session73-moduli/REPORT.md): separate observations of different sources do not determine their joint cell. Here all rows must come from the same leaf and offset; the joint translation quotient identifies two common endpoints across every residue chain and charges exactly one extra read.
- [Sudoku offset digit-bank mod-nine ghosts](https://github.com/eliottcassidy2000/math/blob/6659c580149dce33855c832c3628db3b272ba177/research/sudoku-offset-digit-banks-and-mod-nine-ghosts.md): a reduced defect exponent is not an integer tag. Our named pendant mark distinguishes same-residue occurrences without pretending the suppressed integer height was recovered from the residue by itself.

The modulus-four noisy complete-tree quartet tariff has a different geometry: these comb leaves have successively nested ancestor levels, and the capacity is controlled by the q endpoint-glued chains, not uniform sibling multiplicities. The irregular-tree DP can test the noisy comb extension; a closed noisy formula remains open here. No statement about Collatz descent or Gilbreath follows.
