# The periodic-spine Hamilton transfer for any fixed number of apices

An increasing transitive spine has contact word (P W^t S) to (k) named apices, whose mutual tournament is fixed. Write (p=|W|>0), (r=k+1), and let (H_t) count directed Hamilton paths. For (tge r+1),
[
 H_t=sum_{j=1}^r Q_j(t)(j^p)^t,qquad deg Q_jle r-j.
]
The polynomials are rational; zero polynomials are permitted. This extends the two-apex Jordan bound in [Session 194](https://github.com/eliottcassidy2000/math/blob/188bb29fa08b6dfd51ab94cc8e494d6d56f5e9ec/session194/two-apex/PROOF.md). The tail onset (r+1) is an upper bound, not a sharp claim.

If each apex sees both contact directions somewhere in (W), then (Q_r) is a positive constant. In particular two mixed apices give base (3^p), not a Mersenne progression of any fixed integer exponent stride. More generally an eventual (m(2^{at+b}±1)), with (a>0) integral and (m
e0), is impossible in the fully mixed case unless (r) is a power of two and (a=plog_2 r). This does not exclude one constant apex among two, or rule out rails in the power-of-two case.

## A nonnegative flag

Fix the order of the apices along the path and which of the (r) intervening spine slots are nonempty. Check the arcs across the empty internal slots against the given apex tournament. With (u) nonempty slots, the state is a word in `unseen, active, closed` on (u) coordinates. Scan the spine in its given order. Give the next site to one slot: closed slots refuse it, unseen slots require the incoming contact from their predecessor apex if present; active slots accept it without a start test. Either leave the slot active, or certify this site as its last and close the slot if the outgoing contact to its successor apex (if present) is legal. An unseen slot is allowed to start and close at the same site. Accept only with all slots closed.

This counts each Hamilton path once: its runs on the spine are increasing and uniquely specify the assignment and the closing sites. Conversely each accepted assignment reconstructs the path by reading the slots in apex order. The transfer is componentwise upper triangular in levels (0,1,2). At a state with (j) active slots the diagonal of each individual letter is exactly (j), independent of contacts: there are precisely (j) choices of an already active slot to extend without closing. Hence the tile transfer has diagonal (j^p).

A strict triangular chain can visit at most (u-j+1) states with (j) active slots: their levels have sums (j+2a), where (a) is the number of closed slots, and strict steps increase that sum. In the resolvent expansion, every off-diagonal term follows a strict chain. The pole at (j^p), including zero, has order at most (u-j+1). Thus the zero component vanishes after at most (r+1) copies, and (j>0) contributes a polynomial of degree at most (r-j) times ((j^p)^t). Fixed end words supply boundary vectors only. Sum over all accepted patterns of empty slots and apex orders.

## Positive top coefficient

Fix any apex order and use all (r) slots. In the first (r) copies of (W), choose in successive copies one starting site for each slot, using mixedness for the start contacts. Assign every site before the first selected start to the first slot, instead starting it at the first spine site if necessary; this slot has no predecessor apex. As starts appear, fill unused sites with that first slot. In the last (r) copies, choose a finishing site for every slot except the last, using mixedness again; fill unused sites there (and in (S)) with the last slot, which ends at the last spine site and has no successor apex. The prefix (P) can be placed in the first slot. Every middle site may now be assigned independently to any of the (r) slots. This gives at least (r^{p(t-2r)}) paths for (tge 2r), so the top coefficient cannot vanish. This construction does not need either orientation of an arc between two apices, since a nonempty slot lies between them.

Checks: the nonnegative scan matched a separate subset Hamilton DP on all 256 four-letter words with two apices; the positive-root annihilator held at (t=3) for all 84 period words of lengths one through three with a fixed one-letter prefix and suffix. These replay counts supplement the triangular proof.

Related archive: [endpoint-typed path-cover algebra](https://github.com/eliottcassidy2000/math/blob/a65e152f029df8e27e130df5f88d19cc7e73f83a/session195/pathcover-algebra/PROOF.md), [marked apex cut and charge](https://github.com/eliottcassidy2000/math/blob/a65e152f029df8e27e130df5f88d19cc7e73f83a/05-knowledge/results/hadamard_marked_apex_cut_charge_contact_degree_20261212.md), and [sharp one-apex linear tariff](https://github.com/eliottcassidy2000/math/blob/a65e152f029df8e27e130df5f88d19cc7e73f83a/research/hall-hub-periodic-residual-sharp-boundary-logit.md).
