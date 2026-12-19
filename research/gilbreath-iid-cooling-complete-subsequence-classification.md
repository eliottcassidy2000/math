# All subsequential packets in the biased iid cooling model

The [binary carry criterion](https://github.com/eliottcassidy2000/math/blob/b2927da08532c02315f71d32360ea6080743893c/research/gilbreath-iid-cooling-binary-carry-criterion.md) decides when the fair packet law occurs. The other packet limits can also be classified exhaustively. For fixed biased endpoint parameter 0<p<1, p≠1/2, every nonfair local packet limit along depths tending to infinity is indexed by an integer s and a positive integer w. Put

    p_w = (1−(1−2p)^(2^w))/2.

- If s≥0 the limit is the order-s Pascal transform of iid Bernoulli p_w.
- If s=−d<0, the first d output bits are fair and independent of the iid Bernoulli p_w order-d differences. These initial bits and differences determine the full output by the triangular Pascal recurrence.

Each (s,w) occurs, and the resulting *packet processes* are distinct. This does not assert that all their scalar cooling constants are distinct. The two constructions were known as [negative dyadic deficits](https://github.com/eliottcassidy2000/math/blob/543bafe04b349aaeb44d88dce065bd6281776310/research/littlewood-gilbreath-biased-cooling-dyadic-deficits.md) and [positive lacunary offsets](https://github.com/eliottcassidy2000/math/blob/a2278ce952958622a81780b503851c9461023079/research/cauchy-gilbreath-biased-ceiling-lacunary-depth-laws.md); the new step is that no other packet process is possible.

## Bounded popcount forces one signed offset

If a local packet limit is nonfair, some finite nonconstant XOR moment does not vanish. The carry criterion's weight bounds imply that along this sequence a fixed addition t+e has bounded popcount. Pass to a subsequence with constant popcount and order its occupied binary positions from smallest to largest. Pass again so every position either stabilizes or tends to infinity. The stable bits contribute a fixed integer v. If k is the first divergent position, this writes

    t = s + 2^k u,    s=v−e,    k→∞,    popcount(u)=w≥1.

There must be a divergent position since t→∞. Conversely every such representation can be realized by keeping u fixed of weight w.

For s≥0, factor (1+X)^t=(1+X)^s(1+X^(2^k))^u. When computing any fixed XOR moment, the shifted copies of its finite low polynomial are disjoint for large k. Their number is 2^w, giving the first packet law. For s=−d, an XOR test polynomial divisible by (1+X)^d gives the same disjoint-copy argument on its quotient. For a test with vanishing order e<d, the binary expansion of t+e=2^k u−(d−e) has arbitrarily many ones, so its moment tends to zero by the carry criterion's lower weight bound. The divisible tests and their complement describe exactly the initial fair register and the order-d independent differences. A convergent nonfair original sequence has the same limit as this extracted subsequence.

To distinguish the processes inspect tests A=(1+X)^e. For negative s=−d the first d moments vanish and the moment at e=d is (1−2p)^(2^w), identifying both parameters. For nonnegative s the moments are all nonzero and identify w+popcount(s+e). On arbitrarily late tails the minimum of popcount(s+e) is 1, hence w is determined. If s<s′, choose large e with s+e a power of two; then s′+e has strictly larger popcount. The fair process has none of the nonconstant moments.

## Consequence for the scalar no-ceiling law

If n q^(t+1)→λ∈(0,∞), each subsequential limit of no-ceiling probabilities is exp(−(1−q)λ(1−S)), where S averages the relevant process's all-zero packet probabilities against (1−q)q^(J−1), J≥1. This follows by the same renewal sandwich. For the negative family the all-zero probability is 2^(−min(J,d))(1−p_w)^max(J−d,0); for the nonnegative family it is the all-zero event of the stated finite Pascal filter. To see exhaustiveness for scalar limits even if packets did not originally converge, extract a diagonal subsequence on all finite packet distributions and use dominated convergence in the geometric sum. All conclusions are for iid endpoint runs, not consecutive prime gaps.
