# Global reversal never lowers the interval candidate-verification budget

Extend [Kaczynski's exact named-candidate audit](https://github.com/eliottcassidy2000/math/blob/68ff72e5fb3fc9da77b5aef65c8ce52a831af1a3/research/elliptic-optimum-adaptive-candidate-verification-all-errors.md). For a specified interval optimum x, accept either x or its global reversal −x. With t possible wrong replies and e flagged erasures the exact adaptive worst-case remains

    k(t+1)+t+e,
    
where k=4 for the middle length and k=3 for either outer length, at every circumference 2m with m≥3. The exact fixed bank remains k(2t+e+1); the shortest wholly truthful accepting transcript remains k(t+1). These statements count named bit answers with enough fresh copies or allowed rereads.

**Lower bounds:** the same k disjoint rival supports work. A middle interval's endpoint modifications are not its reversal. For a short interval the opposite short interval is not its reversal either, since reversal is long; the other two rivals alter one boundary bit. Thus the original adversary compares the target with a word still outside the enlarged accepting class. The same argument applies when the other factors in a product are left fixed.

**Adaptive upper bound:** take one of the k specifying sites as an anchor. Read it until one polarity has appeared t+1 times. The other polarity at the anchor is now impossible for any feasible word. This chooses which of x and −x to test; if the chosen polarity had b opposing replies, every feasible word has used exactly b lies on the anchor. If the anchor used a flagged erasures, there are at most e−a left. The other k−1 specifying sites uniquely certify the chosen representative among words with its anchor value, so apply the labeled adaptive verifier with parameters t−b,e−a on those sites. The cost is at most

    (t+1+b+a)+(k−1)(t−b+1)+(t−b)+(e−a)
    = k(t+1)+t+e−(k−1)b.

In particular the anchoring stage doesn't require a separate vote whose cost would be added to the original budget. On a wholly truthful target path the anchor uses t+1 reads and the remaining sites use t+1 reads each. For a fixed bank repeat every specifying site 2t+e+1 times, and accept if either projected target is compatible with at most t wrong replies. Any outsider differs from each representative at some specifying site, so the decoding balls are disjoint.

The signed interval/corner isometry commutes with reversal, so the same proof applies to the corner. More generally the lemma applies to any complement-closed word family with a k-site identifying certificate for a target and k disjoint rival supports, provided none of those rivals is the complement. A product of interval factors and independent bits meets these conditions by adjoining the certificates and taking disjoint rivals in one factor at a time, as long as the product is not a single unrestricted bit. Here reversal means simultaneous reversal of every factor, not independent reversal of each factor. This is verification of a specified class, not identification of an unknown state or a claim about elliptic rank.
