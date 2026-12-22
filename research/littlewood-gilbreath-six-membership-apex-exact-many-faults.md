# Exact fault budgets for the six membership reads of the Gilbreath apex

On the [1440 marked phase witness](https://github.com/eliottcassidy2000/math/blob/15f8da4ace96817a51c5fdf8d9892f2e54d43c82/research/euclid-gilbreath-1440-six-local-bits-xor-apex.md), six **specific local residue-membership predicates** give a six-bit address whose XOR is the apex divided by six. All 64 addresses occur. Suppose the only questions available are those six predicates (or their complements), and repeats are allowed. With t silently wrong yes/no answers and e announced erasures, the exact cost is:

    adaptive   7t+6+e
    fixed      6(2t+e+1).

For example the adaptive budgets for one, two and three lies without erasures are 13, 20 and 27. The equality at one lie with the [13-query single-residue algorithm](https://github.com/eliottcassidy2000/math/blob/8d9ae3770eb9887818d1855ae0745ba6cb4eab4b/research/hardy-gilbreath-1440-apex-one-lie-thirteen-adaptive-probes.md) does not identify the query models. A membership predicate can test a union of residues; the argument here does not claim 20 single-residue probes for two lies.

## The unrestricted parity lemma

For n independent bits, with queries limited to reading one named bit at a time, the general adaptive answer is n(t+1)+t+e.

Upper bound: read each bit until one answer has appeared t+1 times, ignoring erasures. That answer must be correct. Beyond n(t+1), every nonerased reply is a wrong reply on some bit, so there are at most t more, plus e erasures.

Lower bound: spend the e announced erasures immediately. In the ensuing play, give zeros until just before the last bit along the all-zero strategy would receive its (t+1)-st reply. Such a moment must occur, since any bit with at most t zero replies can still be one, reversing parity. At that time the final bit has exactly t zero replies, and all other bits already have at least t+1. Give one on each subsequent query of the final bit (up to t times), and zero on all other queries. Until the final bit has received one more query after those t replies, both candidate parities remain possible: the all-zero input spends the later ones as lies; the input with only that final bit set spends the earlier t zeros as lies. The prefix before the challenge already used at least n(t+1)-1 un-erased replies; the challenge needs at least t+1 additional reads. For t=0 this reduces to the last compulsory clean read.

For a fixed bank, vectors differing in exactly one bit force the copies of that coordinate to have distance at least 2t+e+1 in the answer tape. This is necessary for one can erase e distinguishing sites and split the remaining disagreements into two lie budgets of t. Repeating each coordinate 2t+e+1 times suffices. The proof is about the finite marked witness, not about obtaining its predicates from uncontrolled prime starts.
