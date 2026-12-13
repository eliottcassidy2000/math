# One-swap fairness can miss the exact layer optimum

**Scope.** This is the rejection model with exchangeable binary marks and stipulated output equal to the cap-three apex high bit. It optimizes disjoint paired inputs, not query cost, the original AMM deadline, or prime-derived Gilbreath data. It extends the [fixed-transposition construction](https://github.com/eliottcassidy2000/math/commit/4bbddb29d6fe047cc24544539b10b545ed1e32a5). The [weighted run algorithm](https://github.com/eliottcassidy2000/math/commit/b78279303fd63606c42b7957e9115c407cd5706b) here counts how large the two sides are, not whether local pairings can reach all of the smaller side.

## Two different kinds of sufficiency

Write U_k,V_k for the 0- and 1-inputs of weight k. If the rule may compare any two inputs in a layer, it can accept exactly 2 min(|U_k|,|V_k|) inputs: pair every member of the smaller side with a distinct member of the larger side. Conversely, a deterministic rule required to return the apex when it accepts is fair for every iid bias theta in (0,1) only if accepted 0- and 1-counts agree in each layer. Indeed their count differences are coefficients in the basis theta^k(1-theta)^(n-k), which is independent by division by (1-theta)^n and substitution x=theta/(1-theta). This upper bound is sharp simultaneously at all biases.

One adaptive swap means a *word-dependent involution* in which accepted words are exchanged with opposite apex and differ by relocating just one 1. Its sharp acceptance is governed instead by the maximum matching across the cut of the Johnson graph J(n,k). The loss in number of pairs from the unrestricted optimum is the maximum Hall deficiency |S|-|N(S)| over subsets of the smaller side, including the empty subset. For moves of up to r disjoint swaps use the same cut in the radius-r Johnson distance graph. This optimizes over full-word pairings; it does not imply an online procedure can choose the swap before seeing the two sites.

## A ten-mark Lucas counterexample: one isolated word

[Independent concurrent proof and finite census](https://github.com/eliottcassidy2000/math/commit/af9fd5a3b90cf0cad527fa42f0a9660920c24cac). The length-one positive theorem is [here](https://github.com/eliottcassidy2000/math/commit/7ac376e08e3142e6c5c00a704add2242834fc1da), and the unrestricted [rank-pairing and guard formulas](https://github.com/eliottcassidy2000/math/commit/c0b4cbc2e51353b2a4ec754faf5911b1de81c072) describe the optimum whose locality cost we study.

With n=10,a=2, the start mask is 8, so the two marked intervals are slots (0,1) and (8,9). Write the unmarked middle as G. On the weight-6 layer the numbers of ones in the two marked blocks, sorted, index these classes:

| Block counts | Apex | Size |
| --- | ---: | ---: |
| 00 | 0 | 1 |
| 01 | 0 | 24 |
| 11 | 0 | 60 |
| 22 | 0 | 15 |
| 02 | 1 | 30 |
| 12 | 1 | 80 |

The sole 00 word is 0011111100. One exchange cannot fill either two-slot block, so this word has no opposite-output neighbor even though its side is the minority (100 versus 110).

The loss is exactly one pair. Route all 24 words of class 01 to class 02, and all 60 of 11 plus all 15 of 22 to 12. The named moves respectively fill a two-slot block from G, fill a block from G, and remove a 1 from a full block to G. Each class-pair graph is nonempty and biregular by the action of permutations of G, exchanges within the blocks, and exchange of the two blocks. Uniformly splitting each prescribed flow over the corresponding graph edges yields a fractional matching: per-vertex incoming masses are 24/30 and 75/80. Bipartite matching integrality produces an ordinary matching of size 99. At radius two also route 00 to 02 by filling a block from G with two exchanges. The incoming mass at 02 is now 25/30, so 100 pairs are achievable. The restricted loss is therefore exactly two accepted words on that layer, or conditional mass 2/210.

A second way to compute the layer sizes, without reading raw words: the apex-1 generating polynomial by weight is 2 x^2(1+2x)(1+x)^6. This emphasizes that knowing the whole distribution still does not give the local pairing.

## Exact replay

The following exhaustive matching checks the other layers too. It gives a total bias-dependent penalty 2 theta^6(1-theta)^4 for one swap versus arbitrary layer pairing; two swaps remove the penalty at every layer.

```python
def pair_count(n,a,k,r):
    masks = [((1<<a)-1)<<j for j in range(n-a+1) if j & ~(n-a) == 0]
    A, B = [], []
    for z in range(1<<n):
        if z.bit_count()==k:
            (B if sum((z&m)==m for m in masks)%2 else A).append(z)
    mates = {}
    def augment(x,seen):
        for y in B:
            if y in seen or (x^y).bit_count()>2*r:
                continue
            seen.add(y)
            if y not in mates or augment(mates[y],seen):
                mates[y]=x
                return True
        return False
    for x in A:
        augment(x,set())
    return len(A),len(B),len(mates)
for k in range(11):
    u,v,m=pair_count(10,2,k,1)
    assert min(u,v)-m == (k==6)
    assert pair_count(10,2,k,2)[2] == min(u,v)
for n in range(2,10):
    for a in range(1,n+1):
        for k in range(n+1):
            u,v,m=pair_count(n,a,k,1)
            assert m==min(u,v)
```

Thus this is the first size in the finite Lucas family where one word-dependent swap fails the layer optimum. The gap grows without bound in larger bands, as follows.

## Unbounded swap radius is necessary

Fix any integer d>=2. Take disjoint equal blocks with a<n-a=s=2^t, again with only two Lucas starts. On the layer with h=2d **holes** (zero marks), let p=a/n. The apex is one iff exactly one of the two blocks is untouched by the holes, so its fraction is

    2 [ binom(n-a,h) - binom(n-2a,h) ] / binom(n,h).

Choose p to approach p_* = 1-2^(-1/h) by taking a to be a nearest integer to (p_*/(1-p_*)) 2^t. Then a tends to infinity and p_*<1/2. At fixed h the fraction tends to 2[(1-p_*)^h - (1-2p_*)^h] > 1/2: the first power is 1/2, and the second is strictly less than (1-p_*)^(2h)=1/4 since 1-2p_*<(1-p_*)^2. Hence apex zero is the minority for all sufficiently large t. A word with d holes in each block and none outside has apex zero. Fewer than d swaps cannot empty either block of holes; its entire Johnson ball of radius d-1 therefore stays apex zero. Exactly d swaps can move the holes of one block into the gap, so the distance from this word to the opposite-output class is precisely d. For example, d=3 already works with a=4,n=36 (h=6), and a word with three holes in each length-four block.

Thus no constant bound on the number of swaps per accepted pair can universally realize the whole-layer optimum, even with just two disjoint intervals. The computation uses a product inequality in the independent-placement limit of the fixed number of holes; for each actual finite cone the experiment remains sampling without replacement on a weight layer. None of this treats prime-gap marks as exchangeable.
