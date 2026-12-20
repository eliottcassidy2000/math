# A common physical anchor solves the fixed confirmation law for any fixed spare budget

The [two-spare theorem](https://github.com/eliottcassidy2000/math/blob/2fe5de08a969068fb04ee30ac351b59698e6ad6e/research/erdos935-two-spare-fixed-confirmation-three-jumps.md) uses a physical probe shared by two successful chains. If every minimal confirmation window can be witnessed by a chain sharing **one** physical probe, the entire fixed optimum has an equally simple form. This condition is automatic whenever r>b², where r≥2 is the number of separated hits and b=k−r is the number of spare probes.

Put h=(r−1)δ and s=exp(−δ). For L<h the optimum is zero; for L≥h it is

    s^(r−1) [1 + min(b, floor((L−h)/δ)) (1−s)].

Every allowable horizon jump occurs, and the optimum is constant between them. For example with three spare probes this proves the four-jump formula whenever r≥10. It does not assume the intersection of the geometric spans alone is enough.

## A shared probe turns all windows into one integer grid

For each nonnested minimal confirmation window choose a witnessing r-subset of the physical probes. There are at most b+1 minimal windows: their starts and ends are both strictly increasing, and no end comes before probe r. Each witnessing set omits exactly b of the k physical probe indices. Their omitted sets have union of size at most b(b+1). If r>b², then k>b(b+1), so some physical probe x belongs to all chosen chains.

If x has zero-based position i in one chain, its span contains the canonical window

    [x−iδ, x+(r−1−i)δ].

Replacing each original span with this contained window only increases the pulse-coverage event. Across the chains the range of i is at most b: for two chains, their counts of probes before the common x can differ only through probes belonging exclusively to one chain, of which there are at most b. The extreme canonical windows have union hull of length h+(i_max−i_min)δ, still in the observation horizon. Thus their grid-index range is at most M=min(b,floor((L−h)/δ)).

Fill the integer indices between those extremes, which cannot decrease the coefficient. This creates consecutive windows of length h, each shifted by δ. A pulse covering two such windows covers every intervening one, so its union coefficient is the sum of the individual spanning exponentials less the sum of adjacent hull exponentials. With m steps it is s^(r−1)[1+m(1−s)], at most the displayed value. For the matching lower bound take r+M equally spaced probes at gap δ, using no more than k. This realizes the entire canonical family without requiring any added physical probes in the upper-bound comparison.

The exact formula therefore applies either under the uniform condition r>b² or on any individual schedule whose minimal witnessing chains have a shared physical probe. The regime r≤b² without such a probe remains separate. As in the earlier rare-square model, this is an optimization of the limiting pulse coefficient, not a statement about all prime starts or Erdős #935.
