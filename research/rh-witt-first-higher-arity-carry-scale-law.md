# First genuinely r-way invisible Witt carry: an eventual exact scale law

The [pair cutoff](https://github.com/eliottcassidy2000/math/blob/c1ff28032ceac471de05d499660acc1bcb558710/research/rh-witt-shared-rail-sharp-first-carry-interaction.md) determines coloring for pairwise-independent raw taps. The [physical rail length](https://github.com/eliottcassidy2000/math/blob/748bece5ed2846b90341fb9da1e3388b85b34192/research/rh-witt-independent-rail-length-sharp-leading-budget.md) is a separate cost. Here we ask when *all proper Boolean faces* are insufficient to extrapolate the simultaneous edit. The method comes from the atlas's [hidden mixed direction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md): subtract the proper faces before testing the missing mark.

At precision p^k a nonzero invisible tap at degree j has coefficient divisible by p^(k−τ_j), where τ_j=min(k,v_p(j)). For a marked set J of r distinct nonzero-capacity degrees, the alternating face difference of the products over subsets of J is exactly

    ∏_{j∈J} (−a_j t^j).

Consequently the first possible degree H_r(p,k) of a genuine order-r term is the least sum of r distinct positive tap degrees with ∑ τ_j ≥ (r−1)k+1. Any feasible set actually realizes the interaction by taking a_j=p^(k−τ_j). All proper faces contribute zero to this *mixed difference*, though their actual coefficients need not vanish. Hence this is not another bound for the pair-coloring problem.

## Exact eventual ladder at any order

For fixed prime p and r≥2, write (r−1)k+1=rq+t with 0≤t<r. Set C=p·r(r+1)/2, B=floor(log_p C). Taking the r taps p^(q+1) times 1,…,r proves H_r≤Cp^q (also if q+1>k, since the caps then still meet the sum threshold). For *any* minimizing set each τ_j≤q+B because j≥p^τ_j. The sum constraint then gives τ_j≥q+t−(r−1)B. Once q−(r−1)B≥1 and q+B<k, all minimizing valuations are uncapped and are of the form q+δ_j in the following fixed finite box:

    −(r−1)B ≤ δ_j ≤ B,      ∑ δ_j≥t.

Given the valuation multiset in this box, the least degrees take the first s positive p-units times p^(q+δ) in a class with multiplicity s; exact valuations make those choices disjoint across classes. Conversely every choice in the box is attainable. This proves the exact finite formula

    H_r(p,k)/p^q = min Σ_δ p^δ · (sum of first multiplicity(δ) positive p-units).

The minimum is over multisets of r offsets in the box with the displayed sum. It depends on k only through t. In particular **H_r(p,k+r)=p^(r−1) H_r(p,k)** once the explicit inequalities hold. This is an exact dilation of minimizers as well, not just a log-scale exponent. At fixed p,r it eliminates any scan over the physical degree or the precision.

## Concrete third-order phase

In the following table q,t are defined using r=3. The entries give H_3/p^q; first read k≥4.

    p          t=0              t=1          t=2
    2          7/2              11/2         13/2
    3          13/3             6            10
    p≥5        6                p+3          3p+1

Minimizing valuation offsets:
     
    p=2:       (−1,0,1),        (−1,0,2),    (−1,1,2)
    p=3:       (−1,0,1),        (0,0,1),     (0,1,1)
    p≥5:       (0,0,0),          (0,0,1),     (0,1,1).

For p≥5 the table candidates cost less than p^(q+2), so the largest valuation is at most q+1. If t=0 and one valuation is q+1, the second must be at least q. With only one high term the cost is at least p+1+1/p>6 in units p^q, and with two it is at least 3p. The t=1 and t=2 minima require respectively one and two high terms, obtained by giving remaining positions valuation q. For p=3 the same largest-valuation bound works for t=0,1; at t=2 one extra valuation level q+2 would need another two positions of total exponent ≥2q, costing at least 3 more units than its cost 9. For t=0 three equal valuations cost 7, not 6, because the third exact-level multiplier is 4. At p=2 the listed candidates bound the largest offset by 1 at t=0 and 2 otherwise. Thus the least offset is at least t minus twice that maximum. Enumerating this fixed interval with exact-level multipliers 1,3,5 yields the table. A repeated cap position never helps in this enumeration: for k≥4 it can be at the largest position only at k=4,5,6 respectively in their phase classes, and two taps there cost at least 3·2^(k−q), already above the listed bound. Single caps have the same cost as the first exact-level tap.

The initial k=1,2,3 cutoffs are respectively 6p, p+3p², and p³+3p² for odd p. At 2 they are 12,14,24. In particular mod 9 the first order-three term is at degree 30 with taps 3,9,18. This is a statement about the filtered finite coefficient model, not the RH estimate. Unlike the finite Witt multiplication, Gilbreath's signed integer folds have no nilpotence cutoff: the shared operation to test there is the mixed face difference with named gates, not a transfer of these numerical bounds.

## Sharp large-prime boundary: when balanced valuations minimize

For **p≥2r−1**, the answer is explicit at every precision, with no finite-box enumeration:

    H_r(p,k) = p^q · [ (r−t)(r−t+1)/2 + p t(t+1)/2 ].

Here the minimizing multiset consists of r−t copies of q and t copies of q+1. The prime boundary is sharp as a statement uniformly in precision: if p≤2r−2, equal valuations fail to minimize on every k≡1 mod r with k≥r+1.

Proof: for p≥2r−1, a class of multiplicity m≤r has cost p^v(1+⋯+m), even at the cap. If the valuation sum is above the threshold, lowering a greatest valuation by one costs less than was saved: the added multiplier is at most r<p, whereas the removed term has multiplier at least one and one higher power of p. Thus the sum is exact. If the largest c and smallest a differ by at least two, replace them by a+1 and c−1. When these levels differ their added multipliers sum to at most r, and each has degree at most p^(c−1) times its multiplier. When the levels coincide the two added multipliers sum to at most 2r−1, at most p. Either way the additions cost at most p^c, and the removed largest tap costs at least p^c *before* also subtracting the smallest. This strictly improves any spread of at least two.

Conversely take t=0 and k≡1 mod r with k≥r+1, so q−1 and q+1 are admissible and q<k. Compare the all-q choice with (q−1,q,…,q,q+1). In units p^q the cost change is p+1/p−(u_{r−1}+u_r), where u_i is the i-th positive p-unit. Since u_i≥i and p+1/p<2r−1 when p≤2r−2, unbalancing strictly saves. This is an actual change in the first-visible arity degree, not merely a different presentation of the same edit.
