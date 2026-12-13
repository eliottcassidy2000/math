# Exact mixed-triangle cost for every error allowance in the switching range

In the [mixed parity triangle](https://github.com/eliottcassidy2000/math/commit/ee4287c5f42213ea6233fc2104d2eb062dd72d93), the inputs x,y are arbitrary bits and the three queries read x, y, and z=x XOR y at prices a,b,c. The output is z. Assume a≥2b, a<c<a+b, and c≥3b. For every integer e≥1, the optimal adaptive cost is exactly **2ea+c**. In particular the (5,2,6) example is 10e+6 for every e. This closes the unbounded-error lower bound for that interval of prices, not the general unequal-price graph problem.

## Lower bound: keep a third tape alive through the cut

Follow the all-zero transcript until exactly e queries that see the flip to (1,0) have been made; these are reads of x or z. An exact algorithm must reach that prefix because (1,0) has the opposite target and is still possible. Write X,Y,Z for the counts at that moment, so X+Z=e. Now answer every later query truthfully according to (1,0), which is consistent using the e earlier lies.

To certify target one, the algorithm must eliminate both inputs of target zero:
- (0,0) had zero mismatches on the initial transcript, so it needs e+1 distinguishing future replies. Those are x or z reads.
- (1,1) had X+Y mismatches on the initial transcript, so it needs B=max(0,e+1−X−Y) distinguishing future replies. Those are y or z reads.

Here 0≤B≤e+1. The cheapest way to cover these two quotas costs a(e+1)+(c−a)B. Indeed with k gap reads the cheapest remaining color costs are a·max(0,e+1−k)+b·max(0,B−k); since a<c<a+b and B≤e+1, the total decreases up to k=B and increases thereafter. Thus the transcript costs at least
```
(2e+1)a + (c−a)Z + bY + (c−a) max(0,1+Z−Y).
```
If Y≥1 then bY>c−a. If Y=0 the last term is at least c−a. In either case the lower bound is at least (2e+1)a+(c−a)=2ea+c. This is the extra constraint missing from a single-last-cut argument: one future reply can serve both opposing tapes, but only the mixed gap read does so.

## Matching strategy

Read x until one value has e+1 copies or both values have e copies. If the tally balances, all e lies have been spent regardless of the true x; read z once. If x is certified with ℓ≤e−1 minority replies, use a majority of 2(e−ℓ)+1 reads of y. That branch costs (e+1+ℓ)a+(2e−2ℓ+1)b≤2ea+3b≤2ea+c. This proves equality for the full switching range above. With e=0 the answer instead costs c, by the stated price assumptions.
