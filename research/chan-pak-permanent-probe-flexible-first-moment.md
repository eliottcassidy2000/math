# The identity-permanent probe has an exact lower-moment convolution

Extend [the minimal homogeneous moment probe](https://github.com/eliottcassidy2000/math/blob/43dbe4dd01084c9c3684d8c627b060c53199cc0e/research/hadamard-chan-pak-optimal-moment-probe-binary-permanent.md). Use j new sources S and j new sinks T relative to the entire old tournament. The only sink→source arcs are the j edges of a named perfect matching. Then the coefficient of the highest ordered-cover moment P_(j+1) is always j!, independent of the internal two shore tournaments. The lower coefficients can be computed by one exact subset convolution, as follows.

Let Z be the new tournament with S,T marked by type. Define a(U) as the number of Hamilton paths of the induced subtournament Z[U] that end in S, and b(V) as the number that start in T. For the empty set set a=b=1, allowing the respective exterior slot to be empty. Then the first coefficient is
```
c_1 = Σ_(U⊆Z) a(U)b(Z−U).
```
Proof: strip out the one old run and split the new vertices before and after it. The two old-adjacent contacts are exactly the two indicated endpoint predicates, so restriction and concatenation are inverse. The same argument for c_r gives a disjoint subset convolution of a, b and r−1 copies of the function g(V) counting Hamilton paths on V from T to S, with g(empty)=0. In particular all coefficients can be evaluated without enumerating any old tournament:
```
c_r = (a * g^(r−1) * b)(Z),
(f*g)(U)=Σ_(V⊆U) f(V)g(U−V).
```
This prices the lower moments using the same marked matrix and both internal shores. It works for arbitrary homogeneous frames, including more than the vertex minimum. At the top, all g-slots have length two, recovering j! times the permanent exactly. The goal of tuning c_1 while keeping selected higher coefficients fixed is now a finite, explicit mask-convolution problem rather than a claim that all lower coefficients are free.
