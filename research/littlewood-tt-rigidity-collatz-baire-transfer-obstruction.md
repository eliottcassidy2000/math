# What TT rigidity does and does not transfer to a Collatz tower

[Kjos-Hanssen's TT rigidity proof map](https://github.com/bjoernkjoshanssen/tt-auto/blob/main/TT_RIGIDITY.md) does not conclude from genericity alone. It uses generic meets on translated lists to build a Borel test **for each input** (with a possibly input-specific exceptional set), then invokes the rigidity theorem for Borel-induced automorphisms. This distinction matters for the [Collatz–automorphism tower dictionary](https://github.com/eliottcassidy2000/math/blob/9f702483977685a6a833f7e573248250bfacd414/research/littlewood-collatz-automorphism-loops-steiner-bridge-obstructions.md). In the 2-adic topology, even the known attracting basins are dense, while **each one is meager**. And a discrete continuous tower dictionary cannot distinguish those basins.

## Every finite parity window has conflicting certified completions

Use the shortcut T(x)=x/2 on even x, (3x+1)/2 on odd x, on the 2-adic integers. A prescribed initial parity word of length m selects one residue class r mod 2^m. This follows by induction using the odd coefficient 3^s of the composition: lifting a parity prefix by changing its last undetermined binary digit changes the next parity. On that cylinder
```
T^m(r+2^m z)=T^m(r)+3^s z,
```
where s is the number of odd steps. If s>0 the output residue T^m(r) is a unit mod 3: immediately after the last odd step it is a unit, and later halving preserves that. Powers of 2 run through all units modulo 3^s (their order is 2·3^(s−1), by the binomial lifting valuation of 4^j−1). For s=0 there is no residue constraint.

Let c be any nonzero integer coprime to 3. Pick arbitrarily large j in a fixed congruence phase so that 2^j c ≡ T^m(r) mod 3^s. Then z=(2^j c−T^m(r))/3^s is integral and x=r+2^m z has that exact prefix and reaches c after another j halvings. Thus the known completions with c=1 and c=−1 exist in **every** cylinder, with arbitrarily large absolute starting values of the respective signs. The same holds for every cycle with a point coprime to 3. This is not a numerical experiment or a claim about all positive integers.

For c=1 in Z₂, each exact inverse image (T^t)^(-1)(1) contains at most 2^t points, one per cylinder, since the displayed affine map has no kernel on its parameter. The full basin is countable and dense, hence meager; its complement is comeager. Consequently an argument using only a comeager set of 2-adic starts would hold predominantly on *nonconvergent* starts in that model. An inputwise comparison or an arithmetic mechanism reaching the integers is not optional.

## A no-go for a locally constant signed tower dictionary

Let F assign a discrete group isomorphism type to each integer start, and suppose that F is continuous for its 2-adic subspace topology and F(Tx)=Aut(F(x)) on those types. If a cylinder through any x has constant F, choose within it the two known completions from above. Both have the same F-value. Iterating Aut on that type forces it into the eventual type cycle of F(1), and also into that of F(−1). These cycles must be the same, since a forward orbit of a deterministic map cannot have two disjoint eventual cycles. In particular this kind of dictionary cannot separate the known positive and negative cycles as distinct eventual group-type cycles.

On positive integers alone, local constancy similarly implies that **every** F(x) reaches F(1), because a certified member of the 1-basin shares its cylinder. A reverse implication from group-type reachability to Collatz reachability would then be the decisive missing theorem, not a consequence of the encoding. An injective discrete dictionary cannot be continuous on the positive integers, since no individual positive integer is isolated in their 2-adic subspace. These are restrictions on the proposed model, not a resolution of either conjecture.

The useful proof pattern to carry over from TT is its final inputwise witness: a uniform test that identifies the answer at an arbitrary named input. A dense stock of verified examples, Baire-generic readout, or locally constant assignment by itself cannot replace that step.
