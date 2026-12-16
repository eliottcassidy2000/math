# Periodic terminal marks do not lower the low-cost Collatz inverse dimension

**Result.** In the negative-rail magnitude inverse, fix a budget α>1, a modulus M coprime to 6, an initial residue mod M, and a finite cyclic list of desired terminal marks. Each mark specifies both a residue mod M and any finite ternary **unit** cylinder. Among 3-adic unit roots, the dimension is still the unmarked spectrum F(α) if one requires a **single infinite inverse path**, limsup total cost per odd packet ≤α, and the marks visited in the given order at equally spaced packet times. The spacing may be chosen, but once chosen it is common to the whole Cantor palette. This also holds in every starting ternary unit ball. The result is offline: the 3-adic root is assembled together with its path. It is not a uniform digit-reveal policy or a claim for the particular integer root 2.

This combines the [distinct-cylinder dimension formula](https://github.com/eliottcassidy2000/math/blob/ee05351fc7424d893fde8c9c7e8e276932d506af/research/ramanujan-collatz-negative-roots-exact-dimension-limit-fast-histogram.md) and [terminal phase game](https://github.com/eliottcassidy2000/math/blob/c3e03bd6ed4157de5598e3245e1363ebbe4daec3/research/collatz-negative-policy-terminal-phase-19-veto-and-641-steering.md) without identifying their quantifiers. The older [phase completion carrier](https://github.com/eliottcassidy2000/math/blob/b564c07605ba660981d27e7db14439765ef89c6b/05-knowledge/results/session116_dimension_owner_towers_20261030/collatz/PHASE_COMPLETION_THEOREM.md) also keeps the affine finite phase explicitly, but studies periodic content rates, not dimension with terminal marks.

## A two-delay exact-time phase compiler

For a≥1 use the odd packet F_a(x)=(2^a x+1)/3 when it is integral 3-adically; its backward map g_a(y)=(3y−1)/2^a always takes Z₃ into a unit cylinder. For M coprime to 6, the maps F₁,F₂ are permutations on Z/M; their positive-word monoid is their generated group since the inverses are positive powers. Write c=1/3 in Z/M. F₁F₂ and F₂F₁ have the same linear factor and constants differing by (2c−4c)c=−2/9. Therefore (F₁F₂)(F₂F₁)⁻¹ is a translation by a unit and its orbit is every residue. The two-delay directed board is strongly connected.

Any start can reach phase 1 in at most M−1 packets and phase 1 can reach any target in at most M−1. The delay-one packet fixes 1 mod M, so inserting repetitions there achieves **exactly D=2(M−1) packets** for every start and target, each packet costing one or two. For M=1 use the empty steering word. All such words also define some legal 3-adic starting ball via backward composition. They need not be legal at an already fixed 3-adic input. This distinction is why the two-delay compiler is compatible with the online veto at 19.

Exact all-pairs horizons for M=7,11,19,41,209,361,641 are respectively **5, 6, 8, 9, 12, 13, 13** with delays restricted to 1 and 2, rather than the general 2(M−1) ceiling:
```js
function exactHorizon(M) {
  let c=1; while(3*c%M!==1)c++;
  const A=Array.from({length:M},(_,x)=>[(2*x+1)*c%M,(4*x+1)*c%M]);
  const full=(1n<<BigInt(M))-1n;
  let R=Array.from({length:M},(_,i)=>1n<<BigInt(i));
  for(let d=1;d<=2*(M-1);d++) {
    R=A.map(([u,v])=>R[u]|R[v]);
    if(R.every(x=>x===full))return d;
  }
  throw Error(M);
}
if([7,11,19,41,209,361,641].map(exactHorizon).join()!=="5,6,8,9,12,13,13")throw Error("horizons");
```

## Marked blocks at no limiting dimension cost

A word of length h acts backwards as a similarity of ratio 3^(−h). Every ternary unit cylinder at depth h is the starting ball of some such word: successively choose one of the first two parity-compatible delays to keep a unit. Fix s<α with s>1. At any chosen depth h put one witness of cost ≤s h in each of the B_h(s) distinct cheap cylinders.

Refine all requested ternary marks to unit balls at one common depth b; fixing these smaller balls is enough. At each marked boundary begin the next block with the b-packet guard whose starting domain is exactly that boundary's desired unit ball. Then follow any cheap palette word of length h. Track its affine effect modulo M starting from the known phase of this boundary. Append the exact-length D steer from the resulting residue to the next desired residue. The ternary endpoint of the steering word is free: the next block's starting guard imposes its requested ternary cylinder. Later guards therefore mark the same endpoint as the modulus computation, with no attempt to prescribe the hidden ternary digits before selecting the steering word.

Every completed block has length H=b+h+D, and its cost is at most s h+C+2D, where C is the maximum cost of the finitely many guards. For large h this implies limsup cost per packet <α along **every** infinite block path, including partial blocks. At each node the B_h(s) possible continuations have disjoint images, since the fixed initial guard is injective and the cheap words have distinct h-balls; different steering suffixes can only restrict those images. All full blocks have the same contraction. The dimension is log B_h(s)/(H log 3), by the uniform measure on the nested tree of balls; equality for this constructed palette also follows by counting level covers. An initial guard and steer can put the whole construction inside any starting unit ball with any prescribed initial mod-M phase. They are one finite prefix and do not change dimension.

Take h large and then s up to α using the known continuity of the unmarked spectrum to get the lower bound F(α). For the upper bound, any single witnessing path bounds each best prefix cost from above, hence lies in the unmarked limsup sublevel set of dimension F(α). Although B_h counts distinct paths only after forgetting multiplicities on cylinders, the constructed path is coherent through all depths and retains the required terminal marks.

No real positive orbit is manufactured by the inverse limit: every finite prefix is realized by arbitrarily large positive integer roots in the same joint CRT class, but the compatible infinite 3-adic root need not be an integer. Nor does this result impose prescribed Pell roots, integer height descent, or a predetermined digit-reveal sequence. For the named root, the existence of a coherent height-neutral path remains open.

The later [packing-spectrum result](https://github.com/eliottcassidy2000/math/blob/6607b39e859e941fd77746470f4f97d322bdb385/research/collatz-negative-root-packing-spectrum-category-and-haar-zero-one.md) also prices this marked steady family: its Hausdorff dimension gives a lower bound on its packing dimension, and containment in the unmarked steady sublevel gives the same upper bound F(α). Thus both dimensions are unchanged. This uses the steady sublevel, not the larger infinitely-often set.
