# Why the pressure digit and the pentagon fit: four levels of observation

Continuation of [one Neményi field and its two golden transports](../nemenyi_mac_lane_conductor_pentagon_20261209/README.md) and [the conductor closure calculation](../nemenyi_mac_lane_conductor_pentagon_20261209/CLOSURE_AND_ASSOCIATORS.md). The foundational claims below are structural principles, not claims that the examples settle elasticity, coherence theory, or the absolute-shtuka problem.

## 1. Inverse mechanics: directions are not the state

An unordered pair of principal axes does not record hydrostatic pressure, and knowing even the full deviator along a line need not restore it. Here is a sharp test inside the actual [Neményi stress model](https://doi.org/10.1002/zamm.19330130506). Take the Airy fields with q=(c+dy)z and p=p0+dxy, and fix c+d=3. For example (c,d)=(3,0) and (2,1) both give q=3(x+i) at **every** point on y=1. Their pressure slopes there are 0 and 1. They can give the same pressure at any one nominated point by adjusting p0. Two pressures at distinct x-values determine d by divided difference; once one amplitude reading is given they also recover c and p0. This is a minimal-probe theorem for this marked family, not a general uniqueness theorem for arbitrary boundary conditions. It exposes the distinction between an isothermal net prescribing geometry and equilibrium plus comparison data prescribing a stress.

## 2. Linear descent: an invariant observation need not lift to an invariant state

Let q:M→I be a surjective comparison map with kernel K, and T a compatible return operator. For y in I with Ty=y, choose any lift x and put
\[
 \delta(y)=[(T-1)x]\in K/(T-1)K.
\]
The class is independent of the lift. It vanishes exactly when y has a T-fixed lift: subtract a k with (T−1)k=(T−1)x. This gives the general exact sequence
\[
 0\to K^T\to M^T\to I^T\xrightarrow{\delta} K/(T-1)K .
\]
It is the start of the invariants sequence for one return, or the snake lemma applied to T−1. For finite modules the ratio of apparently fixed states in M to actually fixed states is **|im delta|·|(T−1)K|**. Indeed apparently fixed observations have |K| lifts each, whereas over ker delta the actual fixed lifts form a translate of K^T. When the return acts trivially on K the second factor is 1.

On the golden conductor the forgetful map takes a glued depth-k state to its compatible pair on the two branches. Its kernel is supplied by reduction of an integral lattice inclusion (the first Tor term); the return is identity on that kernel. The obstruction at the five-step return is the class of 5^(k−1) f J times the divided pressure slope. Its image is a line over F5, so the factor five follows from the dimension of that line. The count is not special to pentagonal visual symmetry. The same rank-one extension is invisible to the trace: the return is I plus a square-zero operator, and its characteristic polynomial is the same as identity. Trace is suitable for the semisimple reading, not a complete observable for extension data.

## 3. Three separate equations, not three names for one failure

* **Closure:** does a fixed observation have a fixed lift? That is the linear obstruction above, represented by a class in the first cohomology of an infinite cyclic return.
* **Carry:** does a choice of representatives respect multiplication? A generator A of order 5m, projected to order m=5^k, cannot have an order-m lift of the chosen generator if m is a multiple of five. Its carry is the connecting class: lift the identity character C_m→Z/m into Z/(5m) using least representatives and take its coboundary divided by m. This is exactly floor((a+b)/m) in F5, a nonzero class in H².
* **Coherence:** do two reassociations agree? The flat records of the physical spans do, by [Mac Lane's pentagon](https://www.mscs.dal.ca/~selinger/papers/papers/graphical-bib/public/MacLane-natural-associativity-and-commutativity-1963.pdf). Separately, multiplying the carry by the first phase digit gives the cup product (a mod 5)·floor((b+c)/m); it is a class in H³ and gives the three-input change of associator. Its telescoping gauge detector reads 1. The five multiples are coherent and inequivalent in the finite skeletal coefficient model.

The two-group example does not mean every physical or geometric comparison is ambiguous by five. What is general is the separation: an honest associative product, the closure of one orbit, and the uniqueness of a coherent lift are different questions. A definition that says only "the pentagon closes" does not answer the other two.

## 4. Arithmetic: which data ought to survive a trace?

The precise candidate test is to keep a common integral module and its maps before reducing to separate local readings. Reduction may have a kernel even where the integral comparison is injective; traces may then discard the operator on that kernel. Ask for explicit exactness, transports at the joins, and which equivalence of comparisons is allowed. The [rank-two golden comparison](../golden_quintic_ramified_transport_20261209/COHERENT_COMPARISONS.md) already meets this test away from 5, but at 5 the actual generic Jordan types forbid a repair by scalar extension alone. This is why a marked extension or correspondence is substantive. None of these finite tests supplies a global absolute shtuka or its positivity theory.
