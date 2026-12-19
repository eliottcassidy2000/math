# Monotone level-set transport: sharp moment and distance tests

## Pinned Lean edge

[Original M59505.w811403/comp](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M59505.lean#L68-L75) invokes [M39137.w198951 and w811403](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M39137.lean#L125-L171). The matching [edition left-inf and valid_comp arguments](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/fe0ec88355439d49051f6498392733298da1cf28/Edition/P/Auxiliary/F/FiltrationConstructionRules.lean#L146-L205) separate monotone level sets from the linear growth used to transport tails. Both handle jumps by testing whether the lower endpoint is actually included. The tests below are exact in the finite continuous-valued lattice model with ordinary moments. They are not a Lean build or an assertion that every analytic hypothesis in the source is equivalent to an ordinary moment condition.

## Pushforward, including jumps

Use the [joint rank measure setup](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5a49559f2531f2e6a8e89ebb06c6efa9a1d504ca/research/heraclitus-sum-filtration-joint-rank-and-sharp-left-hull.md): decreasing left-continuous X,Y, finite separated modular valuation v continuous on directed joins and filtered meets, normalized v(bottom)=0. The joint rank measure μ is characterized by μ([a,∞)×[b,∞))=v(X(a)∧Y(b)). For a real-valued nondecreasing φ, define
    (Φ_φ X)(a)=join {X(b): φ(b)≥a}.
The scalar survival function is exactly μ{φ(u)≥a}. For a nonempty bounded-below admissible set, this is immediate if its left endpoint is included. If excluded, a sequence of admissible b decreasing to the endpoint gives the open upper ray by directed-join continuity. Empty and unbounded-below sets give bottom and top. Thus the transformed scalar steps have the correct left-continuity and endpoint tails for any real-valued monotone φ; separatedness lifts these scalar assertions to the lattice.

More generally for monotone φ and ψ, joint survival is the pushforward (φ,ψ)_*μ. Apply the same ray reasoning separately in the two coordinates. Interchanging the valuation of the meet with these directed joins is legitimate: modularity bounds the change after meeting a fixed step by at most the original change in value. This also proves directly that Φ_ψ Φ_φ = Φ_(ψ∘φ), as lattice steps, not merely in rank. The double join ranges over b,c with φ(b)≥c and ψ(c)≥a, equivalent to ψ(φ(b))≥a by monotonicity and taking c=φ(b). No continuity of φ or ψ is needed.

## The sharp bounds

For 0<p,q<∞, the operation takes **every** scalar law of finite p-th absolute moment into one of finite q-th absolute moment iff |φ(t)|^q=O(1+|t|^p). Sufficiency is integration of the pushforward. If this fails, choose t_i escaping to infinity with |φ(t_i)|^q/(1+|t_i|^p)≥2^(2i), give each mass c·2^(−i)/(1+|t_i|^p), and put the remaining mass at 0. The input moment is finite and the output moment is infinite. This is realized by an atomic measure algebra. In particular at p=q=1 the universal linear growth cutoff cannot be relaxed even for monotone maps.

For L¹-valued steps, use d₁(X,Y)=∫[v(X(t))+v(Y(t))−2v(X(t)∧Y(t))]dt. Tonelli counts thresholds at which the two scalar indicators differ. The joint pushforward therefore gives the exact identity
    d₁(Φ_φ X, Φ_ψ Y)=∫|φ(u)−ψ(v)| dμ(u,v).
In particular the sharp universal Lipschitz factor for applying φ to both unnamed inputs is its ordinary Lipschitz constant, necessity seen on one-atom step flags at any two thresholds. For a single jump of height J, arbitrarily close one-atom inputs straddling that jump can therefore create at least J of output displacement; monotonicity alone cannot supply even a common modulus of continuity. This contrasts with the previous sum filtration's harmless scalar representative at a null set. It measures transport inside one marked lattice model and does not recover absolute descent.
