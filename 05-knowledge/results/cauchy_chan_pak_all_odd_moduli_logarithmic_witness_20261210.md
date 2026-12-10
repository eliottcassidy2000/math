# Logarithmic-size strong tournament witnesses for every odd modulus

For every **odd** modulus M, every unimodular pair modulo M occurs as the rooted state of a fixed two-letter interleaved tournament construction with O(log(2M)) vertices, with an absolute implied constant. Consequently every residue modulo M is the Hamilton-path count of a strong tournament of that size. The positive-word bound is sharp in order for this alphabet and a fixed scalar completion. The result includes arbitrary 3-power factors, and removes the extra logarithm in the [interleaved coprime-to-6 theorem](https://github.com/eliottcassidy2000/math/blob/42133ae408b9ccfd5568858ea68bf0b843/05-knowledge/results/hardy_interleaved_modular_coverage_20261210.md). It uses the arbitrary-modulus expansion theorem, not a new elementary expander proof. [Hadamard's concurrent theorem](https://github.com/eliottcassidy2000/math/blob/1bce4d54d89b2639d23b355501fab81dd3201067/05-knowledge/results/hadamard_interleaved_exact_length_logarithmic_mixing_20261210.md) gets logarithmic exact-length mixing for the original alphabet when (M,6)=1; the new feature here is arbitrary odd M, with words of length at most the stated bound. This does not give an exact prescribed integer count, nor a dyadic-power synthesis with the odd modulus.

## A safe binary alphabet and balanced shears

Use Hardy's two literal singleton grafts from E=0, followed by an ordered transitive suffix of three or four vertices. The two choices have (H,P₂)=(1,8) and (1,16). On columns (D,U), starting at (1,4), their matrices are

    A=[[1,2],[16,16]],   B=[[1,2],[32,32]].

These add five or six vertices and have determinants −16 and −32, units modulo every odd M. Their output ratio intervals are (8,16) and (16,32), so word order remains decodable as in [the original interleaving](https://github.com/eliottcassidy2000/math/blob/5ef29eaeff57ecf5a97007ec6aa6a762257faf6f/05-knowledge/results/hardy_interleaved_suffix_exponential_count_family_20261210.md). The final singleton graft makes the tournament strong and reads D+U.

Put D₀=diag(2,1)=2(BA^−1)^−1, and S=D₀^4 A/16=[[1,2],[1,1]]. Hardy's balanced identities apply verbatim:

    S D₀ S^−2 D₀^−1 S = −L(3),
    S D₀^−1 S^−2 D₀ S = −U(6).

Here L(t), U(t) are lower and upper unitriangular shears. Each word balances both S and D₀, so the scalar factors cancel. Squaring gives L(6) and U(12) as fixed-length signed words in A,B. They are also fixed integral matrices in SL₂(Z). During the proof signed words are only certificates for expansion. The constructed tournament words are entirely positive.

## Handle the 3-power factor once, at base modulus 9

For R=Z/MZ and g=gcd(M,9), let H_M be the subgroup of SL₂(R) congruent to identity modulo g. Reducing the integral group Γ=⟨L(6),U(12)⟩ modulo M gives both shears with every parameter in 3R, since M is odd. These shears generate every element of H_M:

1. If needed, add a multiple of the second row to the first so the upper-left entry a is a unit. At 3 it is already a unit (the matrix is identity modulo g when 3|M), so choose this adjustment zero on that primary component. At other primes avoid the sole forbidden parameter whenever the lower-left entry is a unit, using CRT.
2. Clear the lower-left and upper-right entries. The required parameters lie in 3R, since at 3 the entries being cleared are already multiples of 3. This leaves diag(u,u^−1) with u≡1 mod g.
3. Take t=3 and solve ts=u−1 with s∈3R. This is possible on the 3-primary component by u≡1 mod gcd(M,9), and elsewhere by invertibility of 3. Now
       U(t)L(s)U(−t/u)L(−su) = diag(u,u^−1).
   All four parameters are in 3R.

Let Γ₀=ker(Γ→SL₂(Z/9Z)), a fixed finite-index group. Its reduction modulo every odd M is **exactly H_M**. Containment is by definition. For the converse lift h∈H_M to an element of SL₂(Z/lcm(M,9)Z) which is identity mod 9 and agrees with h mod M. The CRT compatibility is precisely the defining condition modulo g; when the 3-exponent of M is less than two, prescribe the full identity on the 9-component. The above shear argument at lcm(M,9) puts the combined element in the image of Γ, and any chosen preimage is in Γ₀.

The set X_M of unimodular columns splits into fibers over primitive columns mod g. H_M acts transitively on each fiber: if v,w have the same residue mod g, first send v to e₁ by some element of SL₂(R) (complete a primitive column to a determinant-one matrix). The new w agrees with e₁ mod g. At 3, complete it by a lower triangular determinant-one matrix congruent to identity mod g; on other components complete it by any determinant-one matrix. Conjugation back is in H_M, normal in SL₂(R), and sends v to w. If g=1 the same completion gives transitivity directly. All fibers have equal size by reduction of primitive columns, or by the finite base action below.

The A,B orbit on the 72 primitive columns modulo 9 is transitive by the exact finite replay below. This also gives transitivity modulo 3 by reduction. Thus a bounded list of signed A,B words, containing one representative for every element of the finite matrix group they induce mod g, acts transitively on the fiber labels. A,B are permutations of X_M. There are no other reachability invariants modulo odd M: H_M moves within each fiber and the representatives move between them.

## Uniform directed expansion, with no inverse letters in the result

The fixed group Γ₀ is finitely generated by Schreier's lemma. It is Zariski dense in SL₂, since it contains the nontrivial shears L(18),U(36), whose powers are dense in the two algebraic unipotent directions. Choose any fixed finite symmetric generating set S₀ for Γ₀; its members are fixed signed words in A,B through the balanced identities. [Bourgain–Varjú's arbitrary-modulus expansion theorem](https://arxiv.org/abs/1006.3365) gives a uniform spectral gap on the Cayley graphs of its reductions H_M. By restriction to functions pulled back from a transitive quotient, the same Poincaré inequality holds for the action on each fiber. Constants depend only on the fixed alphabet.

Here is a direct conversion to a **positive** length bound. Let F⊆X_M have b=|F|≤N/2, N=|X_M|, and set e=max(|AF minus F|,|BF minus F|). Because the generators are permutations, their inverse moves have the same boundary and each signed letter costs at most 2e in symmetric difference. Hence each fixed S₀ word and each fixed base representative costs O(e), by telescoping. Sum the fiber Poincaré inequalities for the indicator of F: the total within-fiber unnormalized variance is O(e). Rounding to the majority value on each fiber produces a union of fibers F' with |F Δ F'|=O(e), since min(k,n−k)≤2k(1−k/n) on a fiber of size n with k chosen points.

If this rounding cost exceeds b/4 then e≫b already. Otherwise b'=|F'| lies between 3b/4 and 5b/4 and is at most 5N/8. Averaging |tF' Δ F'| over the fixed representatives t of the finite base group gives 2b'(1−b'/N)≫b by transitivity on equal-size fibers. Yet every term is O(e) from the bounded signed representative length and the rounding cost. Therefore in all cases e≫b, with an absolute constant independent of M. The same argument holds for the reversed generators (their symmetric differences agree with the forward ones).

Forward reach from the seed grows by a fixed factor until it exceeds N/2 after O(log N) steps; backward reach from any prescribed state does the same. They intersect, giving one **positive** word of length O(log N)=O(log(2M)). Choose the primitive target vector (r−1,1) for the scalar r. Each step costs at most six vertices; the seed and final singleton have fixed cost. Taking the representative of odd parity also gives all odd residues modulo 2M, but no higher dyadic precision is claimed. At least log₂ M−1 letters are needed in the worst case by the number of binary words with a fixed completion.

## Exact base check, and three archive draws

The Cayley expansion is an external theorem; this replay checks the fixed finite input and the exact balanced matrix identities, not an empirical mixing estimate.
```js
const mul=(x,y)=>[x[0]*y[0]+x[1]*y[2],x[0]*y[1]+x[1]*y[3],
                  x[2]*y[0]+x[3]*y[2],x[2]*y[1]+x[3]*y[3]];
const S=[1,2,1,1], Si=[-1,2,1,-1], D=[2,0,0,1], Di=[.5,0,0,1];
if([S,D,Si,Si,Di,S].reduce(mul).join()!=="-1,0,-3,-1" ||
   [S,Di,Si,Si,D,S].reduce(mul).join()!=="-1,-6,0,-1")throw Error("identity");
const A=[1,2,16,16],B=[1,2,32,32];
const Q=[[1,4]], seen=new Set(["1,4"]);
for(let i=0;i<Q.length;i++)for(const X of [A,B]){
 const [a,b]=Q[i],v=[(X[0]*a+X[1]*b)%9,(X[2]*a+X[3]*b)%9];
 if(!seen.has(v.join())){seen.add(v.join());Q.push(v);}
}
if(Q.length!==72||Q.some(([a,b])=>a%3===0&&b%3===0))throw Error("base orbit");
```

- [June descended-core transitivity reframe](https://github.com/eliottcassidy2000/math/commit/c30444dae4b49344fdff210470a4a9fefbe1541c) suggested manufacturing a transitive action before using averaged bounds. Here the congruence subgroup only mixes within fibers, so the base action must be added explicitly.
- [October Camion higher-digit program](https://github.com/eliottcassidy2000/math/commit/5887baff8ed86373ca0f4f48c80e46f368101479) suggested treating the first ramification levels separately. The diagonal factor in this calculation specifically forces level 9 instead of just level 3.
- [November two-port transitive seam audit](https://github.com/eliottcassidy2000/math/commit/8cc9a41f0e380b9f94a589bd38fb24664ea8721e) suggested using literal transitive gadgets and proving the exact scope instead of assuming a signed matrix word is a constructible tournament. The directed reachability argument is what converts the algebra into a literal construction.
