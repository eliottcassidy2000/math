# Exact branching and endpoint counts in the same-prime Paley isogeny ladder

**Result.** Start with Hadamard's actual trace-2 curve at height K, with rational endomorphism ring O=Z[θ] and θ²=−m, m=(p−1)/2^(2K) odd. After d downward 2-isogenies, 1≤d≤K−2, there are exactly **2^d distinct quotient maps with the source fixed** (counted by kernel). There are also 2^d target F_p-isomorphism classes unless m=1, when source Gaussian units identify pairs and there are exactly **2^(d−1)**. Every target has endomorphism ring Z+2^d O and admits a Paley K4 card. No two distinct kernels become the same map even in the Gaussian case.

This complements [Hadamard's distinct-prime commuting grid](https://github.com/eliottcassidy2000/math/commit/39f6cf962972ad85fd5dd754dbcfec6e0d2b75da) and the [original same-prime ladder](https://github.com/eliottcassidy2000/math/commit/a369c02b5990a24ba5bc4871efc07f333d5da5cf): a change of direction at the same prime is usually not lost on forgetting the map, and the exact exception is a unit symmetry, not a commuting-square law.

## The marked counts

Let L be the 2-adic Tate lattice, F=I+2^K θ. On L/2L, θ is nonscalar by the endomorphism-ring argument in the ladder proof. Since θ² is odd, θ mod 2 is a nontrivial unipotent on the two-dimensional space. It fixes exactly one line. The other two lines lower the height, because replacing the lattice by L+Z₂ v/2 scales the first basis vector, turning the normalized Frobenius into a nonzero nilpotent at the new depth. The analogous calculation at each later descending vertex again leaves exactly two downward choices.

There is an equivalent direct description which proves the paths remain distinct. The admissible cyclic order-2^d kernels are the primitive lines modulo 2^d reducing to either of the two noninvariant lines. A primitive representative v of such a kernel makes (v,θv) a basis of L, since those vectors are independent modulo 2. At every prefix t≤d the new lattice is
    L_t = ⟨v/2^t, θv⟩,
and in this basis θ has matrix
    [ 0       −m·2^t ]
    [ 2^(−t)    0   ].
Thus the full rational height is exactly K−t and every primitive line in either allowed residue class gives a valid descending path. Each residue line has exactly 2^(d−1) lifts to a primitive line modulo 2^d. These paths already account for all 2^d descending choices. They can also be recovered from the final cyclic kernel by its unique subgroup of each lower order.

## Target endomorphisms and collisions

For α=a+bθ, preserving L_d at 2 is exactly a∈Z₂, b∈2^d Z₂ by the displayed matrix. Away from 2 the lattice is unchanged under the 2-power quotient, hence the target order is Z+2^d O. One can see that without an integrality assumption at unmarked primes: the pullback of a target endomorphism is in O[1/2] by composing with the dual isogeny and dividing by 2^d, and the 2-adic test selects precisely the stated suborder. Conversely each element of that suborder preserves the kernel and descends. The existence of the source order is as in [Waterhouse](https://archive.numdam.org/articles/10.24033/asens.1183/), as used in the ladder proof.

An F_p-isomorphism between two endpoints induces a rational quasi-endomorphism α of the source carrying L_d to L'_d; the maps and their inverses have denominators supported at 2. Now saturate both lattices by O⊗Z₂. Since (v,θv) is a basis,
    (O⊗Z₂)L_d = 2^(−d)L
for every admissible v. Saturation is preserved by α because the rational endomorphism algebra is commutative. So α preserves L at 2 in both directions. This makes α and α⁻¹ actual endomorphisms of the marked source: writing α=u/2^a with u integral, the lattice condition says u kills E[2^a], so u factors through [2^a]. Thus precisely the source automorphism group O× acts on the admissible kernels to give endpoint isomorphism classes. The converse follows by descending any source unit that carries one kernel to another.

The units are just ±1 if m>1, by a²+m b²=1. They fix each kernel as a subset, hence cause no identifications. If m=1 the extra unit θ generates the nontrivial action modulo ±1. It exchanges the two allowed residue lines, so the action is free and halves the number. In particular at p=193, m=3, the two depth-one maps have two nonisomorphic targets. At p=257, m=1, four depth-two maps have two nonisomorphic targets. All levels considered retain full rational 4-torsion: the same [Paley pole conversion](https://github.com/eliottcassidy2000/math/commit/dda5ed05431a1cd8a53052f7ada55400a9bed5f5) gives actual graph cards. These counts distinguish kernels, curves, and Paley cards; they do not count all branch-card presentations or construct an absolute shtuka.

## Replay

Checks 8,160 admissible cyclic lines modulo 2^d and the free Gaussian involution for all 510 lines in those Gaussian charts.

```js
let lines=0,unitPairs=0;
for(let m=1;m<=31;m+=2)for(let d=1;d<=8;d++){
 const N=2**d,mod=x=>(x%N+N)%N;
 const V=[...Array.from({length:N},(_,a)=>[1,a]),...Array.from({length:N/2},(_,a)=>[2*a,1])];
 const admissible=V.filter(([a,b])=>(a+b)%2===1);
 if(admissible.length!==N)throw Error('kernel count');
 for(const [a,b] of admissible){
  if((a*a+m*b*b)%2!==1)throw Error('not a cyclic basis');
  lines++;
  if(m===1){
   const w=[mod(-b),a];
   if(mod(a*w[1]-b*w[0])%2!==1)throw Error('unit fixed a kernel');
   unitPairs++;
  }
 }
}
console.log({lines,unitPairs});
```
