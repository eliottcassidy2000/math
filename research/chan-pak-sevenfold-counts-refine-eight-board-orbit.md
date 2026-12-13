# The eight-state horn register must refine to 24 states for a sevenfold prime count

**PROVED in the seven-label Fano action.** The optimal eight-state relabeling register cannot carry a tournament with exactly `7p` Hamiltonian paths for an odd prime `p≠3`. Within that action at least 24 board states are necessary, and the bound is attained by an explicit pair for `p=827`. No universal Chan–Pak realization is asserted.

## The arithmetic price of keeping the full stabilizer

Use the seven nonzero vectors of F₂³ as named labels, and let `G=GL(3,2)` act on them and fix any additional spectator labels. The [eight-state horn register](https://github.com/eliottcassidy2000/math/blob/b7d86340f97f7462c21e2c2be9e7bdf8f086bb72/research/horned_exterior_minimal_tournament_state_orbit_20261213.md) is `G/B` for the Paley seven-tournament, where `B=C7⋊C3` is its 21-element stabilizer. The action on ordered directed Hamiltonian paths of any tournament by its stabilizer is free: fixing the path fixes every position. Thus for a tournament with `7p` such paths its stabilizer in G has order dividing both 168 and 7p. For an odd prime other than 3 the gcd is 7. The orbit length is therefore at least 24, even if one didn't require a sevenfold vertex symmetry in advance. Relabeling alone preserves the number of paths; the ratio is not a monodromy effect.

This gives an explicit quotient of registers `G/C7 → G/B`, with three refinements above each of the eight old board states. There is no G-equivariant section: a point with stabilizer B cannot be lifted to a point whose stabilizer has order 7. The factor three removed from the path-count divisibility becomes a factor three in the size of the register. This is a lower bound for this Fano action with fixed spectators, not a classification of all perfect actions on enlarged carriers.

## Sharp example, 827 and 5,789

Use the seven-label carousel `U` on Z/7 with winning differences `1,2,3`. A vertex stabilizer is trivial: its incoming and outgoing triples are each transitive, so fixing the vertex fixes both triples pointwise. Thus its automorphism group is exactly the translation group C7. These translations are the same as those in B in the Fano labeling by powers of a primitive element of F₈.

Take the four-label transitive seed `0→1→2→3` with all increasing arcs, except reverse the end chord to `3→0`. Replace 0 by U and keep 1,2,3 fixed. The marked seed has five Hamiltonian paths. A path enters U from outside only from 3, so it makes at most two maximal U-runs. There are exactly three two-run patterns:
```
U 1 2 3 U
U 1 3 U 2
U 2 3 U 1
```
Consequently `H(seed[U])=5H(U)+3P₂(U)`, where `P₂` counts ordered partitions into two nonempty directed paths, as in the [archived path-cover transfer](https://github.com/eliottcassidy2000/math/blob/8cdea163d01510c3e9b09b803aedd94955c90c66/05-knowledge/results/chanpak_moore_tandem_shell_transfer_20261201/CHAN-PAK.md). Exact subset DP gives `H(U)=175, P₂(U)=1638`, hence `H(seed[U])=5789=7·827`. The G-stabilizer is exactly C7 as the spectators add no constraints on that group. The unscaled prime is also attained: outgoing bitmasks `[256,173,297,353,271,81,23,381,98]` count 827 on nine labels. Trial division through 28 verifies primality. The corresponding ten-label masks are `[398,412,440,496,481,451,391,768,512,127]`.

## Which four-to-five threshold meets the quintic?

The [horn commutator tower](https://github.com/eliottcassidy2000/math/blob/0412643749664a8a9d49134d7a4bc6e17bbc90da/research/tournament-spectrum-alexander-horned-refinement-towers.md) reaches a nontrivial perfect group. Four permutation sheets cannot see a perfect group since S₄ is solvable; five can, via A₅. This matches the **generic** radicals obstruction: S₅ has the perfect derived group A₅, unlike S₄. It is a statement about allowed representations of the exterior group, not a numerical threshold on the embedding itself.

The [archived golden trace quintic](https://github.com/eliottcassidy2000/math/blob/d8d1b09d36896c02bb1744105d96c7a39294d7c4/05-knowledge/results/golden_quintic_recursive_colors_20261203/QUINTIC.md), `D₅(X)−3`, is different: its Galois group is `AGL₁(5)=C5⋊C4`, solvable even though all five roots are needed. A perfect loop group cannot give nontrivial monodromy in this *particular* five-root action. Moreover no quotient of G can be isomorphic to a nontrivial quotient of that affine group: G is perfect (as witnessed by the all-commutators replay in the eight-state note), while the affine group is solvable. Therefore any joint subgroup projecting onto both groups is the full product: the kernels on the two sides would otherwise define a common nontrivial quotient. In a full joint action the orbit on a board state and a golden root has size `8·5=40`, or `24·5=120` for the refined sevenfold-count board. There is no synchronized reduction of these state spaces by equating a quotient of their two actions.

There is still a literal arithmetic comparison. The trace polynomials transport marked root labels by multiplication of their exponent modulo 5. Passing from p to 7p (when p≠5) multiplies the transported label by 2, since `7≡2 mod 5`; two such formal steps act as negation, four restore the root labels. In this example `827≡2` and `5789≡4 mod 5`, giving the first two charts. The field is preserved in both charts, but the trace parameter changes. This does not assert that repeated sevenfold products are Hamiltonian counts. It tells the [golden ramified inverse tower](https://github.com/eliottcassidy2000/math/blob/b71ea8d931e57f53feaed7aa0740331ab9c29f77/05-knowledge/results/golden_quintic_ramified_transport_20261209/INVERSE_TOWER.md) which mark to retain: the transport of labels coprime to five is distinct from the genuinely ramified fivefold inverse step. It likewise leaves the prime-lane realization problem in [Chan–Pak](https://arxiv.org/abs/2308.10214) open.

## Exact replay

```js
const H = a => {
  const n=a.length, N=1<<n, dp=new Float64Array(n*N);
  for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;
  const h=Array(N).fill(0);
  for(let s=1;s<N;s++)for(let i=0;i<n;i++){
    const x=dp[s*n+i];
    h[s]+=x;
    for(let b=a[i]&~s;b&&x;b&=b-1){
      const t=b&-b;dp[(s|t)*n+31-Math.clz32(t)]+=x;
    }
  }
  return h;
};
const U=Array.from({length:7},(_,i)=>[1,2,3].reduce((r,s)=>r|1<<((i+s)%7),0));
const h=H(U);
const p2=h.slice(1,127).reduce((v,x,j)=>v+x*h[127^(j+1)],0);
if(h[127]!==175||p2!==1638)throw Error("payload");
if(H([256,173,297,353,271,81,23,381,98]).at(-1)!==827)throw Error("prime witness");
if(H([398,412,440,496,481,451,391,768,512,127]).at(-1)!==5789)throw Error("sevenfold witness");
```
