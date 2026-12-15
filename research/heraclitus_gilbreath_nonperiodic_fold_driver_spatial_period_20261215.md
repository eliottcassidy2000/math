# A reset makes the Gilbreath hole ledger periodic without a periodic driver

[Hadamard's bounded reflection register](https://github.com/eliottcassidy2000/math/blob/1f2d825a1b034113f7f0054d0f79344796e3f056/research/gilbreath-hole-ledger-bounded-reflection-register.md) gets eventual spatial periodicity when the fold driver itself repeats. Here a *finite* condition suffices: once the register has seen a rank-minimizing block of its allowed centers, every bounded continuation over those centers, even aperiodic, emits the same periodic spatial tail. There is also an exact converse for a universal guarantee.

## One finite reset and no further hypothesis on order

Keep the previous conventions: B is the ceiling in half-gap units, W_d is the hole bit at deficit d from that ceiling, and when B≥A the bounded register u(j)=W_(B−j), j=0,…,A, suffices. Positive allowed centers form S with maximum A and gcd g. A center a emits u(1),…,u(a) at ledger positions B+1,…,B+a, and sends u(j) to u(|j−a|). Zero centers can be ignored.

Let ρ_g(x)=min(r,2g−r) for r=x mod 2g. Write F_a(j)=|j−a|, and let P=F_(a₁)∘…∘F_(a_m) be the address map for a chronological register block (opposite to the order of point updates on a height). If s=Σ a_i, then
```
ρ_g(P(j))=ρ_g(j−s).
```
This is the [archived signed residue invariant](https://github.com/eliottcassidy2000/math/blob/51e26d2cdaddf78825035afa23d8b5e73a7845e4/research/hardy_gilbreath_fold_dihedral_residue_and_even_cap_20261214.md); a sign can be changed across an accumulated translation because s is a multiple of g. Every address map has at least g+1 image points. The [older selectable Euclidean construction](https://github.com/eliottcassidy2000/math/blob/51e26d2cdaddf78825035afa23d8b5e73a7845e4/research/gilbreath-two-driver-exact-euclidean-word-20261214.md) gives a point-update word with exactly g+1; reverse that physical word to get a reset for the register. We use the existing rank result, not a new gcd theorem for selectable height folds.

Suppose a block of rank g+1 occurs. Each folded-residue class occurs on [0,A], so P maps each class to a single address. Thus after the block the register has form u₀(j)=v(ρ_g(j)) for some arbitrary (g+1)-bit seed v; any phase s/g has merely reversed the seed if odd. Write B₀ for the ceiling at that moment and c for the total growth since then. For every later fold order the register is
```
u_c(j)=v(ρ_g(j−c)).
```
Indeed ρ_g(|j−a|−c)=ρ_g(j−a−c), using that c is a multiple of g. The next emitted bit at position B₀+c+i is v(ρ_g(i−c))=v(ρ_g(c+i)), because 2c≡0 mod 2g. So the entire appended word is the same word v(ρ_g(1)),v(ρ_g(2)),… for all continuations. Its period divides 2g and can be exactly 2g for an arbitrary initial register (choose the seed with a single 1 at 0). The frozen prefix does not change. In particular gcd one gives a two-phase spatial tail even if the future centers are an arbitrary nonperiodic sequence. In original gap units these two deficit parities are different modulo four.

## Converse for a uniform finite certificate

Suppose after some fixed block the emitted continuation must eventually have period dividing 2g for *every* initial register and *every* continuation. Test just (A,A,A,…). For any post-block register u, its emitted two-fold block is
```
u(1), …, u(A), u(A−1), …, u(0).
```
The block repeats from its start, since F_A is an involution. This is the symmetric word n↦u(ρ_A(n)). If it is eventually 2g-periodic, it is 2g-periodic everywhere, and symmetry n↦−n forces u to factor through ρ_g on [0,A]. Apply this to all binary initial registers. If two addresses j,j' with the same ρ_g had different images under the fixed block, the initial register that marks just one of those images would separate them. Therefore the block really collapses the folded-residue classes, and its rank is exactly g+1. For one particular ledger, duplicate bit values may create accidental periodicity before such a block. The converse is intentionally a universal one.

## Check and scope

Direct register computation on all 1,023 positive alphabets with maximum at most ten, using reversed Euclidean words and then 40 pseudorandom centers in each alphabet, matched 224,614 emitted coordinates against the folded-residue tail prediction. Per alphabet the compiler chooses a<A, first folds by a, sets M=max(a,A−a), and rewrites each remaining effective center e>M as A−e by the block A,e. Include A−a via A,a and remove zero. Repeat at the decreased cap. This is the cited selectable compiler run on a new address carrier.

For actual consecutive primes there is no known eventual bounded-center hypothesis, no proof of occurrence of a selected reset, and no guarantee the actual next gap hits the accepted parity even when a finite model has one. The theorem replaces periodic *external driving* by a finite marked reset certificate; it does not prove Gilbreath.
