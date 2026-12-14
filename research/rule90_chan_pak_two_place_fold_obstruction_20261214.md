# Rule 90 across two places: exact tournament ratios and a missing comparison mark

**Results.** Odd-prime-ending labels give Rule 90 exactly on a tilted lattice. Its signed 2-adic lift has a one-center correction at each dyadic time. Independently, ratios of Hamilton-path counts of **equal-order strong tournaments** are dense jointly in the positive reals and 2-adic units. Nevertheless the absolute-fold comparison cannot be glued continuously across a real tie with nontrivial 2-adic phase. On actual consecutive primes, two-gap folds already separate inputs with identical residues mod 64. These results neither prove Gilbreath nor realize the prescribed positive integer in the Chan–Pak conjecture.

## Rule 90 and the first nontrivial lift

Index odd primes from p_0=3 and put b_i=(p_i−1)/2 mod 2. The ordinary half-gap seed g_i=(p_(i+1)−p_i)/2 has parity b_i+b_(i+1). For nonnegative tapes write D(a)_i=|a_i−a_(i+1)|. The reduction of D^t g is (1+S)^(t+1)b, where S shifts i forward. To see literal Rule 90, place b_i at even lattice position 2i, with zeros at the odd positions. At time u, position 2i+u is the i-th entry of (1+S)^u b. The two raw positions in the 2^h-step read are its extreme ancestors, by Frobenius in characteristic two. This records **one bit** of each exact height, not the magnitude.

A multiplicative coordinate for that bit is the reduction of 5^a mod 8 for an integer a. On signed differences the update is R(u)_i=u_i/u_(i+1) on 1+4 Z_2. The map a↦5^a is a topological isomorphism Z_2→1+4 Z_2: v_2(5^(2^j)−1)=j+2 by repeated squaring, giving a bijection at every finite quotient. For d=2^h, h≥1, the same dyadic read mod 16 now becomes
```
R^d(u)_i ≡ u_i · u_(i+d/2)^2 · u_(i+d) (mod 16).
```
In exponents mod 4, (1−S)^d=1+2S^(d/2)+S^d; obtain it by squaring the previous identity, starting at d=2. The midpoint is a genuine carry, not a third endpoint in Rule 90. This calculation pertains to **signed** evolution. For absolute folds, each signed quotient can instead be inverted; this is invisible mod 8 but not mod 16.

## An equal-order, strong-tournament density theorem

Write H(T) for the number of directed Hamilton paths, and Q(T)=Σ_{A⊆V(T)} H(T[A]) H(T[V−A]) with H(empty)=1. These count ordered two-slot covers, allowing empty slots. Both H and Q multiply for ordinal joins: each path restricts to an ordered sequence of block paths. Use the [archived one-reversal/two-slot construction](https://github.com/eliottcassidy2000/math/blob/0c364a070980bc57be3d295b530a4e3f9ec758a7/05-knowledge/results/chanpak_tiling_viewpoint_20261123/STRONG-CRT.md) with singleton caps. Place a source, m≥1 singleton chain elements, T, and a sink in ordinal order, and reverse the source–sink arc to close the order. The result S_m(T) is strong: each interior vertex lies on a triangle with the two caps. No old Hamilton path could use the source–sink arc, since it had to visit the interior. New Hamilton paths use the reversed arc, split T between two ordered slots, and assign each chain vertex freely to either slot. Thus
```
H(S_m(T)) = H(T) + 2^m Q(T).
```
For a singleton, a directed 3-cycle C, and the four-vertex tournament J with only the extreme arc reversed, the (order,H,Q) triples are (1,1,2), (3,3,12), (4,5,32). For C, the two empty-slot contributions total 6 and the other six splits each contribute 1. For J, H=5 by the reversal formula with two interior singleton vertices. The two empty-slot contributions total 10, the one- and three-vertex slots total 16 (two triangular triples and two transitive triples), and the pair splits total 6.

Fix any odd residue u mod 2^k and a nonempty open positive-real interval I. Choose an ordinal-join core T_0 of copies of C,J whose H is u mod 2^k, and a transitive core U_0 of the same order (pad both if needed). This is possible because 5 generates the units congruent to 1 mod 4, and 3 switches the other coset; the cases k=1,2 follow directly. Put E=2^(k−1). On either side now insert blocks in pairs of **equal order**: C versus three singletons, or J versus four singletons, each repeated E times. The residues of both Hamilton counts are unchanged. The ratio of Q values can be multiplied independently by (3/2)^(E a) and 2^(E b) for integers a,b, interchanging which side receives each nontransitive block for a negative exponent. Since log(3/2)/log 2 is irrational by unique factorization, the resulting ratios of Q are dense on the positive real line. Choose one inside I, then use the same large m≥k on both sides. The ratio of H(S_m(T)) to H(S_m(U)) is in I for all sufficiently large m because it tends to Q(T)/Q(U), and its residue is u mod 2^k for every m≥k. This proves joint density, with equal orders arbitrarily large.

The [Chan–Pak statement, Conjecture 6.2](https://arxiv.org/html/2308.10214v2#S6.SS5) asks for exact odd **counts** except 7 and 21, not ratios or limits. Neither density nor the construction supplies exact realization on the prime lanes p and 7p. For example both 7 and 21 pass every local residue test.

## Why the real comparison cannot be dropped from the fold

Consider the joint ratio coordinate (x,u) in R_(>0)×Z_2^×. The factor corresponding to the absolute operation on a logarithmic coordinate is the identity when x>1 and inversion when x<1. On the diagonal subfamily x=5^(a−b), u=5^(a−b) in the two places, its output is the power 5^|a−b| in both places. At (1,u) the real ratio has the same limit from both sides, but the two 2-adic limits are u and u^(-1). By the equal-order density theorem, **both limits are witnessed by ratios of genuine equal-order strong tournaments**. They agree precisely at u²=1, i.e. u=±1. Off the tie the operation is continuous; at a tie with u=±1 the two-sided limits agree. At other ties even this natural marked local model cannot be glued after forgetting the comparison side. The example u=5 already splits mod 16: 5 versus 13.

This is a limited obstruction for the [marked integral Frobenius dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/ramified-frobenius/README.md), not a claim about existence or nonexistence of an absolute shtuka. It distinguishes retaining a sign/orientation flag from asking unmarked finite data to reconstruct it. The [earlier next-bit comparison formulas](https://github.com/eliottcassidy2000/math/blob/0c364a070980bc57be3d295b530a4e3f9ec758a7/05-knowledge/results/kaczynski_gilbreath_dyadic_merger_mod_four_20261214.md) similarly retain marked fold comparisons rather than inferring them from parity.

## No fixed raw 2-adic palette for local folds, conditionally on actual primes

Unconditionally, actual consecutive prime triples 619,631,641 and 3826007,3826019,3826157 have half-gap words (6,5) and (6,69), identical mod 64. The two local folded heights are 1 and 63, hence 1 and 3 mod 4. This is about a local row and does not put the height 63 on the prime-3 wall.

For every k≥2 there is an analogous **conditional actual-prime** statement from Dickson. Choose 3|m and m≡1 mod 2^k. Compare half-gap tapes (m,2m) and (m+3·2^k·D,2m), with D large enough that the first entry of the second exceeds 2m. They agree mod 2^k, whereas folded outputs are m and 3·2^k·D−m, so residues 1 and 3. For either tape the three prime offsets are all even and multiples of three; an odd prime >3 cannot be covered by three offsets. For each omitted offset between the extremes, use a separate auxiliary prime larger than the entire span and enforce compositeness there via CRT. The three proposed prime forms on the resulting progression are admissible: at an auxiliary prime none vanishes; at every other prime the original admissibility applies. Dickson would realize infinitely many occurrences of each tape on consecutive primes. The finite witness above does not require Dickson. This does not remove the need for **positive even** tolls at interior positions in the infinite prime wall.

## Exact finite prime replay

```js
function primeConflicts(){
 const L=5000000,A=new Uint8Array(L+1),seen=Array.from({length:7},()=>new Map()),found={};
 for(let p=2;p*p<=L;p++)if(!A[p])for(let j=p*p;j<=L;j+=p)A[j]=1;
 let p=-1,q=-1;
 for(let r=3;r<=L;r+=2)if(!A[r]){
   if(p>0){let a=(q-p)/2,b=(r-q)/2;if((a^b)&1)for(let k=2;k<=6;k++)if(!found[k]){
     const m=1<<k,u=((a%m)<<k)|(b%m),sign=a>b?1:-1,s=seen[k].get(u);
     if(s&&s.sign!==sign)found[k]=[s.ps,[p,q,r],s.ab,[a,b]];
     else if(!s)seen[k].set(u,{sign,ps:[p,q,r],ab:[a,b]});
   }}
   p=q;q=r;
 }
 return found;
}
const hits=primeConflicts();
if(JSON.stringify(hits[6])!==JSON.stringify([[619,631,641],[3826007,3826019,3826157],[6,5],[6,69]]))
  throw Error("missing consecutive-prime witness");
console.log(hits);
```
