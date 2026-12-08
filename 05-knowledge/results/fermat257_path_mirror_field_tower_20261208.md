# The 257 paths split into a Fermat subline and a triangular chord board

The [ten-site extreme seam](ten_vertex_quartet_seam_recursion_20261208.md) is especially useful not because it is smallest (the [older census](../../01-canon/theorems/THM-4861-the-five-fermat-primes-are-hamiltonian-path-counts-of-tournaments-with-least-orders-3-4-6-8-11-a-vertex-transitive-tournament-has-a-prime-count-only-for-c3-and-fermat-primes-are-free-vertices-of-the-prime-square-sum-graph.md) already has order eight), but because every path except one comes with an actual eight-bit address. The constructions below generalize to Fermat *numbers*, independently of primality.

## 1. Reflect the physical tournament and read 17, 120, 136 and 137

In E_10 all arcs point forward except 9→0. The increasing path is the special point infinity. Every other path has the form
    S increasingly, 9, 0, complement(S) increasingly,
where S subsets the eight interior vertices. Reflect the labels i↦9−i and reverse the path. This is an involution beta on actual paths, because label reflection reverses all the arrows. On the eight interior bits beta is mirrored complement. Index the left half in increasing order and the right half in reflected order; complement the right-half word. The resulting two four-bit words (u,v) are simply **swapped** by beta.

- Diagonal pairs and infinity give 16+1=17 fixed paths, the previous Fermat rung. Concretely every reflected interior pair sends one vertex into each run.
- The nonfixed paths form binom(16,2)=120 pairs, with the exact address of an edge of K16. The number 120 here is not being identified with the binary icosahedral group.
- Thus the orbit count is 1+16+120=137. The non-special orbits index exactly the free chords of a fixed Hamiltonian spine on 18 vertices. With the half-words numbered 0,...,15, send the unordered multiset {u,v}, with u≤v, to chord (u,v+2). The diagonals give the sixteen span-2 chords. The off-diagonal 120 pairs give the longer chords; subtract one from the second endpoint to identify these with the old order-17 free-chord board.

That is a bijection with the **slots**, not with possible 18-site tilings or their path counts. It pins down a literal appearance of the neighboring bases 120 and 136 from the [digit-reversal work](anchored_prime_patterns_2184_reversal_1089_20261205/README.md): the 120 is the moving-pair sector and the extra 16 are the nonexceptional fixed paths. Its older arithmetic distinction remains separate: base 120 closes at the composite 121 and admits the digit flip, whereas base 136 closes at the prime 137 and does not.

For E_(2^r+2), r≥1, set Q=2^(2^(r−1)). The same construction gives F_r=Q²+1 paths, F_(r−1)=Q+1 fixed paths, Q(Q−1)/2 swapped pairs, and binom(Q+1,2)+1 total orbits. The chord board has order Q+2. This is the seam order of the *next* Fermat number precisely when 2^(r−1)=r+1, which holds only at r=3 for integers r≥1: check 1,2,3 directly, then the left side increases faster. So at 257 alone the reflection quotient supplies the chord sites of the very board that houses the next seam (18 vertices, 65537 paths). It does not itself yield those 65537 paths. The next rung's own mirror enumerates the chord slots of a 258-site board instead of the order-34 next seam.

## 2. A finite field that actually remembers the physical reflection

Identify the two four-bit words with F16 using any fixed F2-linear labeling. Choose theta in F256 with theta^16=theta+1 (relative trace one), and use the address
    w=u+(u+v)theta, with the special path at infinity.
Then w^16=v+(u+v)theta is exactly the swap of the two words. The 17 fixed paths are now **the projective subline P1(F16)**. The 120 off-subline conjugacy pairs are exactly the monic irreducible quadratics over F16 via their two roots. In multiplicative coordinates every nonzero w splits uniquely as a·b with a∈F16^× and b in the norm-one subgroup of order17; the intersection is trivial and the orders multiply to255. Reflection fixes a and sends b to b^(−1). This supplies the more refined **15 rows of 8 paired phases**. The fixed 0 and infinity complete the fifteen other fixed points to seventeen. Repeating the field norm split yields 255=3·5·17 in actual cyclic transport coordinates, not a coincidence of sizes.

This also gives a projective 257-step clock which *moves* the special path. Regard F65536 as a two-dimensional vector space over F256; its F256-lines are these 257 addresses. The cyclic quotient F65536^×/F256^× acts by multiplication, freely and transitively. Squaring conjugates its shift to the square of that shift, acts as doubling on the exponent mod257, and decomposes into 1 fixed address and 16 cycles of length16 (2^8=−1 mod257). This meets the [earlier cyclotomic doubling tower](fermat257_tower_sigma4_open_questions_20261028.md) on the nose, but **the physical reflection cannot normalize any regular cyclic 257-clock**. A permutation normalizing such a prime-size cycle is affine on its cyclic indexes; a nonidentity affine involution has only one fixed point, while beta has seventeen. Thus the two Frobenius readings are different transports on the same path set. Neither is a 257-cycle of automorphisms of the ten-site tournament: the 257-path rotation moves path addresses, not the ten vertices. In fact E_10 has trivial automorphism group (only the two pairs of equal scores could be moved, and swapping either pair reverses its internal arc).

## 3. A second clock does move only one actual seam bit

The earlier [Collatz modulo-257 affine clock](fermat257_tower_sigma4_open_questions_20261028.md) gives a different exact transport. Set
    x_j=(3^j−1)/2 mod257,  j=0,...,255.
Because 3^128=−1 mod257, these are the 256 points of the noncentral orbit of x→3x+1; the remaining address is the fixed point −1/2=128. Send x_j to the seam word j XOR (j>>1), the reflected binary Gray code, and 128 to the increasing path. Adding one to the exponent changes exactly one interior-vertex run assignment, even on the last-to-first step. This gives a cyclic schedule of reading every seam path by one local assignment change. It is not an arc flip in the tournament and it is not an integer Collatz trajectory. Even the mirror cannot be a symmetry of that cycle as a polygon: its restriction fixes sixteen seam paths, whereas a nonidentity reflection of a 256-cycle fixes at most two. This contrasts three genuinely distinct mechanisms: local Gray move, physical mirrored reversal, and projective translation moving the exceptional point.

## Exact replay

```js
const check=b=>{if(!b)throw Error("failed")};
const rev=x=>{let y=0;for(let i=0;i<8;i++)y=2*y+((x>>i)&1);return y;};
const seq=x=>[...Array.from({length:8},(_,i)=>i+1).filter(v=>x&(1<<(v-1))),9,0,
  ...Array.from({length:8},(_,i)=>i+1).filter(v=>!(x&(1<<(v-1))))];
const edge=(a,b)=>a===9&&b===0 || a<b&&!(a===0&&b===9);
let fixed=0, pairs=0, chords=new Set(), primes=[2,3,5,7,11,13];
for(let s=0;s<256;s++){
  let r=255^rev(s), p=seq(s);check(p.slice(1).every((b,i)=>edge(p[i],b)));
  check(p.slice().reverse().map(v=>9-v).join()===seq(r).join());
  const a=s&15,b=15^(rev(s)&15);
  check((r&15)===b&&(15^(rev(r)&15))===a);
  if(s===r)fixed++;else if(s<r)pairs++;
  if(s<=r)chords.add([Math.min(a,b),Math.max(a,b)+2].join(":"));
}
check(fixed===16&&pairs===120&&chords.size===136);
for(let i=0;i<18;i++)for(let j=i+2;j<18;j++)check(chords.has([i,j].join(":")));
check(primes.every(p=>257%p)&&primes.every(p=>137%p));
let x=0, residues=new Set();
for(let j=0;j<256;j++){
  residues.add(x);x=(3*x+1)%257;
  let k=(j+1)%256,b=(j^(j>>1))^(k^(k>>1));check(b!==0&&(b&(b-1))===0);
}
check(x===0&&residues.size===256&&!residues.has(128)&&(3*128+1)%257===128);
let e=1;for(let j=0;j<8;j++)e=e*2%257;check(e===256);
```
