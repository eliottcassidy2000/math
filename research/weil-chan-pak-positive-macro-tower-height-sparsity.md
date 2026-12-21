# The all-residue Chan–Pak tower has only O(X^0.65) exact counts below X

The [marked tower](https://github.com/eliottcassidy2000/math/blob/0bfc6e1901c6428ae4ad631a5d9719ceecc3ba22/research/lagrange-chan-pak-marked-tower-all-moduli.md) realizes every compatible finite congruence using positive macros. For any **fixed finite set of seeds**, those same macros produce at most O(X^(13/20)) distinct exact heights ≤X. Thus these positive macro continuations alone cannot give every prime count; their numerical sparsity coexists with surjectivity modulo every modulus once the seed/bit-locking prefix is allowed to depend on the modulus. The result is about this grammar, not about the full Chan–Pak spectrum or the grammar with unbounded independent prefixes.

The physical macro with x=2^e, e≥2, sends (h,k) to (h+xk,2h+xk). At every rung after the first, k>h. All four fixed bit seeds in the all-residue proof already satisfy k>h. We use only h,k>0; the marked read k cannot be discarded in estimating one-step growth.

## Three-rung growth certificate

Measure the minimum h-growth in three consecutive macros x,y,z by inserting the smallest permitted initial ratio k/h=1; all updates have positive coefficients. The result is a factor at least
```
G(x,y,z) = 1 + x + 2y + xy + z(2+2x+2y+xy).
```
Put s=13/20. The entire triple alphabet has sum Σ G^−s <1. Here is an exact rational certificate: take the first 20 values x=4,…,2^21 per coordinate. Rounding each G^−s *up* to a multiple of 10^−9 gives a sum <0.9961. Outside the cube, use G≥xyz, a union bound on the three tails and q=2^−s<638/1000. The missing sum is bounded by 3(q²/(1−q))² q^22/(1−q)<0.000534. Thus the sum is <0.997.

For a continuation, split the word into triples and at most two trailing symbols. Multiplicative growth bounds h^−s by the product of the corresponding alphabet weights times the seed height^−s. The sum over words of the triple factors converges geometrically. The possible tails cost a finite factor at most 1+(Σ x^−s)+(Σ x^−s)², since each individual h-growth is at least x. Consequently Σ_words h(word)^−s is finite, and the number of words with height ≤X is O(X^s). This upper bounds distinct heights irrespective of collisions.

## Exact reversal of the marked state is not reversal of a scalar height

For the physical states in the modular construction, h is odd and v₂(k)=1. These properties persist. Given a successor (H,K), recover h=K−H and d=H−h. The last x is 2^(v₂(d)−1); then k=d/x. Thus distinct words from a fixed seed give distinct marked pairs (strict growth prevents a nonempty word from returning to the seed). The scalar forgets this exact reversibility. From seed (5,6), the first colliding height is **49,829**: exponent words (2,2,8) and (3,3,3,3) give marked k=49,994 and 54,906 respectively. Up to 10^8 there are 25,112 words and 25,069 heights. The replay enumerates the finite complete tree below the cutoff because every child is strictly larger.

The distinction is the one seen in the [ordinary automorphism marked retract](https://github.com/eliottcassidy2000/math/blob/3e0623e56f136ff0f37728b4561f2cfc7c8fe65a/research/collatz-automorphism-loop-stable-retract-and-affine-obstructions.md): there is a reversible register and a weaker scalar. It also complements the [one-feedback-vertex density ceiling](https://github.com/eliottcassidy2000/math/blob/c4d23750e44d9805930ccabe3f237edadfd694f4/research/chan-pak-single-feedback-vertex-distinct-density-ceiling.md), which gives a linear upper bound for a different family, and the [canonical transitive-module rigidification](https://github.com/eliottcassidy2000/math/blob/47f695b020584a0a2701d2c7187be029555fb0b4/research/weil-chan-pak-canonical-rigidification-marked-residue-profile.md), which preserves every marked residue but not exact height.

```js
const S=1000000000n, P=S**20n;
const A=Array.from({length:20},(_,i)=>1n<<BigInt(i+2));
let C=0n;
for(const x of A)for(const y of A)for(const z of A){
 const g=1n+x+2n*y+x*y+z*(2n+2n*x+2n*y+x*y);
 let u=BigInt(Math.ceil(Number(S)*Number(g)**(-.65)));
 while(u**20n*g**13n<P)u++;
 C+=u; // the comparison, not the floating initialization, certifies the bound
}
if(C>=996100000n||638n**20n*2n**13n<=1000n**20n)throw Error("alphabet");
const sizes=new Map(),marks=new Set();let words=0,first=Infinity;
function walk(h,k,w){
 const m=h+":"+k;if(marks.has(m))throw Error("marked collision");marks.add(m);
 words++;const a=sizes.get(h)??[];if(a.length)first=Math.min(first,h);
 sizes.set(h,[...a,[k,w]]);
 for(let e=2,x=4;h+x*k<=100000000;e++,x*=2)walk(h+x*k,2*h+x*k,[...w,e]);
}
walk(5,6,[]);
if(words!==25112||sizes.size!==25069||first!==49829)throw Error("tree");
console.log({words,heights:sizes.size,first,witness:sizes.get(first)});
```
