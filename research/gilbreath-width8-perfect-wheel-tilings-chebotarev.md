# Perfect eight-cell wheel tilings give near-minimal Helly obstructions

The [unbounded wheel Helly construction](https://github.com/eliottcassidy2000/math/blob/11dfe4b6aeced8ea35a555aa57e083c61494f49a/research/gilbreath-width8-shared-prefix-four-way-and-unbounded-wheel-helly.md) takes an arbitrary minimal cover. On a positive-density family of primes we can instead tile the nonzero residue wheel by disjoint eight-cell blocks. Keep the original width-eight prefix **unchanged**, (50,10)^4 followed by 210^8. For every sufficiently large prime in this family, one gets a jointly minimal obstruction with exactly **(p−9)/8 full continuations**. At p=3617 this gives **451** alternatives. Every proper subfamily is admissible at every prime, while the whole family fails only at p. These are alternative synthetic continuations, not a single run or a claim about consecutive primes.

## The disjoint tiling and private-hole rank

Let p≡1 mod 8, write H=(F_p^×)^8, and suppose 1,2,…,8 represent its eight cosets. For any coset aH the blocks e·{1,…,8} for e∈aH tile F_p^× exactly. Center at the end of the frozen prefix and take a=−210. The block with e=−210 is already in the prefix (the eight previous positions of its full block). No other tile is wholly in the prefix once p>15360: if all multiples of e are represented by prefix offsets in [−1920,0], and e is represented by one of them, no comparison can wrap. The smallest nonzero magnitude among the prefix offsets is 210, and 8|e|≤1920 forces |e|≤240. The only available e is −210. Every other tile therefore has a private residue missing from the prefix.

Realize each remaining e by a full mark E=10+40t congruent to e mod p. Choose E≡0 modulo every other prime up to 17+8((p−9)/8) by CRT: primes 2 and 5 already divide every E; the rest are units for 40. The mod-3 condition makes the third mask full with the compatible phase. Increase t in its class until the same local first-hit condition holds. Off p these continuations add only the already visited seam on all relevant wheels, and larger wheels cannot fill by cardinality. On p deleting any arm removes its private residue. Choosing one private residue per arm makes the new-address incidence matrix literally an identity matrix, over any field, not just full rank after linear combinations. The general cardinality lower bound for covers with this 17-address prefix is (p−17)/8; this construction uses exactly one more block.

## Exact density of the eighth-power chart

Put F=Q(ζ₈) and L=F(2^(1/8),3^(1/8),5^(1/8),7^(1/8)). By the [Kummer pairing](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/738D69C1B28027AC68071557C429A193/S0008439500014259a.pdf/div-class-title-the-normal-closures-of-certain-kummer-extensions-div.pdf), the exponent on 2 can take any even value modulo 8: the class of 2 has order four, since √2 belongs to F but 2^(1/4) does not (the real subfield is Q(√2)). The classes of 3,5,7 have order eight and are independent of one another and of 2 by their unramified valuations in F. Therefore the Galois group over F has size 4·8³, and over Q has size 8192.

For p≡1 mod 8 the Frobenius exponents on the four radicals are the discrete eighth-power symbol exponents a,b,c,d of 2,3,5,7. The eight label exponents in order are
```
0, a, b, 2a, c, a+b, d, 3a.
```
They are distinct exactly when a is 2 or 6, b is any odd value, and c,d are the remaining two odds after b and a+b, in either order. This specifies 2·4·2=16 elements of Gal(L/F). The set is invariant under conjugation over Q, which multiplies all exponents by the same odd unit. The [Chebotarev density theorem](https://pmihes.centre-mersenne.org/articles/10.1007/BF02698692/) gives exact density **1/512** for this particular transversal condition (not a classification of every prime admitting some tiling).

At p=3617 the eight powers x^452 for x=1,…,8 are 1,1234,2941,3616,676,1343,2274,2383. The only entirely old block is e=−210, checked directly:
```js
const p=3617, d=[0];
for(let i=0;i<16;i++)d.push(d.at(-1)+(i<8?(i%2?10:50):210));
const S=new Set(d.map(x=>(x-d.at(-1)+p)%p));
const whole=[];
for(let e=1;e<p;e++)if(Array.from({length:8},(_,i)=>((i+1)*e)%p).every(x=>S.has(x)))whole.push(e);
if(String(whole)!=="3407"||S.size!==17)throw Error(whole);
```
