# A seam marked at every prime divisor has an exact phase count

Refine [the full exterior seam spectrum at odd modulus m>3](https://github.com/eliottcassidy2000/math/blob/f2f0f355b1b6c51ebccaf0edfadb9e19778208d5/research/gilbreath_admissible_interior_full_seam_spectrum_20261214.md) and the atlas's [two separate distance marks](https://github.com/eliottcassidy2000/abstract-structures/blob/7b5ec47293976feb6d445903166f0dcbf2d994bf/abstract-concepts/gilbreath-two-distance-rib-seam-loss.md). A **primitive collar** means both exterior half-gaps L and R are coprime to m, so they mark a boundary at every prime divisor of the modulus, not merely at m itself. This stronger request changes the no-reflection spectrum for all m divisible by 3, including m>3.

Fix an admissible inside word of positive multiples of odd m and a reduced starting prime phase a mod 2m. Write A for the last interior prime offset from the first, and D_L,D_R for the two full inner charges. For a signed target T (right meeting height minus left) put D=D_R−D_L+T and R=L+D. For sufficiently large L this gives two unreflected ribs and signed seam T. The exact admissible collar phases are counted by independent local factors below. In particular:

- If 3 does not divide m, every nonnegative seam height can be attained with arbitrarily hot primitive rims in the local model.
- If 3 divides m, the signed height must be T≡a mod 3. Either sign is available as a choice for an unsigned seam, so precisely the heights not divisible by 3 have arbitrarily hot unreflected primitive collars in the local model.
- For actual prime packets with 3|m, a primitive seam divisible by 3 requires a reflection on at least one side. If M is the largest inside half-gap and d_L,d_R are the circular distances of the primitive exterior gaps to mZ, the reflecting arm ends at most M−its distance. Thus a zero seam has common meeting height at most M−min(d_L,d_R).

Realizing a locally admissible prescribed hot collar on consecutive primes still uses the same conditional prime-tuple step as the original construction. The exclusions do not.

## Exact factors

At p^e dividing m, let u=a/2 mod p. At p the forbidden choices of L are {0,−D,u,−u−D}: the first two ensure primitivity, and the latter two ensure that the exterior prime positions −2L and A+2R (plus their prescribed start a) are nonzero modulo p. Hence the exact count modulo p is

    p−4 + 2·[D=−u] + [D=0] + [D=−2u],

and modulo p^e multiply by p^(e−1). Indeed the internal pairs {0,u} and {−D,−u−D} each have size 2, and their collisions are exactly the three displayed cases. At p=3 this leaves exactly one class when D=−u=a mod 3, and no classes otherwise. Since D_L,D_R are multiples of m, this is the signed condition on T.

At an odd prime p not dividing m, let B be the nonempty set of possible translations b for the inside prime offsets. A given L fails iff B is contained in {2L,−A−2L−2D}, the two additionally forbidden translations. Thus:
- |B|≥3: all p choices work;
- B={b}: p−2 choices, except p−1 if 2b=−A−2D;
- B={b₁,b₂}: all p choices, except p−2 if b₁+b₂=−A−2D.

The first case includes every prime bigger than the number of named positions. These counts are for possible L with *some* admissible translation, not a count weighting L by how many translations it permits. At 2 there is no constraint on the half-gap L. The Chinese remainder theorem multiplies the factors for the resulting finite wheel. For nonempty admissible factors the lifts can be taken arbitrarily large.

## Why a reflected rim is cool

At the first reflection the old value is below its inside sibling, which is at most M. The old value is at least d, its circular distance to mZ, because every inside update adds or subtracts a multiple of m. The reflected result is at most M−d. At every later step the sibling remains ≤M, the rim remains ≥d, and the difference remains ≤M−d. This proves the stated bound. It is sharp on actual consecutive primes 569,571,577,587: inside gap 3, primitive collars 1 and 5, meeting heights 2 and 2 after one reflection. Conversely, the actual consecutive primes 180907,180949,180959,181001 give primitive modulus-5 collars with half-gaps (21,5,21) and hot unreflected meeting (16,16). The modulus-9 witness in the original full-spectrum result has *nonprimitive* collars; there is no contradiction.

## Exhaustive local replay

```js
const mod=(x,p)=>((x%p)+p)%p;
for(const p of [3,5,7,11]){
 for(let a=1;a<p;a++)for(let D=0;D<p;D++){
  const u=mod(a*((p+1)>>1),p);
  let n=0;
  for(let L=0;L<p;L++)if([L,L+D,a-2*L,a+2*(L+D)].every(x=>mod(x,p)))n++;
  if(n!==p-4+2*(D===mod(-u,p))+(D===0)+(D===mod(-2*u,p)))throw Error([p,a,D]);
 }
 for(let c=0;c<p;c++)for(let mask=1;mask<(1<<p);mask++){
  const B=Array.from({length:p},(_,j)=>j).filter(j=>mask>>j&1);
  let n=0;for(let L=0;L<p;L++)if(B.some(b=>b!==mod(2*L,p)&&b!==mod(c-2*L,p)))n++;
  const want=B.length===1?p-2+(mod(2*B[0],p)===c):B.length===2?p-2*(mod(B[0]+B[1],p)===c):p;
  if(n!==want)throw Error([p,c,B]);
 }
}
function prime(v){if(v<2)return false;for(let d=2;d*d<=v;d++)if(v%d===0)return false;return true;}
for(const p of [[569,571,577,587],[180907,180949,180959,181001]]){
 const q=[];for(let x=p[0];x<=p.at(-1);x++)if(prime(x))q.push(x);
 if(q.join()!==p.join())throw Error(p);
}
```
