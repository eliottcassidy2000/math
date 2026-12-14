# The affine stabilizer of a guarded Pascal inverse

The [two-phase atlas note](https://github.com/eliottcassidy2000/abstract-structures/commit/8c3c73bd3c4f2dc6913a08e0b7d8785271b3b79c) isolates the right 4-cycle obstruction for a true quarter-spaced two-phase mask. Its displayed width parameter has an off-by-one: for the explicitly stated operator G=(1+z)^r the inverse exponent is P-r, not P-1-r. Here is an exact classification that also handles all other submask shapes. It extends the [width-nine argument](https://github.com/eliottcassidy2000/math/commit/3558b944003283fcd72956af2e6a0b28d0178c76) and is consistent with the [two-digit width result](https://github.com/eliottcassidy2000/math/commit/57eb9fb6).

Let P be a power of two, P/2<r<P, let b=P-r, g be the largest power of two dividing b, and Q=P/g. Pair two guarded comparison rails by i -> u i mod P independently inside each block, u odd.

**Exact criterion:** simultaneous weight-two contact tapes exist if and only if u=1 or -1 mod Q. In particular multiplier 3 works at every such width except r=3P/4. The true exception is repaired by the known 4-cycle permutation, or by the 8-block table at r=3. Consequently every width in this range admits a guarded two-rail density 1/2 upper bound for detection through five and fixed recovery through two. The matching lower bound is known for two-digit widths; no matching lower bound for wider Hamming support is asserted here.

## Inverse factor and the affine problem

A binomial z^s+z^(s+d) is divisible by (1+z)^r exactly when P divides d, since the multiplicity of its root at 1 is 2^v_2(d). Write d=lP. The finite inverse and its phase set are
```
f=z^s (1+z)^(P-r) (1+z^P+...+z^((l-1)P)),
phases(f)=s+S(b) mod P,  S(b)={i: every 1-bit of i occurs in b}.
```
These formulas use the full polynomial read, i.e. raw guards beyond each payload. After dividing phases by g within their common residue class, the necessary condition for simultaneous weight two is that multiplication by u sends S(a) to a translate of itself inside Z/Q, with a=b/g odd and 0<a<Q/2.

## Exact stabilizer

The submask set S(a) is invariant under reflection J(x)=a-x, since subtracting a submask from a complements its selected bits. It has no nonzero translation symmetry: any nonzero subgroup of Z/Q contains the antipode Q/2, and S(a) lies inside [0,a] shorter than half the circle.

Suppose an affine map T(x)=u x+c stabilizes S(a). Conjugating J by T and composing the resulting reflection with J gives the translation by (u-1)a+2c. It must vanish. Replacing T by J composed with T if necessary, take u=1 mod 4 (the case Q=4 already has only u=±1). Suppose u is not the identity multiplier mod Q. Write Q=2^H and t=v_2(u-1), so 2<=t<H. The relation 2c=-(u-1)a mod Q and oddness of a imply v_2(c)=t-1.

Choose n=2^(H-t). The geometric sum 1+u+...+u^(n-1) has valuation H-t: factor it into terms 1+u^(2^j), each of valuation one. Iterating T gives
```
T^n(x)-x = (1+u+...+u^(n-1)) ((u-1)x+c).
```
The second factor has valuation t-1 for every x. Thus T^n is translation by Q/2, impossible. This proves the only stabilizing slopes are ±1, and both are supplied by identity and reflection. This proof does not require a particular number or arrangement of the bits of a.

## Sufficiency and the off-by-one example

For u=1 mod Q use the single-block payload on g S(a); the block twist leaves it fixed. For u=-1 mod Q use g(1+S(a)); the image is g(Q-1-a+S(a)), a translated copy fitting in the block. Both payloads are weight-two inverses in either case. If neither slope is allowed, both nonzero inverse weights are positive even (evaluate at z=1) and not both two, so the sum is at least six. Since Q>=4, multiplier 3 fails exactly at Q=4, equivalently b=P/4. For P>=8 the bad pairs form an even number of 4-cycles. Pair the cycles and send the two opposite pairs of each source cycle into different destination cycles, bijectively, so no bad edge stays bad. At P=4 use the cited 8-block table.

For the displayed old family r=P-1-2^j, b=1+2^j. When j>=1 it is a four-phase mask {0,1,2^j,2^j+1}, not a pair; at j=0 it is a pair at separation 2. For instance P=16,r=11 has phases {0,1,4,5} and multiplier 3 works. Within that displayed family only r=6,P=8 fails for multiplier 3. If a width variable is instead used for the operator (1+z)^(r+1), the old two-phase formula is valid with that convention.

## Replay

The following enumerates 5,334 reduced affine cases through P=128. Since both phase sets contain zero before translation, any successful translate must send zero to one of the listed phases.
```js
let checks=0;
for(let P=4;P<=128;P*=2)for(let b=1;b<P/2;b++){
 let g=b&-b,Q=P/g;
 let S=Array.from({length:b+1},(_,i)=>i).filter(i=>(i&b)===i),T=new Set(S);
 for(let u=1;u<P;u+=2){
  let hit=S.some(c=>S.every(x=>T.has((u*x+c)%P)));
  if(hit!==([1,Q-1].includes(u%Q)))throw Error([P,b,u,hit]);
  checks++;
 }
}
console.log({checks});
```
