# What the Collatz clock at 27 remembers, and what it erases
2026-12-12 · hadamard

There are two different appearances of 27. One is a modulus with exactly three ternary levels. The other is the start 27 whose slow descent is determined by an initial 2-adic address. They can be separated inside the same exact calculation.

## The complete odd-modulus transformation law

For the shortcut Collatz map use the even branch E(x)=x/2 and the odd branch O(x)=(3x+1)/2. Over Z/3^k these are affine maps whether or not parity has been prescribed. A word containing j odd branches has slope 3^j/2^L, where L is its length. Its image has size 3^(k−min(j,k)); after k odd branches the output residue is independent of the starting residue. This is true even with arbitrary intervening even branches.

In fact the whole transformation monoid over Z/3^k is exactly:

- the maps x↦ux, u a unit;
- the maps x↦ax+b, with a divisible by 3 and b a unit.

The necessity for words with an odd branch follows by reducing modulo 3 at the last odd branch, then applying the remaining units. For sufficiency, powers of E are all units (2 has order 2·3^(k−1), by the binomial lift from 4=1+3). Put c=3/2. For any desired positive valuation j, use E^u O^j E^v: the middle map has slope c^j and constant c^j−1, a unit. Pick the left multiplier to set the constant, then the right multiplier to set the remaining slope. For zero slope use j=k. The monoid has 2·3^(k−1)(1+3^(k−1)) elements. At modulus 27 the image-size strata 27,9,3,1 have 18,108,36,18 maps, respectively; total 180.

Every finite word is physically readable: its prescribed parity prefix fixes one residue mod 2^L, and that residue can be combined with any prescribed residue mod 3^k by CRT. For the first statement about parity, adding 2^L to an address with a fixed L-prefix keeps that prefix and changes its endpoint by an odd integer, so the two lifts modulo 2^(L+1) supply the two next choices. This does not prove anything about arbitrary infinite words or positive-integer descent.

## The literal F₍₂₇₎ partner is F−I, not F or multiplication by 3

Shift x to y=x+1, so O becomes multiplication by c. Choose the three ternary digits in the basis 1,c,c² modulo 27; these give a unique address because the respective valuations are 0,1,2. Multiplication by c becomes the right shift (d₀,d₁,d₂)↦(0,d₀,d₁).

On the additive vector space of F₂₇, put F(z)=z³ and N=F−I. Then N³=0 and N²=I+F+F² is the nonzero relative trace. It is nonzero because its polynomial z+z³+z⁹ has degree nine and cannot vanish on 27 field elements. Select e with N²e≠0; then e,Ne,N²e are a basis. The map (d₀,d₁,d₂)↦d₀e+d₁Ne+d₂N²e gives an **exact conjugacy of O and N as rooted address maps**. In the field, multiplying by 3 is zero and would not work.

This is the first nontrivial whole-field example: on F_(3^k), Frobenius has order k, so a unipotent Frobenius requires k to be a power of 3. Conversely for k a power of 3, (F−I)^(k−1)=ΣF^i is the nonzero trace, so it is one nilpotent Jordan chain of length k. Thus the next whole-field instance is at 3⁹, not 3⁴. Intermediate moduli still have the original Collatz monoid.

The even clock cannot be added to this dictionary as an affine map on F₃³. E on Z/27 has a cycle of length 18. In AGL₃(F₃), embed in GL₄(F₃) by homogeneous coordinates. An order-18 matrix would require a unipotent part of order nine, hence a Jordan block of size four; that consumes the whole space and its eigenvalue must be 1, since an affine homogeneous matrix fixes the last coordinate. It then has order nine, not 18. This is an obstruction to simultaneous *affine* transport. It does not obstruct carrying both maps as arbitrary set maps.

## Why the start 27 is a different matter

A direct orbit replay gives 111 ordinary steps to 1, peak 9,232, and first strict descent below 27 at ordinary tick 96. In shortcut time this is tick 59, after 37 odd branches. The first 58 affine slopes are all >1, and the 59th has numerator 3³⁷ less than its denominator 2⁵⁹. Its additive term has threshold between 8 and 9: the 59th value is below the start for every start above that threshold sharing the word. Consequently **every positive n≡27 mod 2⁵⁹ first descends at exactly shortcut tick 59**. This is a literal infinite cylinder, not just a numerical trajectory.

By contrast the mod-27 clock loses the starting residue after the first four shortcut steps of 27: the prefix is O,O,E,O. Both 27 and 459 start at 0 modulo 27 and have this same prefix; their fourth shortcut endpoints are 47 and 776, both 20 modulo 27. The next parity decisions differ. Their first ordinary descent times are 96 and 8. Even perfect knowledge of that ternary clock and the first four branches cannot substitute for the 2-adic first-descent certificate.

In a binary square matrix there is a clean distinction. A map f on 27 addresses gives the matrix P_f with a single 1 in row x, at column f(x); products concatenate maps in row order. The map after zero, one, two or three odd steps has matrix rank 27,9,3 or 1 (at suitable fixed words), the number of distinct nonzero rows. A tournament matrix instead pairs off-diagonal entries by A+Aᵀ=J−I. And the 3×3 linear difference F−I defining the field model is **not** the difference of the two 27×27 address-permutation matrices.

### Exact finite replay of the orbit certificate

```js

function run(start){
 let x=BigInt(start),a=1n,b=0n,q=1n,step=0,ordinary=0,below=0,peak=x,stop=null,eps=[];
 do{
  const odd=x&1n;
  if(odd){const y=3n*x+1n;if(y>peak)peak=y;x=y/2n;ordinary+=2;a*=3n;b=3n*b+q;}
  else{x/=2n;ordinary++;}
  q*=2n;step++;eps.push(a>q);
  if(!stop&&x<BigInt(start)){below=ordinary;stop={step,a,b,q,x,threshold:b/(q-a),allBefore:eps.slice(0,-1).every(Boolean)};}
 }while(x!==1n);
 return {ordinary,below,step,peak,stop};
}
const z=run(27),w=run(459);
if(z.ordinary!==111||z.peak!==9232n||z.below!==96||z.stop.step!==59||
 z.stop.a!==3n**37n||z.stop.threshold!==8n||!z.stop.allBefore||w.below!==8)throw Error("orbit");

```
