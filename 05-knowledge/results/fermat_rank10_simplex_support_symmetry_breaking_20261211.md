# A symmetric 66-frequency support needs a marked weight

December 11, 2026. [Shannon's 66-point repair](https://github.com/eliottcassidy2000/math/commit/551412ba6f1f1e450e242918b3b5ae7aeb17fdff) for the 496-point rank-ten word has more symmetry as a set than its integer weights can possibly have. Its exterior support is the complete set of **pairs of twelve letters** in a ten-dimensional quotient. Full permutation symmetry is impossible for any valid weight on that support. Marking just **one letter** is enough, and gives a five-weight certificate.

This is a distinction between symmetry of the visible support and symmetry of the integral lift, not an improvement of the unrestricted [63,66] cost interval. [Shannon's later exchange bound](https://github.com/eliottcassidy2000/math/commit/84343b33a3ad14ed4fe07d44785489ec00bed816) independently gives the stronger statement that the same support cannot be improved by small exchanges.

## Pair model and the smallest mark

Let V be the even subsets of a 12-element set, modulo taking complements, with addition given by symmetric difference. It is ten-dimensional. The bilinear form is B(A,B)=|A∩B| mod 2 and the quadratic form Q(A)=|A|/2 mod 2. These descend, since complementing an even set changes the quadratic by an even integer and contributes zero to the pairing. The polar form of Q is B and is nondegenerate. The least representative sizes are 0,2,4,6 and their populations are 1,66,495,462. Let h=1+Q. Its odd support consists of sizes 0 and 4, with 496 points; the 66 repair points are exactly the size-2 classes.

To see the connection to the original ten-bit witness, append the parity bit and a 0 to a ten-bit vector x, obtaining an even representative. Its Q is binom(wt(x),2)+wt(x) modulo 2. Translating x by the all-ones vector switches 1+Q to Shannon's quadratic and carries the two pair representatives (weights 2 and 10 in eleven bits) onto the original exterior Hamming layers 0,1,8,9.

Now mark the twelfth letter and choose the representative omitting it, an even subset of eleven letters. Define w by its even representative size:
     
    size:  0   2   4  6  8  10
    w:   157  62  15  0  1   2
     
Its parity is h, and only sizes 2 and 10 carry exterior weights. Those are the 55 pairs avoiding the mark and the 11 that meet it, respectively. The lift is invariant under the stabilizer S₁₁ of the mark. The Walsh values at character representative sizes 0,2,4,6,8,10 are respectively 8704,1280,0,0,256,3584, all divisible by 256. To check directly, at size k contract the table against coefficients of (1+z)^(11−k)(1−z)^k. The pairing used here identifies characters with V, so this checks every character, not just any chosen physical coordinate system.

## Why the full symmetry cannot lift

A weight invariant under S₁₂ (or even its alternating subgroup) is constant on the four least-size shells. Its four weights must be a,b,c,0, with c odd, since the size-6 shell is outside the desired repair support. Character shell 2 gives (1,26,15,−42), shell 4 gives (1,2,−17,14), and shell 6 gives (1,−6,15,−10). These are the ordinary twelve-letter coefficients, with the coefficient at size 6 halved to identify complementary pairs. The difference between the shell-2 and shell-6 Walsh values is 32b, so b is divisible by 8. The difference between shell 6 and shell 4 is −8b+32c, so b≡4c mod 32. This contradicts the oddness of c.

Thus merely averaging an integer lift over the support symmetry cannot be replaced by an equally symmetric integer solution. Among coordinate markings that fix letters, zero marks cannot work and one mark suffices.

## Exact replay

```js
const pop=x=>{let k=0;for(;x;x&=x-1)k++;return k;};
const V=Array.from({length:2048},(_,x)=>x).filter(x=>!(pop(x)%2));
const w=[157,0,62,0,15,0,0,0,1,0,2];
const h=x=>1-pop(x)/2%2;
const S=V.filter(x=>!h(x)&&w[pop(x)]);
if(S.length!==66||V.filter(h).length!==496||V.some(x=>(w[pop(x)]&1)!==h(x)))throw Error("support");
const W=V.map(y=>V.reduce((s,x)=>s+(pop(x&y)%2?-w[pop(x)]:w[pop(x)]),0));
if(W.some((a,y)=>a!==[8704,1280,0,0,256,3584][pop(V[y])/2]||a%256))throw Error("Walsh");
if((32*4)%256===0)throw Error("contrast");
```
