# A frozen mod-13 mark excludes the landing-13 chord on the published pin-12 ray

The [length-54 witnesses](https://github.com/eliottcassidy2000/math/blob/c1102159e720036accb9667e9557462f473747b5/research/collatz-first-thirteen-sharp-length-54-square-source-witnesses.md) include one explicitly listed pin-12 Pell ray, for the second inverse word. Its initial Pell pair is (8731230768,819582413). Both entries are divisible by 13, so every Pell power retains that factor in both coordinates; no exponent-period computation is needed. In particular q=X/2²⁷ is zero mod 13 and the seed x=(32q²−85)/113 is 5 mod 13.

On the pin-12 path the first 13 parity bits are 1101101101011. The affine formula for their landing is (19683x+44143)/8192, so the chord from the original seed is (27875x+44143)/8192. Substitution x≡5 mod13 gives the chord **5 mod 13**, a nonsquare. Thus this entire length-54 ray has a square source and a square chord at landing 5, but never a square chord at landing 13. In fact every seed on that 13-step prefix with a square landing-5 chord whose root is divisible by 13 is excluded, independently of the inverse word. This does not exclude other pin-12 rays or other 54-step words.

```js
const B=["8731230768","819582413"].map(BigInt);
if(B.some(a=>a%13n))throw Error("mark");
const w="1101101101011";let U=1n,C=0n;
for(let i=0;i<13;i++)if(w[i]==="1"){U*=3n;C=3n*C+(1n<<BigInt(i));}
if(U!==19683n||C!==44143n||(113n*5n+85n)%13n||
 ((U+8192n)*5n+C-8192n*5n)%13n||
 Array.from({length:13},(_,j)=>j*j%13).includes(5))throw Error("chord");
```
