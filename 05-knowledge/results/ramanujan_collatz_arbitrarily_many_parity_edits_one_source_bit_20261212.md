# Arbitrarily many balanced Collatz parity edits can cost one source bit

**Result.** For every positive even K there is a pair of finite shortcut-Collatz parity words at Hamming distance K whose inverse binary strings, with **any common suffix**, differ in exactly one bit. The bit can always be chosen to be bit 1, counting from zero. For K≥4 the finite words have length K+3. There is also a two-source-bit construction attaining the largest possible balanced Hamming distance for every odd length ≥5.

The quantifier is a designed pair of prefixes, not a uniformly random prefix receiving a fixed mask. Thus this is not a counterpart to [the Rule 30 expected burst-cost lower bound](https://github.com/eliottcassidy2000/math/commit/fadaf47924ee22e5dcaaa771c059f7e48ec7fb09) under the same sampling law. It is a deterministic obstruction to a Hamming lower bound for the Collatz inverse code, complementing [the Haar damage result for one parity flip](https://github.com/eliottcassidy2000/math/commit/32d24c2fd808a1d54f669e1fa9de03540e1833e9).

## Three exact pair gates

Use T(x)=x/2 when even and (3x+1)/2 when odd. Write the two parity words in temporal order.

1. **Enter the alternating gate.** For h≥0, the pair (16h+1,16h+3) differs only at source bit 1. In four steps the words are 1010 and 1100, and the images are (9h+1,9h+2). The words have equal odd count and disagree twice.
2. **Repeat.** If u≡1 mod 4, the adjacent pair (u,u+1) follows words 10 and 01 in two steps. Its images are again adjacent, with smaller point (3u+1)/4. In the affine coordinate u−1 this is multiplication by 3/4. On (9h+1,9h+2) it sends h to 3h/4 while h is divisible by four.
3. **Close.** If u≡4 mod 8 the words of (u,u+1) for three steps are 001 and 100, and the pair merges at (3u+4)/8. This is two more discrepancies and one odd step on each path.

For r≥0 let c=3 if r is even and c=1 if r is odd, and choose h=c·4^r. Gate 2 repeats r times after gate 1, leaving smaller point u=9c·3^r+1≡4 mod 8. Gate 3 then closes. The length is L=2r+7, with K=2r+4 differences and equal odd counts. The two displayed sources are canonical residues in [0,2^L) and differ literally by XOR 2. Since they have the same odd count and the same terminal carry, the inverse affines give **the same upper variable for every common suffix**. Appending those upper bits does not alter the one-bit difference. For K=2 use residues 8 and 10 at length four (parities 0001 and 0100, merged at 2); again only bit 1 changes.

For the second construction skip gate 1 and start with (h+1,h+2), h=c·4^r as before. After r repeats the smaller point is c·3^r+1≡4 mod 8, so the closing gate works. For r≥1 the inputs differ at exactly two low bits. The word length is 2r+3 and there are 2r+2 disagreements. Equal odd counts force an even Hamming distance, so this attains the largest possible distance at every such odd length. These pairs need no inferred convergence property: they are explicit finite identities in the [Bernstein–Lagarias parity code](https://websites.umich.edu/~lagarias/doc/bernstein.pdf).

The replay checks 5,216 literal pairs at depths up to r=80, including 32 common upper variables per pair. The affine formulas establish the arbitrary-suffix assertion without sampling.

```js
const T=x=>x&1n?(3n*x+1n)/2n:x/2n;
function trace(x,L){let word="",k=0;for(let j=0;j<L;j++){word+=x&1n?"1":"0";k+=Number(x&1n);x=T(x);}return {word,k,x};}
let checks=0;for(let r=0;r<=80;r++){
 const c=r%2?1n:3n,h=c*4n**BigInt(r);
 for(const [a,b,L,H,mask] of [[h+1n,h+2n,2*r+3,2*r+2,r?3n:1n],[16n*h+1n,16n*h+3n,2*r+7,2*r+4,2n]]){
  for(let s=0;s<=31;s++){
   const add=BigInt(s)<<BigInt(L),A=trace(a+add,L),B=trace(b+add,L);
   if((a^b)!==mask||((a+add)^(b+add))!==mask||A.x!==B.x||A.k!==B.k||
      [...A.word].filter((x,i)=>x!==B.word[i]).length!==H)throw Error('burst');
   checks++;
  }
 }
}
for(let n=0;n<=31;n++){
 const add=16n*BigInt(n),A=trace(8n+add,4),B=trace(10n+add,4);
 if(A.x!==B.x||A.word!=="0001"||B.word!=="0100")throw Error('two');
 checks++;
}
console.log({checks});
```
