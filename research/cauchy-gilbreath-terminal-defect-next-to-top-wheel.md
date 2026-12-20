# A terminal defect can double the depth beyond the top-height wheel

Compare [the exact top-height cutoff](https://github.com/eliottcassidy2000/math/blob/9a91907237de88178bfe6ede4f3369beab9987d1/research/cauchy-gilbreath-fixed-cap-top-height-exact-wheel.md) and [Neményi's beyond-one-loss flank construction](https://github.com/eliottcassidy2000/math/blob/fe389df29ef3612a87b9ab1fbc8404c7fe98b5d5/research/nemenyi-gilbreath-marked-loss-independent-flank-exact-replay.md). For 3 dividing H≥3, add a marked terminal gap to the two-run word:
```
W = H^a, 1, H^b, H−1;     n=a+b+1.
```
Its apex is H−2 if a & n=a and is 1 otherwise (these coincide at H=3).

**Why.** Complement all coordinates by H, which does not change any positive-depth difference. The two nonzero inputs now are A=H−1 at index a and 1 at index n. The triangle strictly left of the right edge is exclusively 0 or A. Hence the entire right boundary is a composition of identities and the reflection x↦A−x. Replacing the initial boundary value 1 by 0 makes the whole triangle binary scaled by A; the last value is then A exactly when (n choose a) is odd. The two possible reflected boundary values from starting at 1 are therefore 1 and A−1. This uses the causal edge from the [exact buffer theorem](https://github.com/eliottcassidy2000/math/blob/aa61c190cef2fe9714f9f0cb22edcb6eb178f25d/research/cauchy-gilbreath-edge-memory-exact-no-wall.md) without claiming a general solution for two interior defects.

## Exact residue check

For p|H the new terminal step returns from x+1 to x and leaves p−2 starting phases. For an odd p not dividing H, scale by H inverse, let h in [1,p−1] be that inverse, and let x be the residue just before the unit gap. Then
```
a+1≤x≤p−1,       1≤(x+h mod p)≤p−1−b,
x ≠ p−1−b.
```
The first two checks enforce the original two runs. The last check comes from the terminal step (scaled increment 1−h), which puts the endpoint at x+b+1. Thus checking the splice only removes one named start from the previous union of at most two intervals; nothing needs to be re-sieved inside either flank. This counts all local starts, including when the removed site was already unavailable. For p=2 the ordinary gaps are all even and impose no restriction beyond odd starting primes.

## Exact depth-seven case

If 3|H and 5 does not divide H, both a,b≤3 from the mod-5 runs, so n≤7 in this family. Depth 7 forces a=b=3, and a & n=a holds. The mod-5 check forces h=2, i.e. H≡3 mod 5. Mod 7 accepts every H except H≡1 mod 7; all larger primes exceed the site count 9. Thus the six classes H≡3,18,33,48,63,93 mod 105 are precisely the admissible classes for this word at depth 7. For H=18 this gives depth 7 and height 16 while height 17 has last admissible depth 3. The ordinary offsets are twice [0,18,36,54,55,73,91,109,126]. This is an all-prime-admissible template, not an observed consecutive-prime block; Dickson plus individual CRT guards would give such blocks.

```js
const classes=[];
for(let H=3;H<105;H+=3)if(H%5){
 let y=0,o=[0],w=[H,H,H,1,H,H,H,H-1];
 for(const g of w)o.push(y+=g);
 const yes=[3,5,7].every(p=>new Set(o.map(x=>x%p)).size<p);
 if(yes)classes.push(H);
 while(w.length>1)w=w.slice(1).map((v,i)=>Math.abs(v-w[i]));
 if(w[0]!==H-2)throw Error(H);
}
if(classes.join()!=="3,18,33,48,63,93")throw Error(classes);
```
