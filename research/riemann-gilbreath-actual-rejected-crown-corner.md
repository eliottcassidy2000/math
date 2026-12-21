# A rejected crown corner on actual consecutive primes

Extend [Nemenyi's first five million roots](https://github.com/eliottcassidy2000/math/blob/fd3f84ea3240c9d50fc948160839e109b9be0b93/research/nemenyi-gilbreath-cap-six-hexagon-actual-prime-corner.md) to the first 100 million odd roots in the named wheel phase 271 mod 1155. The new exact corner is root **224,845,326,361**, at index 97,335,639, with actual consecutive-prime offsets

```
0 6 10 18 28 40 42 52 60 66 78
```

Its half-gaps are `3245615436` and fourth row `131111`. Its third label, half-gap 3 minus half-gap 6 modulo 3, is 0. This is the rejected center corner, unlike the previously found accepted corner at 2,420,506,051, which reads `111111` and has label 2. The two original blocks are not an occurrence of the whole hexagon.

The new scan includes 5,000,000 ≤ j < 100,000,000 in r=271+2310j, ending at 230,999,997,961. In addition to the new exact hit, three distinct roots in this extension contain all selected sites of one or more named tapes but have an extra intervening prime. At 27,608,732,191 the extra site is different for three prescribed corners; at 176,180,951,371 it is different for another three. Their actual fourth rows both read `0011111`. At 28,818,853,411 the extra offset 76 changes the row to `1111100`.

## Independent primality and adjacency certificate

The code below checks every integer in all four intervals by exhaustive trial division. The indexed sieve in the linked note can also replay the range: use blocks of indices rather than an array of length 100 million.

```js
function prime(n){if(n<2||n%2===0)return n===2;
 for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;return true;}
const wants=[[27608732191,[0,6,10,18,22,28,36,46,52,60,66,78],"32423453436","0011111"],[176180951371,[0,6,10,18,22,28,40,46,52,60,66,78],"32423633436","0011111"],[224845326361,[0,6,10,18,28,40,42,52,60,66,78],"3245615436","131111"],[28818853411,[0,6,18,22,28,40,46,52,60,66,76,78],"36236334351","1111100"]];
for(const [r,A,w,o] of wants){
 const full=Array.from({length:79},(_,i)=>i).filter(t=>prime(r+t));
 if(full.join()!==A.join())throw Error("adjacency");
 let a=full.slice(1).map((t,j)=>(t-full[j])/2);
 if(a.join("")!==w)throw Error("half gaps");
 for(let i=0;i<4;i++)a=a.slice(1).map((t,j)=>Math.abs(t-a[j]));
 if(a.join("")!==o)throw Error("fourth row");
}
```

This is an unconditional prime-tape example of a rejected fixed-span computation, not a counterexample to Gilbreath's conjecture, which concerns a specific left boundary starting at 2.
