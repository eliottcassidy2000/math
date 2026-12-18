# Four more sharp actual-prime state widths by choosing the common suffix

The [zero-suffix replay through width six](https://github.com/eliottcassidy2000/math/blob/c8ad2df8b316d8c84adc4b3fbb6e805ab040aafb/research/gilbreath-actual-prime-stencils-sharp-memory-through-width-six.md) can use any common suffix, not just zero. The difference of two binary linear-stencil output histories cancels the common future exactly. At full lookahead, if their w-bit past buffers differ, the last differing bit contributes at its last possible output through the lowest tap. At that step no earlier difference remains. The next w outputs therefore distinguish all 2^w buffers, for any fixed common future of w bits. For a stationary transducer that must be correct from the start with no auxiliary clock, the resulting actual-prime state bound is sharp: a w-bit shift register supplies the matching upper bound.

Scanning the true half-gap parity tape of consecutive odd primes gives the **earliest complete common-suffix bank** at each width:

| Width | Earliest terminal prime | Common future (in arrival order) | Forced states |
|---:|---:|:---|---:|
| 1 | 13 | `1` | 2 |
| 2 | 107 | `10` | 4 |
| 3 | 691 | `010` | 8 |
| 4 | 3533 | `1110` | 16 |
| 5 | 16927 | `10111` | 32 |
| 6 | 133571 | `101100` | 64 |
| 7 | 523333 | `1111011` | 128 |
| 8 | 2664089 | `11111111` | 256 |
| 9 | 19404443 | `111100101` | 512 |
| 10 | 85601371 | `1011101111` | 1024 |

In particular width ten already needs **1,024 states by prime 85,601,371**. At width six, allowing the read bank to choose its common suffix uses just the prefix through 133,571 instead of 2,273,963. At width eight the all-zero suffix is still missing one of the 256 buffers through 100 million, even though all ones completes the bank by 2,664,089. At widths nine and ten the zero-suffix counts are only 466 and 464. These are earliest prefixes for this particular common-suffix certification method, not necessarily earliest rejection of every smaller candidate machine.

The [marked deck](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-row-deck-completion/archive-notes.md) is a shared future with all possible pasts, the [local read card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) supplies cancellation, and [prime-gap admissibility](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/prime-gap-admissibility/archive-notes.md) keeps the census on true consecutive primes rather than planted modular words. Nothing here assumes every finite residue pattern occurs arbitrarily late, or estimates Gilbreath heights.

## Exact odd-prime sieve and rolling read

```js
const N=100000000,P=new Uint8Array((N>>1)+1);
for(let p=3;p*p<=N;p+=2)if(!P[p>>1])for(let j=p*p;j<=N;j+=2*p)P[j>>1]=1;
const Q=Array.from({length:10},(_,k)=>{const w=k+1,S=1<<w;return {w,S,B:new Uint32Array(S*S),C:new Uint16Array(S),v:0,any:null,zero:null};});
let p0=3,i=0;
for(let p=5;p<=N;p+=2)if(!P[p>>1]){
 const bit=((p-p0)>>1)&1;p0=p;i++;
 for(const q of Q){
  const {w,S,B,C}=q, mask=S-1;
  if(q.any&&q.zero)continue;
  const v=q.v=((q.v<<1)|bit)&(S*S-1);
  if(i<2*w||B[v])continue;
  B[v]=p;const l=v&mask;
  if(++C[l]===S){if(!q.any)q.any=[p,l];if(l===0)q.zero=p;}
 }
}
const rows=Q.map(({w,any,zero,C})=>[w,any,zero,C[0],Math.max(...C)]);
if(JSON.stringify(rows)!=="[[1,[13,1],101,2,2],[2,[107,2],677,4,4],[3,[691,2],6911,8,8],[4,[3533,14],45007,16,16],[5,[16927,23],241727,32,32],[6,[133571,44],2273963,64,64],[7,[523333,123],11164271,128,128],[8,[2664089,255],null,255,256],[9,[19404443,485],null,466,512],[10,[85601371,751],null,464,1024]]")throw Error("bank census");
console.log(rows);
```
