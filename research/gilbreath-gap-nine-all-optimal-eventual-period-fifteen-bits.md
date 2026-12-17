# All optimal eventual period-15 bits for the ninth Gilbreath gap

The [sharp period-15 result](https://github.com/eliottcassidy2000/math/blob/289251f3a3612cd258a28275d8a84f2f75dd7015/research/gilbreath-fourgram-gap-nine-sharp-eventual-period-fifteen.md) forces exceptions at the actual values 12 and 16. With **exactly those two exceptions**, there are **256** possible sensor rules (128 identifying global bit reversal). If 1 and 0 are distinguished, the eight freely chosen tail bits are those for residues **1,2,4,5,8,11,13,14**. Every other tail bit is determined. This is the sharp-width four-gram wheel model, allowing separate starts; the necessity uses common starts.

Let (b_j) be the tail bit at residue j mod 15. The complete equations are:
```
b0 = b6 = b9 = b12 = 1 − b8
b3 = 1 − b2
b7 = b10 = 1 − b4
actual 12: 1 − b12  (equivalently b8)
actual 16: 1 − b1
```
The upper result follows from the [core-and-residue chart](https://github.com/eliottcassidy2000/math/blob/289251f3a3612cd258a28275d8a84f2f75dd7015/research/gilbreath-fourgram-gap-nine-sharp-eventual-period-fifteen.md#upper-certificate). A possible noncore edge, classified by residue 0,1,3,4,7,9,12, has the unique neighbor 8,16,2,10,4,8,8 respectively. The only core edges are 4–10, 6–8 and 6–12. The displayed equations separate each. In particular actual 12 and actual 16 get the necessary exception bits.

For the lower result, the chart alone could have included spurious noncore edges. The seven records below realize every residue row with an edge that persists for arbitrarily large values of the noncore operand. Pump its listed value x by (23\#). The pinned ends and common multiset of four-grams persist under the substitution. The offset set misses a common residue at every prime through 23; larger primes have more residue classes than the combined number of sites. The replay works over affine forms in x and shows that the first-failure depths differ once x is sufficiently large. The three core edges are realized by the witnesses in the cited paper. Therefore each equation is necessary, and the remaining eight bits are independent. This also explains how two proofs can give apparently different one-bit rules without disagreeing.

## Exact lower replay

```js
const P=[3,5,7,11,13,17,19,23];
const rec=a=>JSON.stringify([a.slice(0,4),a.slice(-4),a.slice(3).map((_,i)=>a.slice(i,i+4).join(",")).sort()]);
function fail(a){for(let d=0;a.length;d++){if(a[0]!==1)return d;a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));}return 13;}
function large(a,x){
 let r=a.map(t=>t===x?[1,0]:[0,t]);
 for(let d=0;r.length;d++){
  if(r[0][0]||r[0][1]!==1)return d;
  r=r.slice(1).map(([a,b],i)=>{let c=a-r[i][0],d=b-r[i][1];return c<0||c===0&&d<0?[-c,-d]:[c,d];});
 }
 return 13;
}
function check(c,x,[a,b,d,e],pump){
 if(rec(a)!==rec(b)||fail(a)!==d||fail(b)!==e||d===e||
 [a[8],b[8]].sort((n,m)=>n-m).join()!==[c,x].sort((n,m)=>n-m).join())throw Error("record or edge");
 const O=w=>{let t=0;return [0,...w.map(y=>t+=2*y)];};
 if(P.some(p=>new Set([...O(a),...O(b)].map(z=>z%p)).size===p))throw Error("wheel");
 if(pump&&large(a,x)===large(b,x))throw Error("eventual equality");
}

const input=[[0,8,75,[1,2,4,8,16,2,4,8,75,16,2,4,3],[1,2,4,8,75,16,2,4,8,16,2,4,3],6,4],[1,16,61,[1,2,4,8,16,2,4,8,61,2,4,8,1],[1,2,4,8,61,2,4,8,16,2,4,8,1],6,4],[3,2,18,[1,2,4,8,16,2,4,8,18,4,8,16,2],[1,2,4,8,18,4,8,16,2,4,8,16,2],6,4],[4,10,19,[1,2,4,8,10,8,10,8,19,8,10,8,4],[1,2,4,8,10,8,19,8,10,8,10,8,4],8,6],[7,4,22,[1,2,4,8,16,2,4,8,22,8,16,2,3],[1,2,4,8,22,8,16,2,4,8,16,2,3],6,4],[9,8,9,[1,2,4,8,10,8,10,8,9,10,8,10,3],[1,2,4,8,10,8,9,10,8,10,8,10,3],8,6],[12,8,27,[1,2,4,8,10,8,10,8,27,10,8,10,2],[1,2,4,8,10,8,27,10,8,10,8,10,2],8,6]];
for(const [r,c,x,a,b,d,e] of input){if(x%15!==r||a.slice(-4).includes(x)||b.slice(-4).includes(x))throw Error("residue/ends");check(c,x,[a,b,d,e],true);}

```
