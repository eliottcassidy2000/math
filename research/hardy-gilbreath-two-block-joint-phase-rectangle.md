# Joint dyadic pairs extend the actual 299,993 rectangle

Keep the integer boundary receipts and [earliest-ending mixed-width schedule](https://github.com/eliottcassidy2000/abstract-structures/blob/27b32894c07ea60f9bb1dccaa4b2cdbdd444f4f6/research/gilbreath-multiscale-dyadic-rectangle-prime-receipt.md). Add two adjacent B-blocks with high addresses a,a+1 for a odd: their union is not an aligned 2B-block. A shared fault budget applies to this entire union.

| Phase substitutions | Prior mixed-width appends | Joint pairs | Last prime |
|--:|--:|--:|--:|
| 1 | 4325 | 4328 | 354371 |
| 3 | 4313 | 4321 | 354307 |
| 16 | 4225 | 4257 | 353531 |
| 31 | 4161 | 4225 | 353099 |
| 64 | 3841 | 3969 | 349903 |

The exact scan improves 32 of the budgets 0 through 64. The unchanged height receipts are essential; neither their robustness nor indefinite reentry is asserted.

## Joint distance

By the [folded-walk identity](https://github.com/eliottcassidy2000/math/blob/f8bca4f8ad2cc0d130ab15ba69a86d9e10458cea/research/fermat-gilbreath-dyadic-prime-phase-folds-fault-tolerant-rectangle.md), both blocks are even exactly when their walks are each constant, with the constants independent. For each interior walk position, the submask sets of a and a+1 share panel zero, and each contains a panel the other lacks (a has the low bit, a+1 a new high bit). The two-bit syndrome therefore costs one for any nonzero mismatch. Distinct interior positions do not share any input bits.

The four endpoints may share inputs. At boundary tB, the raw bit toggles the initial endpoint of a walk iff t is a selected panel, and the final endpoint iff t-1 is selected. Enumerate the resulting columns and BFS on 16 syndromes, giving the exact minimum endpoint cost. Minimize the sum of the interior and endpoint costs over the four constant pairs. This is a single joint Hamming distance, not a product of independent guarantees. A union passing at fault budget f supplies one odd pulse by its last index, so the same earliest-ending proof applies to the enlarged family.

## Replay
Use the linked multiscale note's sieve, X and transformed array A. Replace its block generator by the following. For the baseline discard records with pair=true. In the enlarged family use every record and the same finish function and boundary caps. Test each listed D and reject D+1 in its respective family.

```js
function q(i,B){
 const r=X(A.slice(i,i+B)),v=new Uint8Array(B+1);
 for(let j=0;j<B;j++)v[j+1]=v[j]^r[j];
 return v;
}
const C=[];
for(let B=1;B<=L;B*=2){
 const walks=[];
 for(let i=0;i+B<=L;i+=B){
  const v=q(i,B);walks.push(v);
  C.push({i,B,end:i+B-1,pair:false,
   dist:Math.min(...[0,1].map(k=>v.reduce((z,b)=>z+(b^k),0)
      -((i/B&1)&&v[0]===v[B]&&v[0]!==k?1:0)))});
 }
 for(let a=1;a+1<walks.length;a+=2){
  const b=a+1,V=walks[a],W=walks[b],cols=new Set();
  for(let t=0;t<=b+1;t++){
   let x=0;
   if((t&a)===t)x|=1;if(t>0&&((t-1)&a)===t-1)x|=2;
   if((t&b)===t)x|=4;if(t>0&&((t-1)&b)===t-1)x|=8;
   if(x)cols.add(x);
  }
  const dis=Array(16).fill(Infinity),Q=[0];dis[0]=0;
  for(const x of Q)for(const c of cols)if(dis[x^c]===Infinity){
   dis[x^c]=1+dis[x];Q.push(x^c);
  }
  let best=Infinity;
  for(let x=0;x<2;x++)for(let y=0;y<2;y++){
   let k=dis[(V[0]^x)+2*(V[B]^x)+4*(W[0]^y)+8*(W[B]^y)];
   for(let d=1;d<B;d++)k+=+(V[d]!==x||W[d]!==y);
   best=Math.min(best,k);
  }
  C.push({i:a*B,B:2*B,end:(a+2)*B-1,dist:best,pair:true});
 }
}
```
