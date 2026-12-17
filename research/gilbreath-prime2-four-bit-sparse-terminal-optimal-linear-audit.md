# Four-bit signed tolls and a sparse optimal terminal audit

The [five-bit signed rule](https://github.com/eliottcassidy2000/math/blob/fb17d9d66e332580e5d820a50fea34fec87ac3a9/research/gilbreath-prime2-five-bit-signed-toll-through-20m.md) can be run with four-bit receipts. On actual odd primes through 19,999,999, all leading entries through depth 161 pass. At depth 161, the complete upper row has counts 632,297 at 0; 632,793 at 1; 2,914 at 16; 2,431 at 17; 5 at 32; 4 at 33. All actual receipts on this row have residue 0 or 1.

Write an audited cell as r+16q. At the 5,345 cells of upper height 16 or 17, read the lowest bit of q. At the nine cells with ceiling 32 or 33, read XOR of the lowest two bits: q=1 and q=2 both give one. All 5,354 answers are zero in the replay, proving the final row binary and hence all remaining leading entries in this finite prefix. Contiguous literal bit increments would take 5,363 reads. The receipts are from the true triangle, not derived from four-bit raw gap residues alone.

## Optimality under independent ceilings

For each cell q lies in {0,…,c}. Put k=floor(log₂(c+1)). The bottom k bits form a full admissible subspace, so an all-zero transcript needs k independent binary linear measurements. They suffice: XOR each of the bottom k bits with bit k. The first positive value in the resulting kernel is 2^(k+1)−1, above c. The product of the bottom-bit subspaces gives the sum lower bound across cells, even for adaptive global linear reads. The separate per-cell bank attains it. This is optimal in the terminal box model only: a physical constraint coupling heights could provide information beyond the ceilings.

```js
function hybrid(B=20000000,U=161){
 const C=new Uint8Array(B+1),p=[];for(let i=2;i*i<=B;i++)if(!C[i])for(let j=i*i;j<=B;j+=i)C[j]=1;
 for(let i=3;i<=B;i+=2)if(!C[i])p.push(i);
 const g=Int16Array.from(p.slice(1),(x,i)=>(x-p[i])/2-1),f=g.slice();
 let first=null;
 for(let d=1,n=g.length-1;d<=U;d++,n--){
  for(let i=0;i<n;i++){let a=g[i],b=g[i+1],x=a-b,h=Math.abs(x),u;
   if((h&7)===0)u=Math.max(f[i]-(b&15),f[i+1]-(a&15));
   else if(x>=0)u=f[i]-(b&15);
   else u=f[i+1]-(a&15);
   f[i]=u;g[i]=h;
  }
  if(!first&&f[0]>1)first=[d,p[d+1],f[0],g[0]];
 }
 const hist={},real={},witness={};
 for(let i=0;i<g.length-U;i++){const f0=f[i],g0=g[i];hist[f0]=(hist[f0]??0)+1;real[g0]=(real[g0]??0)+1;if(witness[f0]===undefined)witness[f0]=[i,p[i],p[i+U+1]];}
 return {B,U,first,hist,real,witness,last:p.at(-1)};
}
const a=hybrid();
if(a.first||a.last!==19999999||
   JSON.stringify(a.hist)!==JSON.stringify({"0":632297,"1":632793,"16":2914,"17":2431,"32":5,"33":4})||
   Object.keys(a.real).some(k=>Number(k)>1))throw Error(JSON.stringify(a));
console.log(a);
```
