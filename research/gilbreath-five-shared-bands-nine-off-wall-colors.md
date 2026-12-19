# Nine off-wall colors suffice for five shared-source Gilbreath bands

The [shared-source band census](https://github.com/eliottcassidy2000/math/blob/1139789c3b9c6a02d40ccee41e3c10900df3440d/research/gilbreath-shared-entry-cones-no-wall-color-exact-reads.md) supplies every interior off-wall color. Keep the same capped bands, entry low residues, and its selected named entry high bits (two per first four bands and four in the last). Only **nine** additional off-wall residues are needed altogether. These are separate band inputs; in particular no output-wall residue is supplied and no claim is made that the measured caps hold by primality.

Addresses (j,i) count depth relative to the relevant entry row, with i zero-based from the wall:

| Modulus | Entry depth | Named entry high bits | Off-wall residue addresses |
|---:|---:|:---|:---|
| 32 | 0 | 0,2 | (1,1) |
| 16 | 5 | 0,3 | (7,2), (4,8), (4,5), (3,9), (2,10), (1,11) |
| 8 | 24 | 0,3 | (2,1), (1,2) |
| 4 | 45 | 0,2 | none |
| 2 | 55 | 0,2,4,6 | none |

For each retained residue the replay gives a concrete failing entry mask if that residue alone is omitted. Thus the selected residue bank is inclusion-minimal for these entry reads, not claimed minimum among all possible banks. The mod-4 and mod-2 bands need no later residues at all. The checks certify that each band's own high-bit word is zero, not that the early bands' integer wall entries are at most one.

## Verification

Append one entry cell at a time and retain its newly forced diagonal; rejected branching occurs only at the named residues, otherwise a wrong wall value is sought. The continuation remembers whether any wrong wall value has occurred, checking that subsequent requirements can still be satisfied before recording failure. Hence the witness respects shared entry labels and *all* remaining chosen colors. This contrasts with the [off-wall interval observer](https://github.com/eliottcassidy2000/abstract-structures/blob/b05730b7dc14b4e1c99900b1b477621d41164292/abstract-concepts/gilbreath-off-wall-adaptive-residue-color-budget.md), which processes the whole long triangle and uses named source upper bounds, so its bit total is not directly comparable with this small-band result.

```js
const K=8192,L=85000,sv=new Uint8Array(L),p=[];
for(let n=2;n<L&&p.length<K+2;n++)if(!sv[n]){p.push(n);if(n*n<L)for(let m=n*n;m<L;m+=n)sv[m]=1;}
if(p.at(-1)!==84053)throw Error("primes");
const rows=[Int16Array.from({length:K},(_,i)=>(p[i+2]-p[i+1])/2)];
for(let t=0;t<64;t++)rows.push(rows[t].slice(1).map((x,i)=>Math.abs(rows[t][i]-x)));
function trim(M,s,t,R,cells){
 const n=t-s+1,lo=rows[s].slice(0,n).map(z=>z%M);
 if(R.some(i=>rows[s][i]>=M))throw Error("actual named entry bit");
 const known=new Set(R); const use=Array.from({length:n},(_,j)=>new Uint8Array(n-j));
 for(const [j,i] of cells)use[j][i]=1;
 let tests=0;
 function counterexample(){
  const diag=Array.from({length:n},()=>new Int16Array(n));
  function go(i,hot,mask){
   tests++;
   if(i===n)return hot?mask:-1;
   const bmax=known.has(i)?0:1;
   for(let b=0;b<=bmax;b++){
    const u=diag[i];u[0]=lo[i]+M*b;let ok=true;
    for(let j=1;j<=i;j++){
      u[j]=Math.abs(diag[i-1][j-1]-u[j-1]);
      const x=i-j;
      if(use[j][x]&&u[j]%M!==rows[s+j][x]%M){ok=false;break;}
    }
    if(ok){const w=go(i+1,hot||(i&&u[i]>=M),mask|(b<<i));if(w>=0)return w;}
   }
   return -1;
  }
  return go(0,false,0);
 }
 if(counterexample()!==-1)throw Error("starting bank");
 const checks=[];for(const [j,i] of cells){use[j][i]=0;const w=counterexample();if(w<0)throw Error("not necessary");use[j][i]=1;checks.push(w);}
 return checks;
}
const trimResult=[[32,0,5,[0,2],[[1,1]]],[16,5,24,[0,3],[[7,2],[4,8],[4,5],[3,9],[2,10],[1,11]]],[8,24,45,[0,3],[[2,1],[1,2]]],[4,45,55,[0,2],[]],[2,55,64,[0,2,4,6],[]]].map(x=>trim(...x));
if(JSON.stringify(trimResult)!=="[[2],[128,384,2688,7552,6528,5504],[2,4],[],[]]")throw Error("witness replay");
```
