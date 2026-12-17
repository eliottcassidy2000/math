# Five witnesses, two physical budgets: corrupted deep bits and reused gap bits

Use the [million-append interval audit](https://github.com/eliottcassidy2000/math/blob/f36aa713426b3fd53639728baeab338c3267ed2b/research/weil-gilbreath-million-append-two-deep-parity-bits.md). With its exact shallow part trusted, only five prime endpoints need additional tail mass. They require respectively 1,1,1,2,2 independently counted deep ones. The distinction between [pointwise certificates and whole noisy fibers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/translations/gilbreath/noisy-report-fiber-and-later-gateway-outages.md) gives two different read optimizations.

## Faults in reported deep bits

A single bank of depths is used at all five endpoints. If the report must accept every honest instance even after e arbitrary wrong and s flagged erased bits, and may not accept a below-target count, each observed true row must have at least d+2e+s ones on the bank. Indeed the distance from a row with w ones to the set of rows with at most d−1 ones is w−d+1. The shallow calculation and colors/depth labels are trusted. This is a distance-to-rejection calculation, not correction of the entire row.

| Mode | Least number of distinct depths | Earliest possible last depth | Earliest last depth at the optimal count |
|---|---:|---:|---:|
| Clean | 2 | 150 | 150 |
| One erasure | 3 | 152 (four reads) | 158 |
| One wrong bit | 4 | 154 (six reads) | 212 |
| One wrong bit and one erasure | 5 | 155 (eight reads) | 241 |
| Two wrong bits | 6 | 157 (ten reads) | 272 |

A nested optimal-count family is obtained from the all-one columns (147,158,165,212,241,272), taking the needed prefix for each nonclean row. The clean earliest pair remains (147,150). The proof of earliest last depth is an exact five-demand multicover with counts clipped at their targets. The cardinality lower bound is already the demand in either last row.

## Shared physical parity reads for the clean proof

A deep bit at depth j is the XOR of original half-gap parities at the submasks of j. The five endpoints have old-address offsets (19,4,2,1,0) relative to the last old edge. Reusing identical original gap addresses across different endpoints reduces the physical work. With both deep bits evaluated at all five ends, (147,150) uses **54** distinct original gap reads, while (258,272) uses **26**. If the three one-charge cases each evaluate only their needed bit, the exact costs drop from **40** to **20**. Pair (258,272) uses depth 272, so there is a genuine latest-depth versus raw-count tradeoff. In the selective clean model, no two-depth bank with depths 146 through 2,048 beats 20; depth 272 is the first at which it is attained. Here 'raw parity' means a parity read of an original half-gap at a named prime index, not a read of a deep cell. Raw parity noise is a different physical model and is not covered by the table above.

## Replay

The five exact shallow demands and their exclusivity come from the linked million-edge audit; no new finite cutoff is asserted. The code below regenerates the needed five deep rows by local primality testing and then runs the finite bank searches.

```js
const Q=[11115989,11116229,11116277,11116307,11116333],a=[];
const prime=x=>{for(let d=3;d*d<=x;d+=2)if(x%d===0)return false;return true;};
for(let x=Q.at(-1);a.length<2072;x-=2)if(prime(x))a.push(x);
const M=Q.map(x=>a.indexOf(x));
const bad=()=>{throw Error("certificate")};
if(M.join()!=="19,4,2,1,0")bad();
const subsets=d=>{const a=[];for(let x=d;;x=(x-1)&d){a.push(x);if(!x)return a;}};
const col=(d)=>M.reduce((v,t,r)=>v|(subsets(d).reduce((x,k)=>x^(((a[t+k+1]-a[t+k+2])/2)&1),0)<<r),0);
const A=Array.from({length:2048-146+1},(_,i)=>col(i+146));
function frontier(extra) {
 const N=[1,1,1,2,2].map(x=>x+extra), k=[];
 let L=1;for(const x of N){k.push(L);L*=x+1;}
 const F=Array.from({length:32},(_,m)=>Uint32Array.from({length:L},(_,s)=>s+
   N.reduce((c,x,i)=>c+((m>>i&1)&&Math.floor(s/k[i])%(x+1)<x?k[i]:0),0)));
 let W=new Uint8Array(L).fill(99),first=0, end=0;W[0]=0;
 for(let i=0;i<A.length;i++){
   let V=W.slice();for(let s=0;s<L;s++){const y=F[A[i]][s];V[y]=Math.min(V[y],W[s]+1);}W=V;
   if(!first&&W[L-1]<99)first=i+146;
   if(W[L-1]===N[4]){end=i+146;break;}
 }
 return [first,end];
}
if([0,1,2,3,4].map(frontier).join("|")!=="150,150|152,158|154,212|155,241|157,272")bad();
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const pcBig=x=>[...x.toString(16)].reduce((s,c)=>s+pc(parseInt(c,16)),0);
let C=[],best=Infinity, records=[];
for(let j=0;j<A.length;j++){
 if((A[j]&24)!==24)continue;
 let d=j+146,k=pc(d),h=M.map(r=>subsets(d).reduce((a,x)=>a|(1n<<BigInt(x+r)),0n)),winner;
 for(const [e,l,w,g] of C){
   if((A[j]|w)!==31)continue;
   if((1<<k)+(1<<l)-(1<<pc(d&e))>=best)continue;
   const base=h[3]|h[4]|g[3]|g[4];if(pcBig(base)>=best)continue;
   for(let mask=0;mask<8;mask++)if(((A[j]&mask)|(w&(~mask&7)))===7){
     let v=base;for(let r=0;r<3;r++)v|=(mask>>r&1?h:g)[r];
     const p=pcBig(v);
     if(p<best){best=p;winner=[e,d,p,mask];}
   }
 }
 if(winner)records.push(winner);C.push([d,k,A[j],h]);
}
if(records.join("|")!=="147,150,40,0|258,272,20,3")bad();
```
