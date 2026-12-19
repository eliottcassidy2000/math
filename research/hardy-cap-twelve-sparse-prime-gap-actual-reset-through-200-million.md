# Actual cap-twelve sparse-exception resets through 200 million

Extend the actual-prime check in [Noether's sparse-exception reset](https://github.com/eliottcassidy2000/math/blob/3da0a03e0a048af4c30b877a0619643bffdfdefd/research/gilbreath-gap-twelve-sparse-exceptions-binary-resets.md). For consecutive prime windows beginning above 13 and ending at most 200,000,000, suppose ordinary gaps are at most 12 and every 13-gap cone has at most three gaps 10 or 12. Then the **twelfth** half-gap difference row is binary, with exact Pascal XOR thereafter. Depth 11 is not universally binary, even with only one exception (and also with one gap ten and one gap twelve).

The segmented sieve enumerated 11,078,937 primes. The right-edge recurrence gives the exact apex of every suffix at once: start the next edge at the new half-gap, and repeatedly take the absolute difference between its newest value and the corresponding old edge value. A big raw gap restarts the edge; count exceptions in each suffix directly. The counts of nonbinary depth-11 cones with exactly 0, 1, 2, 3 exceptional gaps are 0, 2, 1, 6, respectively. No depth-12 cone in these regimes is nonbinary. In fact, the same scan reported no later cone up to depth 32 with at most three exceptions even when only the single cone's count is imposed.

First witnesses at depth 11 by exact count:

    1: 1,225,061 .. 1,225,127  (3,3,3,4,3,2,1,5,1,3,3,2)
    2: 19,244,947 .. 19,245,019 (5,1,2,4,3,3,2,6,1,3,2,4)
    3: 659 .. 743               (1,6,2,3,4,5,4,5,4,3,3,2)

Each has apex 2. The first two cap-twelve witnesses using exclusively gap tens constitute the overlapping pair already counted in the [isolated-ten scan](https://github.com/eliottcassidy2000/math/blob/a4b92b117893d177287b97046bc9322958db3882/research/hardy-isolated-gap-ten-twelve-fold-reset-through-billion.md). The mixed two-exception witness is not in that bank. This is a bounded finite result, not a uniform cap-twelve or prime-2 boundary result.

```js
console.log((() => {
const N=200000000,B=1<<19,L=Math.floor(Math.sqrt(N)), comp=new Uint8Array(L+1), base=[];
for(let p=3;p<=L;p+=2)if(!comp[p]){base.push(p);for(let j=p*p;j<=L;j+=2*p)comp[j]=1;}
let last=2,primeCount=1,row=[],starts=[],edge=[], best=[0,0,0,0],bestByD=Array.from({length:4},()=>Array(33).fill(0)),first=[];
for(let lo=3;lo<=N;lo+=2*B){
 const hi=Math.min(lo+2*(B-1),N-1),A=new Uint8Array((hi-lo)/2+1);
 for(const p of base){if(p*p>hi)break;let s=Math.max(p*p,Math.ceil(lo/p)*p);if(!(s&1))s+=p;for(let x=(s-lo)/2;x<A.length;x+=p)A[x]=1}
 for(let i=0;i<A.length;i++)if(!A[i]){
  const x=lo+2*i,g=(x-last)/2;primeCount++;
  if(g>6||last<=13){row=[];starts=[];edge=[]}
  else{
   let next=[g];
   for(let j=0;j<edge.length&&j<32;j++)next.push(Math.abs(next[j]-edge[j]));
   edge=next;row.push(g);starts.push(last);if(row.length>33){row.shift();starts.shift()}
   let count=0;
   for(let d=0;d<row.length;d++){
    count+= +(row.at(-1-d)>=5);if(count>3)break;
    if(edge[d]<=1)continue;
    bestByD[count][d]++;
    if(d>best[count]){
      best[count]=d;first[count]=[starts.at(-1-d),x,row.slice(-1-d),edge[d]];
    }
   }
  }
  last=x;
 }
}
return {N,primeCount,best,first,tail:bestByD.map(x=>x.slice(10))};
})());
```
