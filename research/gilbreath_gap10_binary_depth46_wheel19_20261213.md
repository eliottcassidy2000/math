# Binary by depth 46 for raw gap cap 10 on the wheel through 19

Combine [Gauss's height-three cutoff at depth 31](https://github.com/eliottcassidy2000/math/commit/88af63f82aac375fdd4a22432fac36a68c92f2b8), [Waller's full 32-phase parity condition](https://github.com/eliottcassidy2000/math/commit/e49b7948bf4710151a12e69e63ed697ec98fb1b0), and the [middle-out Pascal atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/gilbreath-middle-out-periodic-zero-frontier.md).

**Finite theorem.** Any consecutive-prime block above 19 with raw gaps at most 10 has a binary normalized gap row at depth 46, wherever that row is defined. In fact the same holds for all increasing integer blocks with gaps in {2,4,6,8,10} and with labels coprime to 9,699,690. Subsequent rows remain binary. This does not assert sharpness or address larger gaps.

Let b_j=(p_j−1)/2 mod 2 at the top prime-label row. Its normalized gap parity is D b+1 for D=I+shift over F₂. A height-2 apex after depth 31 requires its entire depth-31 ancestor segment to be even: height is at most 2 there, and an apex at the maximum requires every leaf extreme. Since D^31 kills the all-one vector, depth-31 parity is D^32 b, exactly b_j XOR b_(j+32). Thus for the targeted depth 46 we must find a 48-position wheel subsequence whose last 16 positions agree modulo 4 with its first 16. Importantly, no independence or parity approximation is used for the rest of the argument.

To enumerate, decompose the periodic reduced-residue sequence into maximal runs separated by gaps >10. Skipping any unit cannot cross one of these cuts. In each cluster place the first point of the second half (position 32) and the first point of the first half. Extend them together with steps at most 10, enforcing agreement modulo 4. After 16 pairs, fill the rest of the first half and check the actual gap across the seam. Lifts may skip arbitrarily many unit candidates, as long as the raw gap cap remains satisfied. Every candidate of the necessary parity type is obtained this way. There are **182,812** named candidates modulo the wheel after these exact checks. Evaluate their true integer absolute differences, not their parity, and none has apex 2. Height ≥3 was already eliminated at depth 31; the conclusion therefore follows.

```js
const m=9699690,gcd=(a,b)=>b?gcd(b,a%b):a;
const regions=[];let P=[],prev=-100;
for(let i=1;i<m;i+=2)if(gcd(i,m)===1){
 if(i-prev>10){if(P.length)regions.push(P);P=[];}P.push(i);prev=i;
}
if(P.length)regions.push(P);
if(regions[0][0]+m-regions.at(-1).at(-1)<=10)
 regions.push([...regions.pop(),...regions.shift().map(i=>i+m)]);
const R=regions.filter(P=>P.length>=33);
function test(A,s){const n=A.length,B=A.map((x,i)=>{let a=[];for(let j=i+1;j<n&&A[j]-x<=10;j++)a.push(j);return a;});let count=0,hot=0, one=null;
 function evaluate(a,b){count++;let P=[...a,...b].map(i=>A[i]),g=P.slice(1).map((p,i)=>(p-P[i])/2-1);
 while(g.length>1)g=g.slice(1).map((x,i)=>Math.abs(g[i]-x));if(g[0]===2){hot++;if(!one)one=P;}}
 for(let pivot=32;pivot<=n-s;pivot++)for(let a=0;a<=pivot-32;a++)if(((A[a]^A[pivot])&2)===0){
  function dfs(p,q){
   let x=p.at(-1),y=q.at(-1);
   if(q.length===s){
    if(p.length===32){if(A[pivot]-A[x]<=10)evaluate(p,q);return;}
    for(let j of B[x])if(j<pivot)dfs([...p,j],q);
    return;
   }
   for(let i of B[x]){if(i>pivot-32+p.length)break;for(let j of B[y])if(n-j>=s-q.length&&((A[i]^A[j])&2)===0)dfs([...p,i],[...q,j]);}
  }dfs([a],[pivot]);
 }
 return {count,hot,one};
}
function stats(s){
 let sum=0,hot=0,one=null;
 for(let A of R)if(A.length>=32+s){const z=test(A,s);sum+=z.count;hot+=z.hot;if(!one&&z.one)one=z.one;}
 return {s,depth:s+30,sum,hot,one};
}
const x=stats(16);
if(x.depth!==46||x.sum!==182812||x.hot!==0)throw Error("height two census");
console.log(x);
```
