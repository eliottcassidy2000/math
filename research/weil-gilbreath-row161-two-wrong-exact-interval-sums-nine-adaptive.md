# Two wrong exact interval sums still need nine distinct adaptive queries

The [nine-query bit certificate](https://github.com/eliottcassidy2000/math/blob/eb0a440db0abe735ed723143895086a0102974fc/research/weil-gilbreath-two-wrong-interval-bits-nine-distinct-adaptive.md) on the 2,097,152-gap ten-prime fixture remains sharp even if a correct interval report gives its **exact integer half-gap sum**. Two silent errors, no repeated interval, any rank endpoints, and no extra primes or individual gap reports. The upper bound may simply reduce each answer to the corresponding yes/no comparison.

For the lower bound use the same actual tape and 26 bad tapes as in the linked proof. Their only moved marks lie at the six named cuts; once normalized by subtracting the reference interval sum and dividing by two, an honest interval answer is the difference of endpoint shifts, each shift in `{-1,0,1}`. Intervals between two named cuts are single-use. Allow unlimited queries with one neutral endpoint, a model which only makes the task easier. Neutral/neutral queries contain no information and can be skipped. At each node keep the possible tapes with 0, 1 or 2 discrepancies. Branch over every legal honest value of the chosen interval and a single extra branch representing any value no tape would report honestly. These branches exhaust the meaningful distinctions even for unbounded wrong answers.

The enlarged exact-sum observer still loses at eight attempts (1,767,725 memo states in this replay). The bound is for certification of the actual binary row 161, not identifying the row of every compatible tape.

```js
function rich(X,d,unlimited,isBad){
 const F=2**X.length-1,U0=32767,rc=[-1,-1,-1,-1,1,1,0],P=[];for(let j=0;j<6;j++)for(let k=j+1;k<6;k++)P.push([j,k]);if(unlimited)for(let j=0;j<6;j++)P.push([j,6]);
 const M=P.map(([i,j])=>{let z=[0,0,0,0,0];X.forEach((x,k)=>z[(x>>j&1)*rc[j]-(x>>i&1)*rc[i]+2]|=1<<k);return [...new Set(z.concat(0))];});
 const BAD=X.reduce((s,v,i)=>s|(isBad(v)<<i),0),memo=new Map();let calls=0;
 function go(A,B,C,U,t){
   calls++;if(!((A|B|C)&1)||!((A|B|C)&BAD))return true;if(!t)return false;
   const k=A+','+B+','+C+','+U+','+t;if(memo.has(k))return memo.get(k);
   outer:for(let i=0;i<M.length;i++)if(i>=15||(U>>i&1)){
     const un=i>=15?U:U^(1<<i);
     for(const w of M[i]){const v=F^w,a=A&w,b=(B&w)|(A&v),c=(C&w)|(B&v);
       if(un===U&&a===A&&b===B&&c===C)continue outer;
       if(!go(a,b,c,un,t-1))continue outer;
     }memo.set(k,true);return true;
   }
   memo.set(k,false);return false;
 }
 return {ok:go(F,0,0,U0,d),calls,memo:memo.size};
}
const masks=[0,1,3,7,14,15,16,17,19,22,23,30,31,32,33,35,38,39,46,47,48,49,51,54,55,62,63];
const r=rich(masks,8,true,x=>x!==0);
if(r.ok)throw Error("eight-query strategy unexpectedly exists");
console.log(r);
```
