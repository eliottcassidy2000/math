# Exact half-gap-five wheel ceiling: 74, attained at binary row ten

Continuing [the cap-four depth profile](https://github.com/eliottcassidy2000/math/blob/14d36b94269d82448b6509acd0840c2d7df8d58f/research/euler-gilbreath-cap-four-binary-depth-saturation.md), show that a positive odd-prime-site packet with half-gaps at most five has at most **74** gaps in the all-wheel model. The ceiling is already attained with row 10 binary, so it is also exact at every larger depth (for the usual nonempty-row convention up through depth 73). No claim of realization among consecutive primes.

The first odd wheel through 23 leaves only four stretches with at least 74 vertices. The longest contain 79 vertices. Any candidate of at least 75 vertices must be a subsequence of one of those stretches. A depth-first walk that keeps omitted-residue masks mod 29,31,37 gives successive vertex ceilings 77,76,75 as those three primes enter. It must allow skipping survivors; just testing the longest raw wheel word is insufficient. The literal 75-site witness below passes all wheels and becomes binary at depth ten.

```js
let Q=1,V=[0];
for(const p of [3,5,7,11,13,17,19]){
 let U=[];
 for(let k=0;k<p;k++)for(const r of V){let x=r+k*Q;if((2*x+1)%p)U.push(x);}
 V=U;Q*=p;
}
let R=[],run=[],last=-Infinity;
// Scan one full wheel and enough of the next copy to flush the wrap run.
for(let q=0;q<=23;q++)for(const r of V){
 if(q===23&&r>1000)break;
 const x=q*Q+r;if((2*x+1)%23===0)continue;
 if(x-last>5){
  if(run.length>=74)R.push(run.map(x=>x-run[0]));
  run=[];
 }
 run.push(x);last=x;
}
if(R.map(a=>a.length).join()!=="79,74,74,79"||run[0]<23*Q)throw Error("stretches");
for(const [P,expected] of [[[29],77],[[29,31],76],[[29,31,37],75]]){
 let best=74;
 const full=P.map(p=>(1n<<BigInt(p))-1n);
 for(const a of R){
  function walk(i,len,U){
   if(len+a.length-1-i<=best)return;
   for(let j=i+1;j<a.length&&(i<0||a[j]-a[i]<=5);j++){
    const W=U.map((m,k)=>m|1n<<BigInt(a[j]%P[k]));
    if(W.some((m,k)=>m===full[k]))continue;
    best=Math.max(best,len+1);walk(j,len+1,W);
   }
  }
  walk(-1,0,P.map(()=>0n));
 }
 if(best!==expected)throw Error("ceiling");
}
const A=[0,1,3,6,7,10,12,13,15,16,21,22,27,31,36,40,43,48,51,55,58,61,66,70,72,73,75,78,82,87,91,93,97,100,103,105,106,108,112,117,120,121,126,127,132,133,135,136,138,142,145,148,153,156,160,163,168,171,175,177,178,183,187,190,192,196,201,205,208,210,211,216,220,222,225];
for(const p of [3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73])
 if(new Set(A.map(x=>x%p)).size===p)throw Error("not admissible");
let t=A.slice(1).map((x,i)=>x-A[i]);
if(t.length!==74||t.some(x=>x<1||x>5))throw Error("gaps");
for(let i=0;i<10;i++){
 if(t.every(x=>x<=1))throw Error("earlier cooling");
 t=t.slice(1).map((x,j)=>Math.abs(x-t[j]));
}
if(t.some(x=>x>1))throw Error("binary");
```
The first unwrapped run starts at the first wheel survivor (v=0); a wrap run starting before it is captured at the end of the full period, before the extra flush finishes. Thus no seam is dropped. All-wheel means admissibility at each prime separately and does not certify adjacency or the infinite Gilbreath property.
