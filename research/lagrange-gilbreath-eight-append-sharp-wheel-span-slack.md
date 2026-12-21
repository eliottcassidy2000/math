# Sharp span slack in the early Gilbreath eight-append wheel

**FINITE-EXACT.** The [single-span, three-prime wheel proof](https://github.com/eliottcassidy2000/math/blob/3cab4f2bbae1d2435e204d6427bec0353951cd27/research/gilbreath-eight-gap-single-span-simplex-three-prime-wheel.md) gives safety at the actual endpoint span. Here we measure the first failure when that span is relaxed, and test whether all three primes are still required if the endpoint is known *exactly*.

Use the conventions in that note: start the odd-prime array at 3, keep the actual old right edge through p, and append eight positive half-gaps. The actual eight-gap span is S. A tape passes the wheel if every new endpoint avoids divisibility by 3, 5 and 7, allowing each of these primes itself. Call a tape bad if any one of its eight bottom entries exceeds 1.

## Exact finite results

- Over the 45 early prefixes (3 through 199), the minimum bad wheel-admissible span is always strictly greater than S. The 45 differences lie between 1 and 18. Exactly p=3 and p=11 lose safety with one extra half-gap unit. The largest margin is 18, at p=131.
- The two sharp failures require **no composites among the selected endpoints**. From 3, append (5,7,11,13,17,19,29,31), getting bottom (1,0,1,1,1,1,2,2). From 11, append (13,17,19,29,31,37,41,43), getting bottom (1,1,1,2,2,0,1,1). In both examples the only skipped prime is 23, and the last endpoint is the next prime after the actual eighth. In the first example the failure is at append seven and in the second at append four.
- If the endpoint is required to be **exactly** the actual eighth prime, the same full wheel works (a subset of the previous certificate), but none of its two-prime subwheels suffices. Tests using (3,5), (3,7), (5,7) still fail at respectively 3, 12, and 19 prefixes. In fact those are the same counts as when the last endpoint is only bounded above. At p=19 and p=43 all three pairs fail even when the endpoint is exact. The [sparse guard study](https://github.com/eliottcassidy2000/math/blob/17b33a9e1a20a319b52a3ee0e95b1af6252be96d/research/riemann-gilbreath-eight-gap-sparse-wheel-guards.md) instead minimizes the number of individual divisibility checks.

## Complementary coordinates

The gap simplex is mapped by prefix sums to 0<t1<...<t8≤S. This is an integral unimodular change of coordinates, with inverse given by consecutive subtraction, not inversion of the absolute-difference array. Each wheel test becomes a one-coordinate mask in t. Thus the mask tensor is a product before intersecting the order chamber, while the arithmetic recurrence still couples the coordinates. Recovering the least bad span means finding the first slice t8 that contains a bad point. If a prefix is already bad, greedy completion by the smallest allowed later coordinates is exact for this existence query: a later append cannot change an older bottom. For a fixed final coordinate, take the smallest allowed intermediate coordinates and then the prescribed last coordinate. Otherwise branch on the next allowed coordinate. This proves completeness of the replay, including the stopping rule at the first bad slice. No compression based just on the parity projection is used.

The sharp examples show exactly where the loss is: verifying primality of every marked endpoint cannot replace adjacency once even one skipped prime is allowed. This is not a counterexample to the prime conjecture or a uniform span result.

## Reproducible replay (JavaScript)

```js
const P=[];for(let p=3;p<2000;p+=2){let t=3;while(t*t<=p&&p%t)t+=2;if(t*t>p)P.push(p);}
const app=(d,x)=>{let v=[x];for(let a of d){x=Math.abs(x-a);v.push(x)}return v;};
const allowed=(p,S,qs)=>Array.from({length:S},(_,i)=>i+1).filter(t=>qs.every(q=>p+2*t===q||(p+2*t)%q!==0));
function witness(d,A,k=8,exact=false){
  function go(D,j,last,dep,hot,path){
    let need=k-dep;
    if(A.length-j<need)return;
    if(hot){
      let tail=A.slice(j,j+need);
      if(exact&&need)tail[need-1]=A.at(-1);
      if(!exact||need||last===A.at(-1))return path.concat(tail);
    }
    if(!need)return;
    let a=exact&&need===1?A.length-1:j;
    for(;a<=A.length-need;a++){
      let t=A[a],W=app(D,t-last),r=go(W,a+1,t,dep+1,hot||W.at(-1)>1,path.concat(t));
      if(r)return r;
    }
  }
  return go(d,0,0,0,false,[]);
}
let E=[],res=[];
for(let n=0;n<=44;n++){
 if(n)E=app(E,(P[n]-P[n-1])/2);
 let p=P[n], S=(P[n+8]-p)/2,A=allowed(p,S+100,[3,5,7]),w,r;
 for(let j=8;j<=Math.min(23,A.length);j++){w=witness(E,A.slice(0,j));if(w){r=A[j-1];break;}}
 const qr=[[3,5],[3,7],[5,7]].map(q=>witness(E,allowed(p,S,q),8,true)||null);
 res.push({p,S,r,w,delta:r-S,qr});
}
if(res.some(x=>!Number.isFinite(x.delta)||x.delta<1))throw Error("under budget");
if(res.filter(x=>x.delta===1).map(x=>x.p).join()!=="3,11")throw Error("unit budget");
if(Math.max(...res.map(x=>x.delta))!==18 || res.find(x=>x.delta===18).p!==131)throw Error("max");
if([0,1,2].map(i=>res.filter(x=>x.qr[i]).length).join()!=="3,12,19")throw Error("exact endpoint");
console.log(res.map(({p,S,r,delta})=>[p,S,r,delta]));

```
