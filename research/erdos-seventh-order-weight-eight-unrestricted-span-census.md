# Seventh-order weight-eight stencils: unrestricted first spans, not just reflection

The two minima in [Shannon's reflection census](https://github.com/eliottcassidy2000/math/blob/aa0019064dbcb5675b7a9285e25d4fed88014128/research/erdos-abc-seventh-order-reflection-spans-23-and-33.md) remain the minima **without any reflection hypothesis**. For disjoint weight-eight multisets with equal moments 1 through 6, the first repeated-site span is 23, and the first all-distinct span is 33. Each is unique up to translation and exchange. The full census finds **no asymmetric pair through span 29 with repetitions or through span 39 with distinct sites**. No claim is made about larger spans.

| Mode | Search cutoff | Weight-eight choices examined | Normalized pairs |
|---|---:|---:|---|
| Repetitions | 29 | 38,608,020 | one at span 23 |
| Distinct sites | 39 | 76,904,685 | one at span 33; two at span 39 |

The pairs at 23 and 33 are those already displayed by Shannon. Both new span-39 pairs are reflected, with first sides (0,4,9,15,26,27,37,38) and (0,6,9,19,23,25,36,38), respectively. Their second sides are 39 minus the listed sites.

## What makes the census exhaustive

Any pair of span at most M can be translated to lie in [0,M]. Enumerate all nondecreasing 8-tuples there (strictly increasing in the distinct case), batching by the common first moment. For each batch keep the second and third moments exactly and the fourth moment modulo 1024 as a short lookup key. Check the *full* fourth, fifth and sixth moments at every collision; the key discards no possible pair.

When selecting the next site i in a tuple with n sites and sum s remaining, the smallest possible remaining total given i is n i+step·n(n−1)/2; the largest is i+(n−1)M−step·(n−1)(n−2)/2. This proves the enumerator's bounds. The final counts independently equal binomial(37,8) and binomial(40,8), respectively. Each 8-tuple is encoded with eight base-64 digits (≤48 bits); the moment key and the moment values also fit in JavaScript's exact integer range, so floating-point rounding does not change a comparison. Test disjointness before translating the union's minimum to zero. Testing whether the survivors are reflected comes last and is never used to choose a candidate.

```js
function census(M,distinct){
 const pw=Array.from({length:M+1},(_,a)=>[2,3,4,5,6].map(e=>Array(e).fill(a).reduce((x,y)=>x*y,1))), out=new Map(), picked=[];let visited=0, collision=0;
 const decode=c=>{const a=[];for(let i=0;i<8;i++){a.push(c%64);c=Math.floor(c/64)}return a.reverse()};
 const sum=(a,j)=>a.reduce((s,x)=>s+pw[x][j],0);
 function check(c,p4,p5,p6){collision++;const b=decode(c);if(sum(b,2)!==p4||sum(b,3)!==p5||sum(b,4)!==p6||b.some(v=>picked.includes(v)))return;
 const lo=Math.min(b[0],picked[0]),hi=Math.max(b[7],picked[7]),A=b.map(x=>x-lo),B=picked.map(x=>x-lo),k=[String(A),String(B)].sort().join("|");out.set(k,{A,B,span:hi-lo,reflected:A.every((a,i)=>a+B[7-i]===hi-lo)});
 }
 for(let target=0;target<=8*M;target++){
  const H=new Map();
  function go(n,lo,s,p2,p3,p4,p5,p6,c){
   if(n===0){visited++;const key=p2+16384*(p3+524288*(p4%1024)),x=H.get(key);
    if(x===undefined)H.set(key,c);
    else if(typeof x==="number"){check(x,p4,p5,p6);H.set(key,[x,c]);}
    else{for(const a of x)check(a,p4,p5,p6);x.push(c);}return;}
   const step=+distinct, top=Math.min(M-step*(n-1),Math.floor((s-step*n*(n-1)/2)/n)),bottom=Math.max(lo,s-(n-1)*M+step*(n-1)*(n-2)/2);
   for(let i=bottom;i<=top;i++){
    picked.push(i);const p=pw[i];go(n-1,i+step,s-i,p2+p[0],p3+p[1],p4+p[2],p5+p[3],p6+p[4],64*c+i);picked.pop();
   }
  }
  go(8,0,target,0,0,0,0,0,0);
 }
 return {M,distinct,visited,collision,matches:[...out.values()].sort((a,b)=>a.span-b.span)};
}
const a=census(29,false), b=census(39,true);
if(a.visited!==38608020||b.visited!==76904685||
   ![a,b].every(x=>x.matches.every(y=>y.reflected))||
   String(a.matches.map(x=>x.span))!=="23"||
   String(b.matches.map(x=>x.span))!=="33,39,39")throw Error("census");
console.log(a,b);
```

The [centered Clebsch–Pollock method](https://github.com/eliottcassidy2000/math/commit/117191f60cce1ed73c5cbdadfea117664c479348) explains the reflected survivors but is deliberately not a filter here. [The sixth-order Eisenstein stencil](https://github.com/eliottcassidy2000/math/blob/960b14ce36fb9523e55868e0d8b9f8957afd7380/research/hardy-erdos-sixth-order-stencil-eisenstein-span-sixteen.md) explains construction at the shorter span. [The primitive-gap bound](https://github.com/eliottcassidy2000/math/commit/d08f2c8905193a7b06d3d313ac0f8fd88c3ca647) distinguishes the unconditional power-sum identity from the conditional radical payoff. No inference from this finite census assumes abc, and it is not a pointwise proof of either Erdős problem.
