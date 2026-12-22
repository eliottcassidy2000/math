# Actual prime scans at half-gap caps 11–15 through one billion

Independent segmented odd-only Sieve of Eratosthenes enumerated precisely 50,847,533 odd primes through 10^9. For every four consecutive half-gaps, compute the third absolute difference; count only maximal contiguous runs with all four gaps <= the cap and a strictly positive output divisible by 3.

|half-gap cap|maximum|first starting prime|ending prime|
|---:|---:|---:|---:|
|11|9|942156883|942157033|
|12|9|942156883|942157033|
|13|9|36621619|36621763|
|14|10|73589057|73589233|
|15|10|73589057|73589233|

The three finite witnesses were independently recovered by exact trial division over their complete intervals:
- 942156883–942157033: half-gaps (5,9,10,11,7,3,2,1,11,1,8,7); row3 (3,3,3,3,3,9,9,3,3).
- 36621619–36621763: half-gaps (12,2,1,5,1,8,1,11,1,8,9,13); row3 (6,3,3,3,3,3,3,3,3).
- 73589057–73589233: half-gaps (1,11,1,8,1,14,10,6,5,4,14,7,6); row3 (3,3,6,3,9,3,3,9,6,3).

This is separate from the [exact all-prime-admissible cap13 upper and unique reversal pair](littlewood-gilbreath-cap-thirteen-exact-159-unique-reversal.md). Actual maxima remain dramatically smaller; none of the extremal admissible words are asserted to occur. The scan counts only runs entirely within the sampled prime interval.

```js
function run(){
const N=1e9,B=10000000,small=new Uint8Array(Math.floor(Math.sqrt(N))+1),pr=[];for(let p=3;p<small.length;p+=2)if(!small[p]){pr.push(p);for(let j=p*p;j<small.length;j+=2*p)small[j]=1}
let prev=3,pg=[3],g=[],caps=[11,12,13,14,15],runs=caps.map(()=>0),best=caps.map(()=>({len:0,start:0,end:0})),starts=caps.map(()=>0),np=1;
for(let lo=5;lo<=N;lo+=2*B){let k=Math.min(B,Math.floor((N-lo)/2)+1),hi=lo+2*(k-1),S=new Uint8Array(k);for(let p of pr){if(p*p>hi)break;let j=Math.max(p*p,Math.ceil(lo/p)*p);if(j%2===0)j+=p;for(let u=(j-lo)/2;u<k;u+=p)S[u]=1}
for(let i=0;i<k;i++)if(!S[i]){let p=lo+2*i;np++;g.push((p-prev)/2);pg.push(p);prev=p;if(g.length>4){g.shift();pg.shift()}if(g.length<4)continue;let [a,b,c,d]=g,u=Math.abs(a-b),v=Math.abs(b-c),w=Math.abs(c-d),z=Math.abs(Math.abs(u-v)-Math.abs(v-w)),m=Math.max(a,b,c,d);for(let i=0;i<caps.length;i++){if(m<=caps[i]&&z&&z%3===0){if(!runs[i])starts[i]=pg[0];runs[i]++;if(runs[i]>best[i].len)best[i]={len:runs[i],start:starts[i],end:p}}else runs[i]=0}}
}return {np,caps,best}
}
let r=run();if(r.np!==50847533||r.best.map(x=>x.len).join()!=="9,9,9,10,10")throw Error("scan");console.log(r)
```
