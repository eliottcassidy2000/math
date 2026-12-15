# Do not fill the holes between centered Gilbreath screens

The [centered shared pass](https://github.com/eliottcassidy2000/math/blob/4762b09a57ae678de65ff92151cab746891a4e96/research/gilbreath-centered-gcd-shared-run-screen.md) reports a local progression S_i(t) for every apex. A related [Petersen adaptive read](https://github.com/eliottcassidy2000/math/blob/8f34b05ee3b25f6fe49a691b4c42f5cd8878a19d/research/petersen_one_adaptive_seam_exact_ten_reads_20261215.md) keeps the labels of surviving candidates, not just the bounds of their set. Here that distinction is observable on actual consecutive primes.

Initialize A_i(2)=S_i(2), with no exact fold values supplied at that row. For t≥3 propagate
```
A_i(t)=S_i(t) ∩ { |x−y| : x∈A_i(t−1), y∈A_(i+1)(t−1) }.
```
Induction shows this contains the actual value. It is exact for the stated *independent-parent relaxation*; it need not realize every value on compatible overlapping parents. Compare with replacing each result by its hull in the local progression: use the minimum gap and maximum distance of the parent intervals, intersect the local interval, and round inwards to the local progression. This weaker competitor propagates both endpoints, not just either parent’s original bound.

**A hole that becomes an upper bound.** At depth three, the consecutive primes (2621,2633,2647,2657,2659) have centered parent summaries {1} and {2,6}. Independent differences give {1,5}, whereas the hull in the child progression gives {1,3,5}. These have the same endpoints. Later, in the window (13033,13037,13043,13049,13063,13093,13099), depth five uses parent sets {3,5} and {0,8}; pairwise differences allow at most 5. The interval rule sees [1,5] and [0,8], so it still allows 7. Passing only extremes erases a candidate distinction before the next comparison needs it.

**Finite replay.** On odd primes below 100,000, from the depth-two start through depth 48, this gives 32 strictly better upper bounds, four strictly better lower bounds, and 405 places where the progression between the interval bounds contains an excluded value. None of the 32 improvements alone changes an upper bound from above 1 to binary in this scan. The correction for a fixed cap H can be stored as a bitset of lengths up to H+1 and computed by OR of shifts against the reflected second set (then fold distances at zero); purely arithmetic-progression stretches use the usual sieve. No conclusion about uniform height on the infinite prime wall follows.

## Replay
~~~js
const lim=100000,a=new Uint8Array(lim);for(let p=2;p*p<lim;p++)if(!a[p])for(let j=p*p;j<lim;j+=p)a[j]=1;let p=[];for(let j=3;j<lim;j+=2)if(!a[j])p.push(j);let z=p.slice(1).map((v,i)=>(v-p[i])/2);
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return Math.abs(a)}, bits=n=>{let j=n,L=[];for(;;){L.push(j);if(!j)return L;j=(j-1)&n;}}, v2=g=>{let u=0;while(!(g&1)){u++;g/=2}return u}, screen=(g,H,x)=>{if(!g)return [0,0];let b=(x>>v2(g))&1,k=Math.floor(H/g);return [g*b,g*(k-(k-b)%2)]};
function reg(z,i,t){let g=0,m=Infinity,M=-Infinity,x=0;for(let j=0;j<=t;j++){let v=z[i+j];g=gcd(g,v-z[i]);m=Math.min(m,v);M=Math.max(M,v);if((j&t)===j)x^=v}let [l,h]=screen(g,M-m,x);return [l,h,2*g||1]}

let A=z.map(v=>new Set([v])), U=A.map(a=>[...a][0]), L=U.slice(), counts=[0,0,0,0],ex;
// Both methods take exact depth-one inputs; from depth two use only local screens plus previous summaries.
for(let t=1;t<=48;t++){let next=[],lo=[],hi=[];
for(let i=0;i<z.length-t;i++){let [a,b,s]=reg(z,i,t);
let R=new Set();if(t===2){for(let j=a;j<=b;j+=s)R.add(j);}else for(let x of A[i])for(let y of A[i+1]){let d=Math.abs(x-y);if(d>=a&&d<=b&&(d-a)%s===0)R.add(d)}
let low=Math.max(a,L[i]-U[i+1],L[i+1]-U[i]),high=Math.min(b,Math.max(U[i]-L[i+1],U[i+1]-L[i]));while((low-a)%s)low++;while((high-a)%s)high--;
if(t===2){low=a;high=b;}if(!R.size)throw Error(i);
let v=Math.min(...R),w=Math.max(...R);next.push(R);lo.push(low);hi.push(high);
if(w<high){counts[0]++;if(w<=1&&high>1)counts[1]++;if(!ex)ex={t,i,w,high,p:p.slice(i,i+t+2),parents:[...A[i]].map(String)+' / '+[...A[i+1]].map(String),old:[L[i],U[i],L[i+1],U[i+1]],screen:[a,b,s]}}if(v>low)counts[2]++;if(R.size<(high-low)/s+1)counts[3]++;
}
A=next;U=hi;L=lo;}console.log({counts,ex})
~~~
