# The first local mod-six versus exact-zero minimum split is at depth eight

For ordered mod-three charts of ten and eleven odd labels, use positive half-gaps and one fewer fold than their number. This extends the [depth-five through depth-seven spectra](https://github.com/eliottcassidy2000/math/blob/1e255e7cb5b4dc5974876a0966b409fa4bdec0bf/research/gilbreath_depth6_7_local_wheel_spectra.md). These are exact minima for **admissible integer patterns**, not assertions that each shortest pattern occurs at consecutive primes.

At depths 8 and 9 there are 1020 and 2044 attainable charts, respectively. The four unattainable charts at each depth have only one unlike residue at either endpoint and hence propagate a single nonzero mod-three difference. The seven-wheel raises the minimum for a multiple of three in 302 and 724 charts, respectively, but still never raises the minimum for a multiple of six. At depth 9, the first size where eleven marked positions can fill the eleven-wheel, adding that wheel raises **none** of the three minima (mod 3, mod 6, exact zero). The maximal admissible exact-zero half-spans over all attainable charts are 36 and 42.

There is exactly one chart at depth 8 where the best mod-six half-span differs from the best exact-zero one, and none at depth 9. For `2212211211`, half-span 25 attains apex 6 with half-gaps `3,1,2,3,1,3,2,1,9`. No lift there gives zero. Half-span 28 is the exact-zero minimum; the consecutive primes 783743–783799 attain it. The initial scan through 70 million missed the half-span-25 pattern, but [Ramanujan found it on consecutive primes](https://github.com/eliottcassidy2000/math/blob/e12eedeae2ab3de7009c810d024b726268f3e9a1/research/ramanujan_gilbreath_depth8_first_consecutive_prime_six.md) from 20,638,938,539 to 20,638,938,589 with apex 6. Both minima in this exceptional chart are therefore sharp on actual primes. [Hadamard also independently replayed its 220 short integer candidates](https://github.com/eliottcassidy2000/math/blob/efb3c4a08effa963965a791cde569c9a4c919b3f/research/gilbreath_depth8_exception_220_composition_certificate.md).

## Replay
```js
const z=(()=>{
function scan(n,B) {
const W=1<<n, result=Array.from({length:W},()=>Array(7).fill(null)),G=[],T=new Uint8Array(n-1);
const Q=[5,7,11].filter(p=>p<=n);
function run(s,h,mask,masks,b){
if(h===n-1){for(let i=0;i<h;i++)T[i]=G[i];for(let m=h-1;m;m--)for(let i=0;i<m;i++)T[i]=Math.abs(T[i+1]-T[i]);
let v=T[0];if(v%3)return;
let k=result[b],w=Q.map((q,i)=>masks[i]!==((1<<q)-1));const all=w.every(Boolean);
function mark(i){if(!k[i]||k[i][0]>s)k[i]=[s,G.slice(),v]}
mark(0); if(w[0])mark(1);if(w[0]&&w[1])mark(2);if(all){mark(3);if(v%6===0)mark(4);if(!v)mark(5);}
if(w[0]&&w[1]&&v%6===0)mark(6);return;
}
for(let x=1;x<=B-s-(n-2-h);x++){const t=s+x,r=(mask+2*x)%3;if(!r)continue;G.push(x);run(t,h+1,r,masks.map((v,i)=>v|1<<(2*t%Q[i])),(b<<1)|(r-1));G.pop();}
}
for(let i=1;i<=2;i++)run(0,0,i,Q.map(()=>1),i-1);
const word=i=>i.toString(2).padStart(n,"0").replace(/./g,x=>String(+x+1));
const bad=[],counts=Array(7).fill(0),max=Array(7).fill(0),raised=[];
for(const [i,x] of result.entries()){
if(!x[5])bad.push(word(i));
for(let j=0;j<7;j++)if(x[j]){counts[j]++;max[j]=Math.max(max[j],x[j][0]);}
if(x[1]&&x[2]&&x[1][0]<x[2][0])raised.push([word(i),x[1][0],x[2][0],x[4][0],x[5][0]]);
}
return {counts,max,bad,raised,result};
}
return [scan(10,38),scan(11,42)]
})(), wants=[[10,1020,302,36],[11,2044,724,42]];
function assert(x){if(!x)throw Error("minima")}
for(const [i,q] of z.entries()){
 const [n,size,raised,peak]=wants[i],t=q.result.filter(x=>x[5]);
 assert(t.length===size&&q.bad.length===4&&q.raised.length===raised&&q.max[5]===peak);
 assert(t.every(x=>x[4][0]===x[6][0]));
 assert(t.every(x=>x[2][0]===x[3][0]));
 assert(t.filter(x=>x[4][0]!==x[5][0]).length===1-i);
 if(i===0){const r=q.result[parseInt("2212211211".replace(/./g,x=>+x-1),2)];assert(r[4][0]===25&&r[4][2]===6&&r[5][0]===28)}
}
function prime(x){if(x<2)return false;for(let j=2;j*j<=x;j++)if(!(x%j))return false;return true}
const P=Array.from({length:57},(_,i)=>783743+i).filter(prime);
assert(P.length===10&&P.map(x=>x%3).join("")==="2212211211");
let a=P.slice(1).map((x,i)=>(x-P[i])/2);
while(a.length>1)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));
assert(a[0]===0);
```
