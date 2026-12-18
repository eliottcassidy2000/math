# The global six-chunk veto needs 11, 17 and 23, but not 19

The [six-chunk coverage frontier](https://github.com/eliottcassidy2000/math/blob/339e65b7dff15eba9403de2c6fa6141b62450f0c/research/hardy-gilbreath-six-chunk-global-prime-wheel-frontier.md) first loses all-nine coverage on extending the consecutive prime wheel through 23. Fix the original wheel {2,3,5,7,13} and allow any subset of {11,17,19,23}. The **unique minimum veto bank** is {11,17,23}. This is an exclusion of all profiles covering the nine wheel addresses, not a covering of individual starts in a fixed profile as in the [six-prime live-carry veto](https://github.com/eliottcassidy2000/math/blob/a8df98fbfe24efd650e38068cff56831f6cb65a2/research/riemann-gilbreath-live-six-chunk-full-profile-and-six-prime-veto.md).

| Optional primes | eligible starts | starts after shift 0 | after shift 294 | after all 32 histograms | full profiles |
|---|---:|---:|---:|---:|---:|
|17,19,23|3,201,981|1,725,132|2,458|1,263|65|
|11,19,23|1,979,414|1,002,832|327|158|10|
|11,17,23|1,229,045|552,068|19|0|0|
|11,17,19|1,912,870|955,663|354|143|10|

Thus all three indispensable primes can be certified by omitting them in turn even with the extra 19 enforced. With the optimal bank, 19 words survive the two endpoints, 18 survive also shift 2, and adding shift 150 excludes them. The certificate uses only the histograms at the two endpoints of each prime window, not the remaining 12 marked shifts. The cap-23 bank with the otherwise redundant 19 had already been able to stop after just the two outer endpoints; this is an explicit trade between prime checks and histogram reads.

## Replay

Use the same exact packed histogram key and odd CRT scan as the frontier. This version does not require consecutive prime tests. Directly check each nonempty profile witness by unpacked digits.

~~~js
const H=[0,294,2,150,152,194,200,222,228,270,42,54,68,80,120,144];
const R=[449,659,1289,1814,2024,2654,3179,3389,4019];
const weights=[1,32,1024,32768,...Array.from({length:8},(_,i)=>1048576*16**i)];
const W=Array.from({length:64},(_,x)=>weights[x&3]+weights[x>>2&3]+weights[x>>4&3]+weights[4+(x&7)]+weights[4+(x>>3)]);
const T=Array.from({length:64},(_,x)=>{let v=0;for(let y=x;y;y>>=2)v+=weights[y&3];for(let y=x;y;y>>=3)v+=weights[4+(y&7)];return v});
function key(x){let h=0;while(x>=64){h+=W[x%64];x=Math.floor(x/64)}return h+T[x]}
const max=64**6;
function scan(primes,quota){
 const cap=primes.at(-1),allow=primes.map(p=>Array.from({length:p},(_,i)=>i).map(r=>H.every(h=>(r+h)%p!==0)));
 const P=4095*2*primes[0]*primes[1],C0=Array.from({length:P/8190},(_,i)=>i*8190);
 function stream(f){for(let j=0;j<R.length;j++){let r=R[j]+(R[j]%2?0:4095);for(let c of C0){let a=r+c;if(!allow[0][a%primes[0]]||!allow[1][a%primes[1]])continue;for(let n=a;n<max;n+=P){let ok=true;for(let s=2;s<primes.length;s++)if(!allow[s][n%primes[s]]){ok=false;break}if(ok)f(n,j);}}}}
 function qual(m){let c=0;while(m){c++;m&=m-1}return c>=quota}let G=new Map(),count=0;stream((n,j)=>{let K=key(n);G.set(K,(G.get(K)||0)|(1<<j));count++});
 let B=[];stream((n,j)=>{let k=key(n);if(qual(G.get(k))) B.push([n,j,String(k)])});const stages=[count,B.length];
 for(let h of H.slice(1)){G=new Map();for(let [n,j,k] of B){let v=k+":"+key(n+h);G.set(v,(G.get(v)||0)|(1<<j));}B=B.flatMap(([n,j,k])=>{let v=k+":"+key(n+h);return qual(G.get(v))?[[n,j,v]]:[]});stages.push(B.length);if(!B.length)break;}
 return {cap,stages,profiles:new Set(B.map(x=>x[2])).size,example:B.length?R.map((_,j)=>B.find(v=>v[1]===j&&v[2]===B[0][2])?.[0]??null):[]};
}
const S=[11,17,19,23], A=S.map((_,i)=>scan(S.filter((_,j)=>i!==j),9));
if(String(A.map(a=>a.profiles))!=="65,10,0,10" ||
 String(A[2].stages)!=="1229045,552068,19,18,0")throw Error("census");
for(let i=0;i<A.length;i++)if(i!==2){
 const Z=A[i].example;
 if(Z.some((n,j)=>n%4095!==R[j]||H.some(h=>[2,3,5,7,13,...S.filter((_,j)=>i!==j)].some(p=>(n+h)%p===0)))
 || H.some(h=>[4,8].some(b=>new Set(Z.map(n=>(n+h).toString(b).split("").sort().join(""))).size!==1)))throw Error("witness");
}
console.log(A);
~~~

The nearby [composite-guard ceiling 89](https://github.com/eliottcassidy2000/math/blob/be1c096b64aeef86250494978f0f9071c2866e32/research/littlewood-gilbreath-cap42-spacing150-exact-guard-ceiling-89.md) is a different optimization on the same two windows: it deliberately covers the interlopers while forbidding all marked hits. The present veto removes multi-address histogram profiles once some marks are forced to hit. Neither yields a prime realization.
