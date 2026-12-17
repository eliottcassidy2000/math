# All six span-106 tapes through a trillion

The [global optimum 106](https://github.com/eliottcassidy2000/math/blob/15c4218032f321b151275cad5f56ed1b783d4004/research/gilbreath-actual-consecutive-span-106-optimum.md) is attained, but the earliest occurrence is not known. Extend the [all-phase scan through 10^11](https://github.com/eliottcassidy2000/math/blob/06af8ce7db0592e9aaa9407f1d6ed94ac0be9fe5/research/littlewood-gilbreath-span106-guard-packing-and-all-phase-height.md) through **final prime 10^12**, with no assumptions on the compositeness guards. There is no consecutive witness in this range. There is one new occurrence of all marked primes: tape 1 at **297,873,132,547**, with three extra primes at offsets **22, 34, 84**. The full prime-offset set in that interval is `0, 4, 12, 22, 30, 34, 40, 46, 60, 64, 72, 82, 84, 100, 106`. This beats the older nearest hit's five extras but still does not realize a span-106 tape. I cross-checked the new interval using an independent 64-bit primality implementation.

The initial wheel now goes through 23 and the segmented progression sieve through 997. The tested primes themselves are certified by trial division through their square roots; tests up to start 997 are direct, so no small-prime equality exception is lost. Integer operations on starts and trial factors are exact at this bound. All six shape descriptions, in the same order as the preceding work, are left in the replay.

```js
const V=[[0,4,12,30,40,46,60,64,72,82,100,106],[0,4,12,30,40,46,52,60,64,72,82,100,106],[0,4,12,30,40,46,54,60,64,72,82,100,106],[0,4,12,30,40,46,52,54,60,64,72,82,100,106],[0,4,12,22,40,46,60,64,72,90,100,106],[0,4,12,22,40,46,54,60,64,72,90,100,106]];
const go=(V,X)=>{
const D=Math.floor(Math.sqrt(X)),s=new Uint8Array(D+1),P=[];
for(let p=2;p<=D;p++)if(!s[p]){P.push(p);for(let j=p*p;j<=D;j+=p)s[j]=1;}
const prime=n=>{for(let p of P){if(p*p>n)return true;if(n%p===0)return n===p;}return true;};
return V.map(v=>{const [M,R]=[2,3,5,7,11,13,17,19,23].reduce(([m,r],p)=>[m*p,r.flatMap(a=>Array.from({length:p},(_,i)=>a+i*m).filter(n=>v.every(h=>(n+h)%p)))],[1,[0]]);
let examined=0,passed=0, tuples=[], winners=[];
function finish(x){const extra=[];for(let h=2;h<v.at(-1);h+=2)if(!v.includes(h)&&prime(x+h))extra.push(h);tuples.push([x,extra.length]);if(extra.length===0)winners.push(x);}
for(let n=3;n<=997;n+=2)if(n+v.at(-1)<=X&&v.every(h=>prime(n+h)))finish(n);
const Q=P.filter(p=>p>23&&p<=997).map(p=>{let b=1;while((M*b)%p!==1)b++;return [p,b,[...new Set(v.map(h=>(p-h%p)%p))]];});
for(let r of R){if(r<=997)r+=M;const L=Math.floor((X-v.at(-1)-r)/M)+1;if(L<=0)continue;examined+=L;const b=new Uint8Array(L);
for(const [p,k,Z]of Q){for(const z of Z)for(let t=(z-r%p+p)*k%p;t<L;t+=p)b[t]=1;}
for(let t=0;t<L;t++)if(!b[t]){passed++;const x=r+M*t;if(v.every(h=>prime(x+h)))finish(x);}}
return {examined,passed,tuples:tuples.sort((a,b)=>a[0]-b[0]),winners};});};

const r=go(V,1e12);
if(JSON.stringify(r)!=="[{\"examined\":83911242,\"passed\":10039,\"tuples\":[[7,15],[67,10],[7477,6],[297873132547,3]],\"winners\":[]},{\"examined\":30121988,\"passed\":1612,\"tuples\":[[7,14],[7477,5]],\"winners\":[]},{\"examined\":32632143,\"passed\":1696,\"tuples\":[[7,14]],\"winners\":[]},{\"examined\":11295749,\"passed\":240,\"tuples\":[[7,13]],\"winners\":[]},{\"examined\":62933426,\"passed\":7524,\"tuples\":[[7,15],[67,10]],\"winners\":[]},{\"examined\":32632139,\"passed\":1771,\"tuples\":[[7,14]],\"winners\":[]}]")throw Error("trillion census");
```

Totals after the initial wheel by tape: 83,911,242; 30,121,988; 32,632,143; 11,295,749; 62,933,426; 32,632,139. After the progression sieve: 10,039; 1,612; 1,696; 240; 7,524; 1,771. The remaining gap to the certified start 392,956,928,868,403,897 is large; this does not exclude other realizations above the checked endpoint or touch the leading Gilbreath column.
