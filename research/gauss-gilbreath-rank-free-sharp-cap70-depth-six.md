# Sharp Gilbreath cap 70 at depth six without ranks or gap reads

Extending [Cauchy's rank-free cap 71](https://github.com/eliottcassidy2000/math/blob/88d9a1cf81bc76e729e9cf7a0d8e62f312ec481a/research/cauchy-gilbreath-rank-free-sharp-cap71-depth-five.md), a single unindexed prime witness chain of **125,708 jumps**, **59 proper-divisor records** and **7 additional prime witnesses** certifies the sharp profile **77, 74, 73, 72, 72, 71, 70** on the prime segment from 3 to 16,290,089. The index length, indexed parity word and individual prime-gap values are not verification inputs. The separate head and attainment traces are checked locally by primality and adjacency. In particular this is not the [indexed eight-bit cap-70 patch](https://github.com/eliottcassidy2000/math/blob/48bd0a6b8e89a11ef43512513f3ca105d6212a2c/research/erdos-gilbreath-cap70-mod3-eight-bit-optimum.md), and it is not an infinite bound or a wall certificate.

## Argument

Each true consecutive-prime gap is contained in one jump of any unindexed chain of primes between the segment endpoints. All but nine transitions here are at most 142. Any bad word in the lists below has some raw half-gap at least 72, a fact checked before making any placement. So pin that letter within one of the nine long transitions; the relative gaps then force all other endpoint addresses. A named prime inside a proposed open gap or a proper divisor of a proposed endpoint rules out that placement. Treat the unique word starting at 3 separately; all later prime labels avoid 0 mod 3.

Enumerate row violations inductively and retain only words that obey already proved caps on proper rows. To forbid 72 on row five, every bad word has a path of parents of value 72 back to row three. To forbid 71 on row six, at each peeled edge one parent must still be at least 71, since nonnegative absolute differences do not exceed the larger input. Start at width four with one of 356 admissible row-three words of value 71 or 72 and extend on either side, enforcing the previous row envelope at every subcell. The widths four to seven successively give 356, 1,140, 2,680 and 7,048 words. This is the integer version of retaining only the active cone: a raw face may be peeled only after a marked high parent pays the required bound.

| Target depth | Word count | Placed candidates | Survive chain alone |
|---:|---:|---:|---:|
| 1 | 2 | 6 | 6 |
| 2 | 4 | 24 | 6 |
| 3 | 44 | 316 | 48 |
| 5 | 596 | 8280 | 473 |
| 6 | 7048 | 116975 | 4319 |

The head and sharpness windows in the replay are separate from the common extra witness bank. No minimality of the witness bank is asserted. The three imported ingredients play distinct roles: [exception cones](gauss-gilbreath-exception-patch-cap-depth-frontier.md) localize the integer fold, [guarded upper shells](gauss-gilbreath-protected-upper-cap-shell.md) explain the monotone cap mechanism, and [multivertex tensor cuts](gauss-gilbreath-exact-multivertex-tensor-cut.md) illustrate why support overlap is required rather than a marginal statistic. The evidence used here is the actual set of integer endpoint addresses and their witnesses.

## Replay

The sieve generates/rechecks the sparse witnessing chain; it is not used to decide all the hypothetical placed words by testing their primality. Their removal is only through membership in the certified prime bank or one of the displayed divisibility records. The small sharpness and head checks are exceptions and are checked directly as stated.

```js
const marks=[[2010733,2010881],[4652353,4652507],[6034247,6034393],[7230331,7230479],[8421251,8421403],[11113933,11114087],[11981443,11981587],[13626257,13626407],[15203977,15204131]];
const checks=[[15203957,0],[11113913,0],[15204137,13],[4652347,7],[11114095,5],[8421415,5],[4652515,5],[15204139,103],[8421247,59],[4652345,5],[13626409,2003],[11114123,0],[8421413,7],[4652533,0],[11113927,11],[13626253,73],[8421245,5],[15203971,19],[11114083,23],[2010731,317],[7230329,223],[11113937,17],[8421409,17],[4652503,691],[15203969,11],[2010883,7],[7230485,5],[4652567,0],[11114105,5],[4652357,1237],[13626419,23],[11113925,5],[13626241,61],[4652551,0],[11114089,7],[13626421,739],[4652527,11],[4652539,983],[13626245,5],[11114135,5],[7230487,11],[4652543,7],[4652531,13],[11114119,389],[4652579,0],[2010715,5],[2010899,11],[4652545,5],[11114137,47],[4652351,11],[11113931,29],[15203975,5],[4652509,17],[15204133,7],[4652341,601],[4652519,349],[11114099,191],[15204143,1951],[11114107,17],[11114111,1559],[7230325,5],[4652537,701],[11114129,13],[11114131,7],[4652561,881],[4652573,31]];
function verify70(marks, checks=null) {
const C=[77,74,73,72,72,71,70], M=16290089,fac=new Uint16Array(M+1);
for(let q=3;q*q<=M;q+=2)if(!fac[q])for(let x=q*q;x<=M;x+=2*q)if(!fac[x])fac[x]=q;
const prime=x=>x>=3&&x<=M&&(x&1)&&!fac[x];
const chain=new Set([3]);let x=3;
for(let [u,v] of [...marks,[M,M]]){
 if(!prime(u)||!prime(v)||x>u||v-u>154)throw Error("anchor");
 while(x<u){let y=Math.min(u,x+142);while(y>x&&!prime(y))y-=2;if(y<=x)throw Error("chain");chain.add(y);x=y;}
 chain.add(v);x=v;
}
const chainSize=chain.size-1;
const wheel=w=>[1,2].some(s=>w.every(h=>(s=(s+2*h)%3)!==0));
function f(w,through){let a=w.slice(); for(let r=1;r<w.length;r++)for(let i=0;i<w.length-r;i++){a[i]=Math.abs(a[i]-a[i+1]);if(r<=through&&a[i]>C[r])return -1;}return a[0];}
const W=[[],[],[],[],[]];
function small(w){switch(w.length){
case 2: if(f(w,0)>74&&wheel(w))W[0].push(w);break;
case 3: if(f(w,1)>73&&wheel(w))W[1].push(w);break;
case 4: if(Math.max(...w)<71||!wheel(w))break;let h=f(w,2);if(h>72)W[2].push(w);if(h===72)W[3].push(w);if(h===71||h===72)W[4].push(w);break;}}
function fill(w,n){if(w.length===n)return small(w);for(let y=1;y<=77;y++)fill([...w,y],n);}
for(let n=2;n<=4;n++)fill([],n);
function extend(T,low,n,through){const next=new Map();for(let w of T)for(let x=1;x<=77;x++)for(let y of [[x,...w],[...w,x]])if(f(y,through)>=low&&wheel(y))next.set(y.join(),y);return [...next.values()];}
W[3]=extend(extend(W[3],72,5,4),72,6,4);
W[4]=extend(extend(extend(W[4],71,5,4),71,6,5),71,7,5);
function inside(q,bank){return q.slice(0,-1).some((v,i)=>{for(let x=v+2;x<q[i+1];x+=2)if(bank.has(x))return true;return false;});}
let all=new Map(), report=[];
for(let T of W){
 const placed=new Map();
 for(let w of T){if(Math.max(...w)<72)throw Error("unmarked");for(let i=0;i<w.length;i++)if(w[i]>=72)for(let [u,v] of marks)for(let t=u;t+2*w[i]<=v;t+=2){let q=[t-2*w.slice(0,i).reduce((a,b)=>a+b,0)];for(let h of w)q.push(q.at(-1)+2*h);if(q[0]>3&&q.at(-1)<=M&&q.every(x=>x%3))placed.set(q.join(),q);}}
 let num=0;for(let [key,q]of placed)if(!inside(q,chain)){all.set(key,q);num++;}
 report.push([T.length,placed.size,num]);
}
const survivors=[...all.values()];
const head=[3,5,7,11,13,17,19,23], sharp=[4652353,4652507,4652513,4652521,4652533,4652551,4652567,4652579];
for(let q of [head,sharp]){
 if(!q.every(prime))throw Error("local primes");for(let i=1;i<q.length;i++)for(let t=q[i-1]+2;t<q[i];t+=2)if(prime(t))throw Error("local gap");
 const w=q.slice(1).map((x,i)=>(x-q[i])/2), v=C.map((_,i)=>f(w.slice(0,i+1),0));if(v.some((h,i)=>h>C[i])||q===sharp&&String(v)!==String(C))throw Error("local profile");
}
if(!checks)throw Error('supply certificate');
const composite=new Set;for(let [x,d]of checks)if(d){if(x%d||d<=1||d>=x)throw Error("not a divisor");composite.add(x);}else{if(!prime(x))throw Error("false prime");chain.add(x);}
if(survivors.some(q=>!q.some(x=>composite.has(x))&&!inside(q,chain)))throw Error("gap");
return {report,chainSize,checks,head,sharp};
}
const r=verify70(marks,checks);
if(r.chainSize!==125708||JSON.stringify(r.report)!==JSON.stringify([[2,6,6],[4,24,6],[44,316,48],[596,8280,473],[7048,116975,4319]]))throw Error("certificate counts");
console.log(r.report);
```
