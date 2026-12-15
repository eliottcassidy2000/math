# The mod-105 singleton cap forces ordered prime-repeat counts

Use the [mod-105 singleton veto](https://github.com/eliottcassidy2000/each-problem/blob/b1299511a113f3fdf29474da1bbb15617aa59922/gilbreath/three-loss-singleton-parity-run-count-veto.md) and its [stationary cost frontier](https://github.com/eliottcassidy2000/math/blob/0fc35e039c3d26abac2fa6232b6c2a93ec3c611e/research/gilbreath-mod105-singleton-frontier-and-transition-slack.md). These give a marked-vertex count. The analogous mod-15 result couples counts and ordered repeats; at mod 105 there is a new exact implication.

Suppose the hypothetical odd three-loss prime slab is synchronized, H≡−2 mod 105. In the lifted coordinate z=−P/2 mod 105, a half-gap 1+Ht gives increment 2t−1. The starts are units. Let S count isolated unit starts (neither neighbor is a unit), and R₃,R₅ count gaps where the actual endpoint primes agree modulo 3 and 5 respectively. On the entire slab, write D=2Q−N for the net displacement, where Q=∑t. Then
```
25 S − 7 R₃       ≤ 3D + 56,
35 S − 7(R₃+R₅)   ≤ 4D + 77.
```
The endpoint constants are explicit potential ranges, not estimates on prime frequencies. In particular if the singleton maximum S=23049658619 is reached under D≤172872439636, then **R₃≥8232020931** and **R₃+R₅≥16464041864**. Each unit of S below its cap relaxes these lower bounds by about 25/7 and five, respectively.

## Certificate and sharp wheel witness

For units u,v let t₀ be the unique minimum nonnegative quotient with v=u+2t₀−1 mod 105. The repeat bits are t≡2 mod 3 and t≡3 mod 5. They are unaffected by adding 105 to t, so it suffices to check t₀. For each displayed inequality the replay constructs an integer vertex potential F with
```
F(v)−F(u) ≤ c(2t₀−1) − a·1_isolated(u) + 7·repeat_penalty.
```
Summing telescopes. The finite check exhausts every pair of unit vertices. A single 17-step closed walk attains both stationary inequalities with D=105, S=14 and R₃=R₅=5. It can be mixed with cheap two-step bounces to attain equality on the first segment of the singleton cost frontier. Thus on that lowest-cost stationary segment, reaching the vertex limit has a real ordered price, not just an artifact of the particular finite endpoint range. No claim is made that these modular cycles are realized by consecutive primes or that the required repeats have been bounded in short prime intervals.

```js
function setup(W){
const g=(a,b)=>b?g(b,a%b):a,U=Array.from({length:W},(_,i)=>i).filter(i=>g(i,W)===1),S=U.map(u=>Number(g(u-1,W)!==1&&g(u+1,W)!==1));
const edges=U.flatMap((u,i)=>U.map((v,j)=>{const t=((v-u+1)*(W+1)/2%W+W)%W;return {i,j,t,s:S[i],r3:+(t%3===2),r5:+(t%5===3)};}));
function cert(c,a,b,d){
 let F=new Int32Array(U.length);
 for(let n=0;n<U.length;n++){let change=false;for(const {i,j,t,s,r3,r5} of edges){const z=F[i]+c*(2*t-1)-a*s-b*r3-d*r5;if(z<F[j]){F[j]=z;change=true;}}if(!change)return Array.from(F);}
 return null;
}
return {U,S,edges,cert};
}
const z=setup(105);
for(const [c,a,b,d,B] of [[3,25,-7,0,56],[4,35,-7,-7,77]]){
 const f=z.cert(c,a,b,d);
 if(!f||Math.max(...f)-Math.min(...f)!==B)throw Error("potential");
 for(const x of z.edges)if(f[x.j]-f[x.i]>c*(2*x.t-1)-a*x.s-b*x.r3-d*x.r5)throw Error("edge");
}
const cycle=[[4,4],[11,3],[16,2],[19,4],[26,2],[29,3],[34,4],[41,12],[64,4],[71,3],[76,2],[79,4],[86,2],[89,2],[92,3],[97,4],[104,3]];
let D=0,S=0,R3=0,R5=0;
for(let j=0;j<cycle.length;j++){
 let [u,t]=cycle[j],[v]=cycle[(j+1)%cycle.length], i=z.U.indexOf(u);
 if((u+2*t-1)%105!==v||i<0)throw Error("cycle");
 D+=2*t-1;S+=z.S[i];R3+=+(t%3===2);R5+=+(t%5===3);
}
if([D,S,R3,R5].join()!=="105,14,5,5")throw Error("marks");
```
