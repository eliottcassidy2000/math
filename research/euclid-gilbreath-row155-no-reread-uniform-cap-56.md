# No-reread uniform row155 distance is at most 2240

[Shannon's 19 disjoint 76-read blocks](https://github.com/eliottcassidy2000/math/blob/df609c0cf4a65824c033b55471665274fa27f977/research/shannon-gilbreath-row155-19-disjoint-blocks-exact-puncture-banks.md) are physical witnesses. With **distinct balanced logical cuts**, the maximum number of uniform distance-40 periods is at most **56**, even if we choose one big equidistant design not decomposable into separate blocks. This improves the least-pair ceiling 75. The certified bracket is 19 through 56; 56 is not claimed attainable.

Average a selected bank under the circuit-preserving coordinate permutations from [the 20-orbit construction](https://github.com/eliottcassidy2000/math/blob/8d5533c1e766c16aa4c079b907314ca8111f49f9/research/gilbreath-row155-all-lies-uniform-cut-period.md), normalizing each cut at word zero. In orbit i of size N_i let x_i be the total selected mass; no rereading gives 0<=x_i<=N_i. Uniform distances are unchanged by averaging. For each orbit T, let a_T be its average separation weighted by −15,24,12,−21 on the four pairs (2,0), (2,1), (3,2), (6,2), with zero-based indices in the published coordinate list. Their weights sum to zero, so sum a_T*x_T=0.

In sorted orbit order, the nonnegative upper-capacity prices are
    z = [0,0,15,30,0,0,15,0,0,8,23,38,0,0,0,0,0,0,0,0].
Every orbit satisfies a_T+z_T >= 2 (verified entirely by integers below). Summing gives 2*number of reads <= sum z_T N_T = 8588, hence at most 4294 reads under equidistance. The period theorem forces uniform distance divisible by 40, with 76 reads per period, giving floor(4294/76)=56. The underlying averaged **fractional** optimization is exactly sharp at 4294 reads and distance 2260: the following attainable orbit masses are integers, but distributing them evenly inside each orbit is in general fractional. They are not a physical bank.

Exact verification (JavaScript):
```js
const C=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400];
const cats=[[2,3,4,5],[7,9],[8],[0],[10,13,14],[6,18,19],[1,11,12,15,16,17]];
const swap=[0,1,3,2,5,4,6];
const z=[0,0,15,30,0,0,15,0,0,8,23,38,0,0,0,0,0,0,0,0];
const mass=[0,0,90,15,24,204,240,0,105,135,90,1,21,657,475,445,0,406,218,1168];
function bit(x){let b=0;while(x){x&=x-1;b^=1}return b}
function key(t){let c=t.map((x,i)=>cats[i].length-x);return [t,c,swap.map(i=>t[i]),swap.map(i=>c[i])].map(a=>a.join("")).sort()[0]}
const g={};
for(let m=1;m<32768;m++){
  const v=C.map(x=>bit(x&m));
  if(v.reduce((a,b)=>a+b,0)!==10)continue;
  const k=key(cats.map(c=>c.reduce((s,i)=>s+v[i],0)));
  (g[k]??=[]).push(m);
}
const G=Object.keys(g).sort().map(k=>g[k]);
if(G.length!==20)throw Error("orbits");
const p=[[2,0,-15],[2,1,24],[3,2,12],[6,2,-21]];
let ub=0;
for(let i=0;i<G.length;i++){
  const N=G[i].length;
  const a=G[i].reduce((s,m)=>s+p.reduce((t,[j,k,w])=>t+w*bit((C[j]^C[k])&m),0),0);
  if(a+z[i]*N<2*N || mass[i]>N)throw Error(i);
  ub+=z[i]*N;
}
if(ub!==8588 || mass.reduce((s,x)=>s+x,0)!==4294)throw Error("bound");
const den=G.reduce((a,b)=>a*BigInt(b.length),1n);
for(let j=0;j<C.length;j++)for(let k=0;k<j;k++){
  const count=G.reduce((s,B,i)=>s+BigInt(mass[i]*B.reduce((t,m)=>t+bit((C[j]^C[k])&m),0))*(den/BigInt(B.length)),0n);
  if(count!==2260n*den)throw Error("fractional primal");
}
```
This is a cap on balanced exactly equidistant logical read banks, not on arbitrary nonuniform fault banks, and not on Gilbreath renewal.
