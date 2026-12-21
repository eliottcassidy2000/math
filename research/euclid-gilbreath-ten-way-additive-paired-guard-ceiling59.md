# Ten-way additive roots: a sharp paired-switch guard ceiling of 59

The [ten-way history lift](https://github.com/eliottcassidy2000/math/blob/2c68808a7570184da72fdde1276019a514a5fbef/research/euclid-gilbreath-ten-way-single-parameter-prime-lift.md) previously used large guards. The [free-root ceiling is 53](https://github.com/eliottcassidy2000/math/blob/81d9f1dff9a38c1558cf77a80d77b6dee69af86a/research/euclid-gilbreath-ten-way-sharp-free-guard-ceiling53.md). Here additive roots suffice with ceiling **59**. This is sharp within the following precise architecture: partition each coordinate's moving sites into opposite-shore pairs, give each pair its own distinct prime depending only on that coordinate, and cover any remaining exterior holes by common phases at unused primes.

There are eight switch primes, whose residues are the negatives of the listed offset omitted on that shore. The order in the offset pair is the site **retained** by bit 0, then by bit 1; so negate the opposite one.

| Coordinate | Prime | Offset pair |
|---|---:|---|
| x | 29 | 118,114 |
| y | 31 | 160,156 |
| z | 41 | 154,150 |
| z | 23 | 168,126 |
| z | 53 | 178,136 |
| history | 37 | 48,28 |
| history | 47 | 70,58 |
| history | 59 | 88,84 |

Add constant root phases 10,8,4,40 at primes 13,17,19,43 respectively. This covers all six exterior holes not already covered by the original wheel. At ceiling 53 the 1,031 eligible switch matchings all fail the remaining common-phase test; at 59 exactly 267 of the 13,363 matchings work. They all need four more constants, so within this architecture the attaining menu uses all twelve primes from 13 through 59. This does **not** exclude a different additive design at ceiling 53.

At all other primes through 270 use a phase preserving the common 35-site envelope. Each active phase depends on only one bit or is constant, so linear CRT gives the required additive shape across roots. Roots may be separated by harmless multiples of the modulus. All 270 forms are then jointly admissible, and their simultaneous consecutive-prime realization remains conditional on Dickson.

## Exact replay

```js
const hist=["849291324","269493324"];
const core=["3534351513212","3534353313212","5312313353432","5334351513212","5334353313212"];
const cc=[3,1,4,2,0],T=[];
for(let h=0;h<2;h++)for(let i=0;i<5;i++){
 let s=0;T.push([h*8+cc[i],[0,...Array.from("2163"+hist[h]+core[i],g=>s+=2*+g)]]);
}
const P=[13,17,19,23,29,31,37,41,43,47,53,59],U=[...new Set(T.flatMap(x=>x[1]))];
const E=Array.from({length:93},(_,i)=>2*i).filter(x=>!U.includes(x)&&[3,5,7,11].every(p=>(958+x)%p));
const d=[1,2,4,8].map(b=>[0,1].map(j=>U.filter(u=>T.every(([k,v])=>v.includes(u)===((k&b?1:0)===j))).sort((a,b)=>a-b)));
function counter(B){
 let Q=P.filter(p=>p<=B),trials=0,feasible=0,least=Infinity;
 let J=d.map(([a,b],j)=>a.map(u=>b.map(v=>Q.filter(p=>T.every(([x,L])=>L.every(s=>(s-(x>>j&1?u:v))%p))))));
 function done(A,used){
  trials++;
  let e=E.filter(s=>T.some(([b])=>A.every(([j,p,u,v])=>(s-(b>>j&1?u:v))%p)));
  let D=new Map([[0,0]]),all=(1<<e.length)-1;
  for(let p of Q)if(!used.has(p)){
   let masks=new Set();
   for(let r=0;r<p;r++)if(U.every(x=>(r+x)%p)){
    let m=e.reduce((a,s,i)=>a|(((r+s)%p===0)<<i),0);if(m)masks.add(m);
   }
   let G=new Map(D);for(let [x,n] of D)for(let m of masks)G.set(x|m,Math.min(G.get(x|m)??Infinity,n+1));D=G;
  }
  if(D.has(all)){feasible++;least=Math.min(least,D.get(all));}
 }
 function dfs(j,i,used,per,A){
  if(j===4){done(A,used);return;}if(i===d[j][0].length){dfs(j+1,0,used,0,A);return;}
  for(let k=0;k<d[j][1].length;k++)if(!(per>>k&1))for(let p of J[j][i][k])if(!used.has(p)){
   used.add(p);A.push([j,p,d[j][0][i],d[j][1][k]]);dfs(j,i+1,used,per|(1<<k),A);A.pop();used.delete(p);
  }
 }
 dfs(0,0,new Set,0,[]);return [trials,feasible,least===Infinity?null:least];
}
if(JSON.stringify(counter(53))!=="[1031,0,null]"||JSON.stringify(counter(59))!=="[13363,267,4]")throw Error("ceiling");
const A=[[0,29,118,114],[1,31,160,156],[2,41,154,150],[2,23,168,126],[2,53,178,136],[3,37,48,28],[3,47,70,58],[3,59,88,84]];
for(let [b,W] of T){
 let R={13:10,17:8,19:4,43:40};
 for(let [j,p,u,v] of A)R[p]=p-((b>>j&1?u:v)%p);
 for(let x=0;x<=184;x+=2){
  let ok=[3,5,7,11].every(p=>(958+x)%p)&&Object.entries(R).every(([p,r])=>(r+x)%p);
  if(Boolean(ok)!==W.includes(x))throw Error("literal certificate");
 }
}
```
