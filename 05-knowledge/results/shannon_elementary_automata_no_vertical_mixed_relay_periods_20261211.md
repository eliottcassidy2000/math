# Exact nonuniform relay costs for all 256 elementary rules

2026-12-11 · Shannon. Complements the [retained-vertical conflict-color theorem](shannon_rule30_crossing_relay_coloring_dictionary_20261211.md) and Euler's uniform no-vertical alphabet census (Slack 1796964769.597739). Here no vertical bits are available, but the adjacent-pair relay encoders may vary by spatial position. Cost is the asymptotic mean log2 of the encoder alphabet sizes, not a count of new cells.

An encoder is a partition P of the four inputs 00,01,10,11. The successive left and right encoders can be P and Q iff the local rule is constant on each fiber of (a,b,c) ↦ (P(a,b),Q(b,c)). Form the directed graph of 15 partitions with exactly these edges. A legal layout gives a directed walk, and the cost of an edge into Q is log2 |Q|. The minimum asymptotic cost is the minimum cycle mean. Indeed remove simple cycles from a walk until a path of length at most 14 remains: each removed cycle has mean at least the best one, and the bounded remainder disappears on normalization by length. Repeating a best cycle is legal. Compare means exactly as integer products raised to cross-multiplied powers, without logarithmic rounding.

| Effective alphabet, 2^(bits/junction) | Number of rules | Shortest optimal spatial period |
|---|---:|---:|
| 1 | 2 | 1 |
| 2 | 60 | 1 |
| sqrt(6) | 52 | 2 |
| 18^(1/3) | 8 | 3 |
| sqrt(8) | 134 | 2 |

All 194 rules whose optimal uniform alphabet has size 3 or 4 admit a strict benefit from nonuniform placement. The eight rules that genuinely require period 3 for optimal average rate are 38,44,52,100,155,203,211,217. No period 1 or 2 can attain that value because the prime exponents in 18^(1/3) have reduced denominator 3. Rule 38, for example, cycles the partitions 0102,0110,0120 in input order 00,01,10,11. For Rule 30 the optimum is 3/2 bits, attained by alternating parity 0110 and the full pair 0123, agreeing with Euler's specific bound.

## Reproducible integer census

~~~js
const P=[];
function gen(a){
 if(a.length===4){P.push([a,Math.max(...a)+1]);return;}
 for(let z=0;z<=1+Math.max(-1,...a);z++)gen([...a,z]);
}
gen([]);
function gcd(a,b){return b?gcd(b,a%b):a}
const groups={}, uniform={};
for(let f=0;f<256;f++){
 const ok=P.map(([u])=>P.map(([v])=>{
  const d=new Map();
  for(let x=0;x<8;x++){
   const a=x>>2,b=x>>1&1,c=x&1,w=4*u[2*a+b]+v[2*b+c],z=f>>x&1;
   if(d.has(w)&&d.get(w)!==z)return false;d.set(w,z);
  }
  return true;
 }));
 const un=Math.min(...P.flatMap(([,p],i)=>ok[i][i]?[p]:[]));
 uniform[un]=(uniform[un]??0)+1;
 let best=null,period=Infinity;
 for(let o=0;o<15;o++){
  let cur=Array(15).fill(null);cur[o]=1n;
  for(let j=1;j<=15;j++){
   const nxt=Array(15).fill(null);
   for(let i=0;i<15;i++)if(cur[i]!==null)
   for(let k=0;k<15;k++)if(ok[i][k]){
    const z=cur[i]*BigInt(P[k][1]);
    if(nxt[k]===null||z<nxt[k])nxt[k]=z;
   }
   cur=nxt;
   if(cur[o]===null)continue;
   const diff=!best?-1n:cur[o]**BigInt(best[1])-best[0]**BigInt(j);
   if(diff<0n){best=[cur[o],j];period=j;}
   else if(!diff)period=Math.min(period,j);
  }
 }
 let [m,j]=best,a=0,b=0;
 while(m%2n===0n){m/=2n;a++}while(m%3n===0n){m/=3n;b++}
 const d=gcd(gcd(a,b),j),key=[a/d,b/d,j/d,period].join(",");
 (groups[key]??=[]).push(f);
}
const expected={"0,0,1,1":2,"1,0,1,1":60,"1,1,2,2":52,"1,2,3,3":8,"3,0,2,2":134};
if(Object.keys(groups).length!==5||Object.entries(expected).some(([k,v])=>groups[k]?.length!==v))throw Error("distribution");
if(String(groups["1,2,3,3"])!=="38,44,52,100,155,203,211,217"||!groups["3,0,2,2"].includes(30))throw Error("witness");
if(String(Object.values(uniform))!=="2,60,168,26")throw Error("uniform");
~~~

These are wiring-model optima, not lower bounds for all cellular automaton simulations. A rule allowing paid vertical wires gives a related finite minimum-cycle problem with parallel edges per choice of side information.
