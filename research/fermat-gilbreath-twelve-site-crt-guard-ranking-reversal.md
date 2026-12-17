
# Twelve-site residue-zero prime runs: a permanent reversal in the CRT guard ranking

Allow consecutive-prime marks spaced by 6 or 12, with at most four gaps of 12. The question here is which twelve-site template is best to search once a CRT bank must certify that **every intervening site is composite**. This refines the [actual eleven-site census](https://github.com/eliottcassidy2000/math/blob/f53258aec04ce8c1250952873d6549d48bbe9863/research/fermat-gilbreath-four-exception-eleven-actual-trillion-sharp.md), not the Gilbreath leading wall.

There are eight admissible twelve-site words, in four reflection pairs. Every one spans 90 and uses all four gaps of 12. Use the little-endian 11-bit 12-gap mask as the word name. For cutoff P, count every residue class mod the P-primorial in which the 12 marked sites avoid all primes ≤P and every omitted even offset is hit by one of them. The offset is even relative to an odd start, so its absolute parity is odd. Such a class certifies consecutivity **if** the marks are prime and the start exceeds P.

| Reflection pair | Through 41 | Through 43 | Through 47 | Through 53 |
|---|---:|---:|---:|---:|
| 141 / 1416 | 0 | 7,538 | 1,467,384 | 179,100,924 |
| 282 / 708 | 954 | 153,479 | 15,749,211 | **1,385,961,341** |
| 354 / 564 | 82 | 26,782 | 3,929,667 | 429,368,409 |
| 785 / 1094 | **1,154** | **162,460** | **15,819,414** | 1,326,989,062 |

Counts are per oriented shape. **41** is the first workable largest guard. The 785/1094 pair wins through the first three workable cutoffs, but **282/708 wins at 53 and every higher guard cutoff**. The latter pair ties 354/564 in raw marked-prime singular series; its certifiable classes beat that tie. Before asking for consecutive primes, both raw leaders have 420 endpoint-safe phases through 19 and the early guard winner has only 140. For primes above 13 all twelve marked offsets are distinct modulo p, so further prime factors do not alter the raw relative score. Neither a count of CRT classes nor a singular-series prediction proves an actual run.

## Exact propagation after 43

An added prime p≥47 cannot divide the difference of two distinct even offsets in [0,90]: such a difference would be at least 2p. Thus when there are r unguarded offsets, exactly r of the p−12 safe extensions mark a new hole, each separately; p−12−r leave the hole count unchanged. If H_r counts classes with exactly r unguarded offsets, the next distribution is
`H'_r=(p−12−r)H_r+(r+1)H_(r+1)`.
In particular the signed difference between two distributions obeys the same recurrence. The small-prime seed at 43 is computed by an ordinary mask recursion, recording every choice including neutral residues.

The difference 282 minus 785 is positive in every nonempty bin r≥1 at 43. Its bin zero is −8,981 there, −70,203 at 47, and +58,972,279 at 53. After 53 all bins are nonnegative and bin zero stays strictly positive. Against 141, coordinate-wise dominance already holds at 43. Against 354 all cumulative differences Σ_{r≤k}(H_r(282)−H_r(354)) are nonnegative at 43, with bin zero strictly positive. If C_k denotes such a cumulative difference, its recurrence is `C'_k=(p−13−k)C_k+(k+1)C_(k+1)`; it preserves the dominance and strictness. This proves the infinite-cutoff ranking without a truncation guess. Reflection merely shifts/negates residues and preserves all counts.

## Replay

```js
const P=[2,3,5,7,11,13,17,19,23,29,31,37,41,43],T=[];
for(let m=0;m<2048;m++){
 if(m.toString(2).replaceAll("0","").length>4)continue;
 const L=[0];for(let i=0;i<11;i++)L.push(L.at(-1)+6+6*(m>>i&1));
 if(P.every(p=>new Set(L.map(o=>o%p)).size<p))T.push([m,L]);
}
if(T.map(([m])=>m).join()!=="141,282,354,564,708,785,1094,1416")throw Error("shapes");
const pc=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
function hist(L){
 const H=Array.from({length:44},(_,i)=>2*i+2).filter(x=>!L.includes(x));
 const K=H.map((_,i)=>1n<<BigInt(i));
 let M=new Map([[(1n<<BigInt(H.length))-1n,1n]]);
 for(const p of P){let U=new Map(),F=new Map();
  for(let r=0;r<p;r++)if(L.every(o=>(o+r)%p)){
   let b=H.reduce((s,h,i)=>s|((r+h)%p===0?K[i]:0n),0n);
   F.set(b,(F.get(b)??0n)+1n);
  }
  for(const [s,n] of M)for(const [x,b] of F){const y=s&~x;U.set(y,(U.get(y)??0n)+n*b);}
  M=U;
  if(p===37&&M.has(0n))throw Error("earlier certificate");
  if(p===41&&M.get(0n)!==[undefined,954n,82n,82n,954n,1154n,1154n,undefined][T.findIndex(x=>x[1]===L)])throw Error("41");
 }
 const A=Array(12).fill(0n);for(const [m,n] of M)A[pc(m)]+=n;
 return A;
}
const V=T.map(([,L])=>hist(L)), table=[43,47,53].map((p,i)=>{
 if(i)for(let j=0;j<V.length;j++)V[j]=V[j].map((x,r)=>BigInt(p-12-r)*x+BigInt(r+1)*(V[j][r+1]??0n));
 return V.map(x=>Number(x[0])).join();
});
if(table.join(";")!=="7538,153479,26782,26782,153479,162460,162460,7538;1467384,15749211,3929667,3929667,15749211,15819414,15819414,1467384;179100924,1385961341,429368409,429368409,1385961341,1326989062,1326989062,179100924")throw Error(table);
const H0=T.map(([,L])=>hist(L));let s=0n;
for(let i=0;i<12;i++){
 if(H0[1][i]<H0[0][i]||(i>0&&H0[1][i]<H0[5][i]))throw Error("bin dominance");
 s+=H0[1][i]-H0[2][i];if(s<0n)throw Error("tail dominance");
 if(V[1][i]<V[5][i])throw Error("53 dominance");
}
```
