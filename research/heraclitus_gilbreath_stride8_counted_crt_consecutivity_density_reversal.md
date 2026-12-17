# Counting CRT consecutivity classes reverses the stride-eight template ranking

[Gauss](https://github.com/eliottcassidy2000/math/blob/152db7ad5505fb6cc57b895b40e6520c0db740be/research/gilbreath-stride-eight-sharp-largest-crt-guard-prime.md) proved that 43 is the sharp guard ceiling for any endpoint. The [raw prime-tuple winners](https://github.com/eliottcassidy2000/math/blob/eff3dec5e35c851ea8a0ed8568022eb054aeda53/research/heraclitus_gilbreath_stride8_endpoint_local_density_and_prime_banks.md) need 47. But even after 47 is available, those raw winners are poor choices if the search requires an explicit guard certificate on each tested residue class.

Count *all* legal start classes modulo the product of the odd primes through Q (with starts also odd) that cover every skipped odd address. Write A for that count and D_Q=∏_{3≤p≤Q}(p−ν_p) for the number of classes that merely keep every selected address a unit. The conditional Hardy–Littlewood coefficient restricted to the covered classes is the original coefficient times **A/D_Q**. At Q=47 the two menus have:

| Menu | Certified template count | A on the best restricted reflection pair | A on the raw-score winning pair | Best restricted coefficient / raw-winner restricted coefficient |
|---|---:|---:|---:|---:|
| 27 unrestricted | 60 | 1,956 | 50 | 978/25 = 39.12 |
| 25 no-jump | 16 | 1,111 | 32 | 13322405/397056 ≈ 33.553 |

The maximizing reflection pair in each menu is unchanged from cutoff 43, where their A counts are 24 and 9, respectively. One representative of each best pair, as offset words:
```
2,4,4,0,0,2,0,4,4,2,0,2,2,0,2,2,4,2,0,0,4,2,4,4,0,0,2
0,2,2,4,4,2,4,2,2,0,2,0,0,2,0,0,2,2,4,4,2,4,4,2,0
```

## Why count A, and how

For each odd guard prime p, choose one residue that hits no selected prime address. Its mask records just the skipped odd addresses it forces composite (for a sufficiently large start). A complete cover produces one class by CRT after all guard-prime residues are chosen. When a residue hits no hole it is still a legitimate choice, and different such residues must be counted. Halving the relative even positions is invertible mod every odd guard prime.

At a state keep the unmet holes and the unused primes. If any hole has no possible remaining guard, the count is zero. If it has just one possible guard prime, that prime's residue is forced. Otherwise choose one candidate prime and branch on **all** its residues, including ones not covering the chosen hole. This partitions the assignments without counting a certificate twice. Group equal coverage masks with their multiplicities. Once no hole remains, multiply the legal-residue counts at all unused primes. The replay uses the full tuple score ∏_{p≤212}(p−ν_p), divides out D_Q, then multiplies by A; all other factors are common within each menu at a given cutoff. Under Hardy–Littlewood in each fixed start progression, every legal class contributes the same fraction 1/D_Q of the original tuple constant because all selected addresses are units there. This is a conditional comparison of the **certified** subpopulations, not the asymptotic ranking without that extra search restriction. No new actual prime packet is claimed.

## Replay

```js
function crt(x,P){let X=x.map(t=>t/2),S=new Set(X),holes=Array.from({length:X.at(-1)+1},(_,i)=>i).filter(h=>!S.has(h)),bits=holes.map((h,i)=>1n<<BigInt(i)),maps=[],lst=holes.map(()=>[]),caps=[];
for(let j=0;j<P.length;j++){const p=P[j],bm=1<<j,occupied=new Set(X.map(h=>h%p)),m=new Map();let vec=Array(p).fill(0n);for(let i=0;i<holes.length;i++)if(!occupied.has(holes[i]%p)){vec[holes[i]%p]|=bits[i];lst[i].push([j,holes[i]%p,bm]);}for(let r=0;r<p;r++)if(!occupied.has(r))m.set(vec[r],(m.get(vec[r])??0n)+1n);maps.push([m,vec]);caps.push(BigInt(p-occupied.size));}
const memo=Array.from({length:1<<P.length},()=>null);let calls=0;
function solve(mask,need){calls++;if(!need){let a=1n;for(let j=0;j<P.length;j++)if(mask>>j&1)a*=caps[j];return a;}let m=memo[mask];if(!m)m=memo[mask]=new Map();if(m.has(need))return m.get(need);let best=null;for(let i=0;i<holes.length;i++)if(need&bits[i]){let L=lst[i].filter(x=>x[2]&mask);if(!L.length){m.set(need,0n);return 0n}if(!best||L.length<best.length)best=L;}let [j,r,b]=best[0], v=0n;if(best.length===1)v=solve(mask^b,need&~maps[j][1][r]);else for(let [z,k] of maps[j][0])v+=k*solve(mask^b,need&~z);m.set(need,v);return v;}
let A=solve((1<<P.length)-1,(1n<<BigInt(holes.length))-1n);return {A,D:caps.reduce((a,b)=>a*b,1n),calls};}
const gcd=(a,b)=>b?gcd(b,a%b):a;
const prime=p=>{for(let q=2;q*q<=p;q++)if(p%q===0)return false;return p>=2};
const P=Array.from({length:213},(_,i)=>i).filter(prime);
function templates(n,near){
 const M=new Map();
 for(let a=0;a<105;a++){
  const g=Array.from({length:n},(_,j)=>[0,2,4].filter(e=>gcd(a+8*j+e,105)===1));
  if(g.some(v=>!v.length))continue;
  function dfs(w){
   const j=w.length;
   if(j<n){for(const e of g[j])if(!near||!j||Math.abs(e-w[j-1])<=2)dfs([...w,e]);return;}
   const x=w.map((e,i)=>8*i+e-w[0]),s=P.map(p=>p-new Set(x.map(v=>v%p)).size);
   if(s.every(v=>v>0))M.set(x.join(),{x,w,S:s.reduce((a,b)=>a*BigInt(b),1n)});
  }dfs([]);
 }
 return [...M.values()];
}
function pricing(n,near,Q,C,winA,rawA,num,den){
 const t=templates(n,near);
 const bestRaw=t.reduce((m,z)=>z.S>m?z.S:m,0n),G=P.filter(p=>p>2&&p<=Q);
 let W=0n,V=0n,all=0,exact=0,raw=null;
 for(const v of t){
   const {A,D}=crt(v.x,G);if(!A)continue;all++;const score=A*(v.S/D);
   if(v.S===bestRaw){if(A!==rawA)throw Error("raw pairs");raw=score;}
   if(score>W){W=score;V=A;exact=0;}if(score===W)exact++;
 }
 if(exact!==2||all!==C||V!==winA||(num&&(!raw||den*W!==num*raw)))throw Error("cutoff census");
}
pricing(27,false,43,8,24n,0n,0n,1n);
pricing(25,true,43,6,9n,0n,0n,1n);
pricing(27,false,47,60,1956n,50n,978n,25n);
pricing(25,true,47,16,1111n,32n,13322405n,397056n);
```
