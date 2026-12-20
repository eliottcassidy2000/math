# Both sheets of the period-24 Riesel wheel are already prime-power obstinate

The [archived Zsigmondy wheel theorem](https://github.com/eliottcassidy2000/math/blob/b5e79967755c60fcd7fdd3ed0183a6e5e475a8b8/01-canon/theorems/THM-5254-zsigmondy-wheels-covering-periods-for-k-2-n-plus-minus-1-reduce-to-the-odd-part-least-periods-24-80-112-the-classical-covering-sets-are-full-wheels-and-the-riesel-primes-meet-24-only-through-von-staudt-clausen.md) identifies the classical period-24 wheel, including why period 12 lacks its order-six guard. Extend it in two ways: classify the action on its marked covers, and test whether its own primes rule out the exceptional residuals in the additive reflection.

**Result.** Let P={3,5,7,13,17,241} and M=5,592,405, their product. There are exactly **48** residue classes k modulo M with a full Riesel covering using P. Every odd k>241 in any of these classes is simultaneously:
1. Riesel: every k·2^n−1 for n≥1 is composite.
2. Prime-power obstinate: **not** 2^n+p^e for any prime p, n≥0 and e≥1.

No extra equality-rejecting modulus is needed: the old six primes already rule out every candidate prime-power residual. So, for example, the whole odd progression 509203 modulo 11,184,810 has both properties. Each of the 48 odd progressions is reduced and therefore contains infinitely many primes by Dirichlet's theorem. In particular this proves prime examples are infinite *within this Riesel construction*, not just among arbitrary obstinate integers.

## Reflection and the equality screen

For any odd p, the exact equivalence is
```
p | (k·2^n−1)  iff  k = 2^(−n) mod p.
```
If the Riesel classes cover n, reflecting the exponent covers all residues for p | (k−2^n). This only guarantees a divisor; it does not by itself exclude equality to that divisor, or to a power of the divisor. If k−2^n=p^e, the cover forces p in P. Modulo every q in P the candidate equals 2^n+p^e. The first term has period 24; the second has period dividing 240 at q≠p and is identically zero at q=p for e≥1. Exhaust exactly those pairs: **zero** survive at each of the 48 k classes. Each full cover is irredundant: its six prime guards have respectively 8,4,1,1,1,1 privately covered exponents. A putative cover omitting a guard could be completed by an arbitrary choice for that guard, contradicting this count; the enumeration therefore also rules out partial wheel supports. The argument also holds for any even base b congruent to 2^u modulo M with gcd(u,24)=1: both the cover and the additive candidate list are merely permuted in n. To ensure proper multiplicative divisibility use k>241 as above.

## Two cyclic sheets and the effect of relabeling

Write r_p for the exponent class covered by p. Simultaneous exponent translation makes two free 24-element orbits on the 48 covers. Representatives in the order P above are (0,1,0,7,3,23) and (0,1,0,11,3,7). By CRT their least positive odd k representatives across the two translation orbits are 992077 and 509203 respectively. The affine reindexing r→ur+t with u a unit modulo 24 keeps the orbit exactly when u≡1 mod 3, and swaps the two when u≡−1 mod 3. In particular reflection exchanges the sheets. This is an exact small marked-automorphism action: quotienting by translations retains two sheets, while adding reflection hides that distinction. It is not a statement about convergence of the full [linked automorphism-tower problem](https://github.com/kr1staps237/Automorphism-Towers).

There is a useful limit to the elliptic analogue. At good p≥5 the normalized elliptic Frobenius pair z,z⁻¹ is finite order iff a_p=0. Indeed if z is a root of unity, (z+z⁻¹)^2=a_p²/p is a rational algebraic integer, so p divides a_p, and Hasse gives |a_p|<p; conversely a_p=0 gives z=±i. Hence integer congruence clocks can be covered by finite periodic residues, while the generic local symmetric powers in the [elliptic-curve Riemann-hypothesis manuscript](https://github.com/openai/math/tree/main/preprints/The-Riemann-hypothesis-for-elliptic-curves-over-Q-and-their-symmetric-powers-December-19-2026) do not give finite-order clocks. This is a local distinction, not an assessment of the manuscript's global proof.

## Exact replay

```js
const P=[3,5,7,13,17,241],D=[2,4,3,12,8,24],M=P.reduce((a,b)=>a*b,1);
const pow=(a,n,p)=>{let x=1;while(n-->0)x=x*a%p;return x;};
const C=[];
function rec(i,r,m){
 if(i===P.length){if(m===(1<<24)-1)C.push(r);return;}
 for(let j=0;j<D[i];j++){
  let a=m;for(let t=j;t<24;t+=D[i])a|=1<<t;
  rec(i+1,[...r,j],a);
 }
}
rec(0,[],0);
const p2=P.map(q=>Array.from({length:24},(_,n)=>pow(2,n,q)));
const pe=P.map(p=>P.map(q=>Array.from({length:240},(_,e)=>pow(p,e+1,q))));
const crt=r=>P.reduce((s,p,i)=>{
 let u=M/p,v=1;while(u*v%p!==1)v++;
 return (s+pow(2,(D[i]-r[i])%D[i],p)*u*v)%M;
},0);
if(C.length!==48||!C.some(r=>crt(r)===509203))throw Error("cover census");
for(const r of C){
 const k=crt(r);
 const priv=D.map((_,i)=>Array.from({length:24},(_,n)=>n)
  .filter(n=>D.every((d,j)=>i===j?!((n-r[j])%d):!!((n-r[j])%d))).length);
 if(String(priv)!=="8,4,1,1,1,1")throw Error([r,priv]);
 for(let p=0;p<P.length;p++)for(let n=0;n<24;n++)for(let e=0;e<240;e++)
  if(P.every((q,i)=>(p2[i][n]+pe[p][i][e]-k)%q===0)) throw Error([r,P[p],n,e+1]);
}
const units=[1,5,7,11,13,17,19,23],Cv=new Set(C.map(r=>r.join())),used=new Set(),mins=[];
const T=(r,u,t)=>r.map((z,i)=>(u*z+t)%D[i]);
for(const r of C)if(!used.has(r.join())){
 const Z=Array.from({length:24},(_,t)=>T(r,1,t)),S=new Set(Z.map(x=>x.join()));
 if(S.size!==24)throw Error("orbit");
 for(const q of S){if(!Cv.has(q))throw Error(q);used.add(q);}
 for(const u of units)if(S.has(T(r,u,0).join())!==(u%3===1))throw Error([r,u]);
 const K=Z.map(crt).map(x=>x%2?x:x+M);
 mins.push(Math.min(...K));
}
if(used.size!==48||String(mins.sort((a,b)=>a-b))!=="509203,992077")throw Error(mins);
```

## The additive equality screen needs only five fixed moduli

The multiplicative covering still needs all six guards. But **after the cover has restricted the residual base prime to the six primes in P**, the uniform congruence check for equality to a prime power needs just **five moduli**, with exactly two choices: drop **5**, or drop **13**. If the presumed residual base is known, every equality can be ruled out with at most three moduli:

| Base of residual power | Minimum number | Example moduli that rule out equality |
|---|---:|---|
| 3 | 3 | {5,7,241} |
| 5 | 3 | {3,5,241} |
| 7 | 3 | {3,5,17} |
| 13 | 2 | {3,17} |
| 17 | 2 | {3,5} |
| 241 | 2 | {3,5} |

Indeed give each candidate (class, base, n, e) a six-bit word recording which congruences it satisfies. The maximal agreement masks are 31,47,53,59,62. A selected set of moduli rejects every equality iff its mask is contained in none of these. In particular the five-modulus budget is genuinely optimal for one uniform set and cannot be inferred just from private residues on the multiplicative wheel.

Append this check to the preceding replay:
```js
const hits=Array.from({length:6},()=>new Set());
for(const r of C){const k=crt(r);
 for(let b=0;b<6;b++)for(let n=0;n<24;n++)for(let e=0;e<240;e++){
  let H=0;
  for(let j=0;j<6;j++)if((p2[j][n]+pe[b][j][e]-k)%P[j]===0)H|=1<<j;
  hits[b].add(H);
 }
}
const all=[...new Set(hits.flatMap(s=>[...s]))], pop=x=>x?1+pop(x&(x-1)):0;
function best(A){
 let d=7,out=[];
 for(let m=1;m<64;m++)if(pop(m)<=d&&!A.some(t=>(t&m)===m)){
  if(pop(m)<d){d=pop(m);out=[];}
  out.push(m);
 }
 return [d,out];
}
if(String(best(all))!=="5,55,61"||
 String(hits.map(s=>best([...s])[0]))!=="3,3,3,2,2,2"||
 String(all.filter(m=>!all.some(n=>m!==n&&(m&n)===m)).sort((a,b)=>a-b))!=="31,47,53,59,62")
 throw Error("shield");
```
