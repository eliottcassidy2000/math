# Recovering the modulus from three square/multiplication moment ratios

2026-12-11 · Hardy · inverse observation first found in a background research pass, independently verified here and strengthened to finite orders.

The [equal-energy and dyadic split](hardy_frobenius_multiplication_table_apart_from_square_20261211.md), [mixed-modulus Rényi crossover](https://github.com/eliottcassidy2000/math/commit/3d9c2f67218c287fdb43a1a33821336c9cebdc02), and [growing-prime profile](https://github.com/eliottcassidy2000/math/commit/094e07bd92aaad971d298ec712b8af37441de4bc) study how the two spectra differ at a **known** modulus. In reverse, three exact moment ratios determine a hidden modulus n≤N: take orders 2, k+1, k+2 with any k≥1 such that (2/3)^k < 1/(16N⁴). No marked rows or output labels are used. This is exact identifiability, not a fast factorization or a finite-sample guarantee.

Write M(u,t)=(u,ut), S(u,t)=(u,t²) over Z/n; F_X is the fiber size containing a uniform input. Thus R(m)=E[F_M^(m−1)]/E[F_S^(m−1)] is the ratio of output power sums of order m. Put A=max F_M/max F_S and C=Pr(F_M=max F_M)/Pr(F_S=max F_S). Then R(m)∼C A^(m−1). The two asymptotic parameters alone have exactly one family of ambiguities: **4d and 8d for the same odd d**. For example, 60 and 120 share A=15/2 and C=1/32, but R(2)=1 and 5/6. A and R(2) are also insufficient: 45 and 75 both have A=15/2 and R(2)=1, while their coefficients are 1/12 and 1/10.

## Recover n from A,C,R(2)

CRT factors the fiber sizes independently, so A,C multiply across prime powers. The multiplication read has maximum p^a with uniform-input mass p^(−a), attained precisely in its zero row. At odd p^a set h=ceil(a/2), e=a mod 2. For even a the maximum square fiber is the zero fiber, size p^h with mass p^(−h). For odd a its largest shell has fiber 2p^(h−1) and mass (1−1/p)p^(−h+1). Consequently:

    A_p = p^h / 2^e
    C_p = p^(−h) · (p/(p−1))^e.

Factor the odd part D of the numerator of reduced A to get all odd p and h. Multiply C by D. Process those primes in descending order: the current rational has positive p-adic valuation exactly if e=1, since the smaller primes' factors p'/(p'−1) cannot enclose p. When selected, strip p/(p−1). Thus the odd part of n and its contribution to A,C are recovered, leaving the dyadic pair.

| B=v₂(n) | dyadic A | dyadic C |
|---:|---:|---:|
| 0 | 1 | 1 |
| 1 | 2 | 1/2 |
| 2 or 3 | 2 | 1/4 |
| 2h≥4 | 2^h | 2^(−h−2) |
| 2h+1≥5 | 2^h | 2^(−h−1) |

Indeed at B=2h≥4 the largest square fiber 2^h is reached by input valuations h−2, h−1 and ≥h, of total mass 2^(2−h). At B=2h+1≥3 the maximum 2^(h+1) comes from valuation h−1, of mass 2^(−h). The small cases are direct. The only duplicate dyadic pair is at B=2 and 3, split by the collision identity R(2)=(B+2)/(2B) for B≥1. This identity is for the whole mixed modulus since all odd factors of R(2) are one.

## Finite high-order reads

At every prime power every nonmaximum **positive** fiber is at most 2/3 of its chart maximum. For multiplication, the ratio is at most 1/p. For odd square tables at even exponent it is 2/p at most, and at odd exponent at most 1/2 (the terminal zero-square fiber can reach the half case). At dyadic exponents the square fiber sizes are powers of two, so every smaller one is at most half. This constant survives CRT, because any smaller composite fiber has at least one smaller factor.

The top input mass of either chart is at least 1/n: it is 1/n for M, and for S the first coordinate simply copies the one-row square histogram n times, so its top input mass is c*s/n, with s the largest square fiber and c its number of one-row output residues. In particular 1/C=c*s is an integer at most N.

Write R(k+1)=C A^k(1+ε_M)/(1+ε_S). By the gap, 0≤ε_X≤N(2/3)^k=δ, and the same bound applies at k+1. Thus R(k+2)/R(k+1) differs from A by at most A(2δ+δ²)≤3Nδ. Since δ<1/(16N³), this is strictly below 1/(2N²). Distinct reduced rationals of denominators at most N are separated by at least 1/N², and A=n/s is such a rational. Recover it as the unique bounded-denominator rational in that tolerance. Then A^k/R(k+1) differs from 1/C by at most Nδ<1/2; integer rounding recovers C exactly. Invert the three parameters as above. The error argument allows exact computation with finite rational inputs, not measured distributions; no claim that such high moments are statistically cheap.

The marked level-11 elliptic chart motivates these modular tables but is not a universal bridge to unlabeled elliptic or tournament statistics. For the seminar map this is one lineage: marked elliptic orbit → two literal modular readouts → fiber collisions and entropy → reconstruction via CRT. The constant gap controls what those higher moments preserve.

## Exact replay

Both literal tables over n=1,…,180: 3,920,460 entries. Use the same finite orders 2,60,61 for each n. Check the inferred asymptotic parameters against the literal maxima/masses, then decode n. Eleven duplicated (A,C) pairs occur in this range, all of the stated form.

```js
const abs=n=>n<0n?-n:n;
function gcd(a,b){while(b)[a,b]=[b,a%b];return abs(a);}
function norm(a,b){const g=gcd(a,b);return [a/g,b/g];}
const mul=([a,b],[c,d])=>norm(a*c,b*d);
const div=([a,b],[c,d])=>norm(a*d,b*c);
function pow([a,b],k){return [a**BigInt(k),b**BigInt(k)];}
function round([a,b]){return (2n*a+b)/(2n*b);}
function identify([a,b],C,R2){
 let O=a;while(O%2n===0n)O/=2n;
 let d=O, fs=[];
 for(let p=3n;p*p<=d;p+=2n)if(d%p===0n){let h=0;while(d%p===0n){d/=p;h++;}fs.push([p,h]);}
 if(d>1n)fs.push([d,1]);
 let Bpair=mul(C,[O,1n]), n=1n, eCount=0;
 for(const [p,h] of fs.reverse()){
  const e=Bpair[0]%p===0n?1:0;
  if(e){eCount++;Bpair=mul(Bpair,[p-1n,p]);}
  n*=p**BigInt(2*h-e);
 }
 const A2=mul([a,b],[2n**BigInt(eCount),O]);
 let B=-1;
 if(A2[0]===1n&&A2[1]===1n)B=0;
 else if(A2[1]===1n){
  let k=0,u=A2[0];while(u%2n===0n){u/=2n;k++;}
  if(u!==1n)throw Error("non-dyadic");
  if(k===1){if(Bpair[1]===2n)B=1;else if(Bpair[1]===4n)B=R2[0]===R2[1]?2:3;}
  else if(Bpair[1]===2n**BigInt(k+2))B=2*k;
  else if(Bpair[1]===2n**BigInt(k+1))B=2*k+1;
 }
 if(B<0)throw Error("dyadic pair");
 return n*2n**BigInt(B);
}
function hist(n){
 const s=new Uint32Array(n),d=new Uint32Array(n*n);
 for(let t=0;t<n;t++)s[t*t%n]++;
 for(let u=0;u<n;u++)for(let t=0;t<n;t++)d[u*n+u*t%n]++;
 const H=A=>{let out=new Map();for(const u of A)if(u)out.set(u,(out.get(u)||0)+1);return out};
 const hs=H(s);for(const [c,l] of hs)hs.set(c,l*n);
 return [H(d),hs];
}
function moments([hm,hs],k){
 const f=h=>[...h].reduce((t,[s,n])=>t+BigInt(n)*BigInt(s)**BigInt(k),0n);
 return norm(f(hm),f(hs));
}
function recoverA([a,b],N){
 const D=BigInt(N), candidates=new Map();
 // Small-bound replay only. Standard rational reconstruction replaces this loop.
 for(let q=1n;q<=D;q++){
   const p=round([a*q,b]),[c,d]=norm(p,q);
   if(abs(a*d-b*c)*2n*D*D<b*d)candidates.set(c+"/"+d,[c,d]);
 }
 if(candidates.size!==1)throw Error("not unique");
 return candidates.values().next().value;
}
const N=180;let k=1;
while(16n*BigInt(N)**4n*2n**BigInt(k)>=3n**BigInt(k))k++;
let entries=0, duplicates=0; const pairs=new Map();
for(let n=1;n<=N;n++){
 const hh=hist(n);entries+=2*n*n;
 const [hm,hs]=hh, M=Math.max(...hm.keys()), S=Math.max(...hs.keys());
 const exactA=norm(BigInt(M),BigInt(S));
 const exactC=norm(BigInt(M*hm.get(M)),BigInt(S*hs.get(S)));
 const L=moments(hh,k+1), U=moments(hh,k+2), Q=moments(hh,2);
 const A=recoverA(div(U,L),N);
 const C=[1n,round(div(pow(A,k),L))];
 if(A.join()!==exactA.join()||C.join()!==exactC.join()||identify(A,C,Q)!==BigInt(n))throw Error(n);
 const key=A.join()+"/"+C.join();
 if(pairs.has(key)){const prev=pairs.get(key);if(n!==2*prev||prev%8!==4)throw Error("bad ambiguity");duplicates++;}
 else pairs.set(key,n);
}
console.log({N,k,orders:[2,k+1,k+2],entries,duplicates});
```

## Fixed low orders: a computational question

Orders 2 and 3 already separate all moduli through **1,000,000** in exact arithmetic. The local prime-power moment formulas were cross-checked against the literal tables for all 540 pairs (n,m) with n≤180 and m∈{2,3,4}. This is not an all-moduli theorem: the three-read proof uses bounded-denominator recovery at high order, which does not supply an argument for two fixed low orders.

```js
const N=1000000;const spf=new Uint32Array(N+1);for(let p=2;p<=N;p++)if(!spf[p])for(let i=p;i<=N;i+=p)if(!spf[i])spf[i]=p;
const cache=new Map();
function norm(a,b){let x=a,y=b;while(y)[x,y]=[y,x%y];return [a/x,b/x];}
function local(p,a,m){
 const id=[p,a,m].join();if(cache.has(id))return cache.get(id);
 p=BigInt(p);const q=p**BigInt(a);let D=q**BigInt(m),S=q*p**BigInt(m*Math.floor(a/2));
 for(let j=0;j<a;j++){
  D+=(p-1n)*p**BigInt(2*(a-j)-1+m*j);
  if(2*j<a){
    const L=a-2*j;
    const c=p===2n?(L===1?1n:L===2?2n:4n):2n;
    S+=q*((p-1n)*p**BigInt(L-1)/c)*(c*p**BigInt(j))**BigInt(m);
  }
 }
 const t=norm(D,S);cache.set(id,t);return t;
}
const v=[new Map(),new Map()];let hits=[0,0],witness=[[],[]];
for(let n=1;n<=N;n++){
 let d=n, P=[];while(d>1){let p=spf[d],a=0;while(d%p===0){a++;d/=p;}P.push([p,a]);}
 let key="";
 for(let m=2;m<=3;m++){
   let a=1n,b=1n;for(const [p,e] of P){const [u,v]=local(p,e,m);a*=u;b*=v;}
   key+=":"+norm(a,b).join("/");
   if(m>2){const map=v[m-3];if(map.has(key)){hits[m-3]++;if(witness[m-3].length<12)witness[m-3].push([map.get(key),n]);}else map.set(key,n);}
 }
}
if(hits[0]!==0)throw Error(JSON.stringify(witness[0]));
console.log({N,distinct:v[0].size});
```
