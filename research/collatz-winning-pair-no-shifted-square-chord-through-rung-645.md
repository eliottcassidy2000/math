# The fixed (32,32) Collatz pair has no shifted square chord through rung 645

Both original joins remain genuine. This is a different test on the *shifted heights of the initial 110 ascent*. It extends the [mod-17 square-parameter separation](https://github.com/eliottcassidy2000/math/blob/9f1f8d97327bc92be19b034d3f41016880add8d9/research/collatz-winning-pair-no-square-parameter-but-signed-47-seams.md) from the nominal 3–4–5 windows to all pairs of times. For every admissible marked seed, a shifted square sum requires a gap at least **1933** and rung k≥**646**. If that seed carries a plus 47 seam, the necessary gap is at least **2305** and the necessary rung k≥**770**. These are exclusion bounds, not claimed sharp and not a third-join search.

## The gap test

Take B=8^k m and H_t=B·3^o(t)/2^t, with o(t)=2 floor(t/3)+(t mod 3). For t<u put D=u−t and J'=o(u)−o(t). Then
```
H_t+H_u = 2^(3k−u) · 3^o(t) · m · (2^D+3^J').
```
If J'=0, then D=1 and the sum's 3-adic order is odd (the marked B is a unit at 3 and o(t) is even). For D≤2 and J'>0 the odd residual factor is 5,7 or 13, and multiplication by 1 or 3 cannot make it 1 mod 8. For D≥3, the dyadic test requires 3k−u even and o(u) even. At 3, since B≡2, the square test requires o(t) even and t odd; here the residual unit is B·2^(D−u) up to squares. Therefore only starting phases r=t mod 3 in {0,2} are possible, with t≥3 or t≥5 respectively. The ending phase must also be even.

After discarding rational square factors, the necessary condition is that B·C be square, where C=2^((D+1) mod 2)(2^D+3^J'). For any odd p≠P, multiplying by P² turns this into the test on C·P(8·3²⁰v²+K), with the [marked common Pell clock](https://github.com/eliottcassidy2000/abstract-structures/blob/78783b0492138447b9696b81106d292f45a2fc85/concepts/guarded-computation/collatz-third-square-join-61-common-pell-phases.md). Keep only the local exponent residues compatible with the two preliminary marked clocks. If no compatible residue gives B=0 mod p, a single factor p in C rules it out. If B always lies in one nonzero squareclass and C is a unit, use that squareclass. All other cases may be left untested. This is valid for the entire marked family, not only the least seed.

With primes through 10,001, the only remaining (D,r) through 2305 are (1645,2), (1933,2), (2303,0), (2305,2). At 113,329 the first case has v_p(C)=1 and the value of v² required for B=0 is a nonsquare, eliminating it. The earliest landing for either of the remaining first two gaps is t+D≥1938, so k≥646.

For a plus 47 seam the signed-table calculation forces B to be a nonzero nonsquare modulo 47. Both C for (1933,2) and C for (2303,0) are nonzero squares modulo 47, so neither can accompany that plus seam. The next gap candidate (2305,2) must land at time at least 2310, so k≥770. A minus seam is compatible with the first surviving local gap, which is not in itself a witness.

## Replay

```js
const P=14755320499n,J=3n**20n,K=92064214136n;
const Es=[4920977179,13043710528,5666050279,12298637428],Fs=[23573,64920,89109,130456], M=Number(P-1n),N=131072;
const mod=(x,m)=>(x%m+m)%m;
const gcd=(a,b)=>b?gcd(b,a%b):a;
const primes=[];
for(let p=3;p<=10001;p+=2)if(primes.every(q=>q*q>p||p%q))primes.push(p);
const bank=[];
function pm(a,e,p){let z=1;for(;e;e>>=1,a=a*a%p)if(e&1)z=z*a%p;return z;}
for(const p of primes){
 let [u,v]=[1,1],clock=[], e=0;const a=Number(8n*J%BigInt(p)),b=Number(K%BigInt(p)), c=Number(P%BigInt(p));
 do{clock.push((a*(v*v%p)+b)*c%p);[u,v]=[(5*u+12*v)%p,(2*u+5*v)%p];e++;}while(u!==1||v!==1);
 const g=gcd(e,M),h=gcd(e,N);let mask=0;const sq=new Set(Array.from({length:p},(_,i)=>i*i%p));
 for(let i=0;i<e;i++)if(Es.some(x=>x%g===i%g&&Fs.some(y=>y%h===i%h&&x%2===y%2)))mask|=clock[i]===0?1:sq.has(clock[i])?2:4;
 if(mask===0)throw Error(p);
 bank.push([p,mask]);
}

function sieve(Dmax,seedBank){
 const alive=Array.from({length:2},()=>new Uint8Array(Dmax+1));let act=0;const stats=[];
 for(let i=0;i<2;i++)for(let D=3;D<=Dmax;D++){const u=2*i+D;if(u%3!==1){alive[i][D]=1;act++;}}
 for(const [p,m] of seedBank){if(m&1)continue;const start=act, pp=p*p, sq=new Uint8Array(p);for(let k=1;k<p;k++)sq[k*k%p]=1;
  for(let i=0;i<2;i++){
   let a=1,b=1,r=2*i; 
   for(let D=1;D<=Dmax;D++){
    a=2*a%pp;if((r+D-1)%3!==2)b=3*b%pp;
    if(!alive[i][D])continue;
    let c=(a+b)*(D%2===0?2:1)%pp,d=c%p;
    if((c!==0&&d===0)||(d!==0&&m!==6&&!(m&(sq[d]?2:4)))){alive[i][D]=0;act--;}
   }
  }
  if(start!==act)stats.push([p,start-act,act]);
  if(!act)break;
 }
 let out=[];for(let D=3;D<=Dmax;D++)for(let i=0;i<2;i++)if(alive[i][D])out.push([D,2*i]);
 return {act,stats,out};
}
const z=sieve(2305,bank).out;
if(JSON.stringify(z)!=="[[1645,2],[1933,2],[2303,0],[2305,2]]")throw Error(JSON.stringify(z));
const check=113329;
for(let j=2;j*j<=check;j++)if(check%j===0)throw Error("prime");
const pp=BigInt(check),x=mod(-Number(K%pp)*pm(Number(8n*J%pp),check-2,check),check);
const K0=2n**1645n+3n**1096n;
if(K0%pp!==0n||K0%(pp*pp)===0n||pm(x,(check-1)/2,check)!==check-1)throw Error("last veto");
for(const [D,r] of [[1933,2],[2303,0]]){
 const o=t=>2*Math.floor(t/3)+t%3, j=o(r+D)-o(r), c=(2n**BigInt(D)+3n**BigInt(j))*2n**BigInt((D+1)%2);
 if(pm(Number(c%47n),23,47)!==1)throw Error("plus-seam veto");
}
```

Archive links: the [off-row squareclass test](https://github.com/eliottcassidy2000/math/blob/main/research/ramanujan-collatz-off-row-raw-square-chords-one-dyadic-level.md) suggests extracting both valuations before searching; the [prime-13,121 third-join veto](https://github.com/eliottcassidy2000/abstract-structures/blob/de2548d4823c17d699ea9aab8981218f5e6018d3/concepts/guarded-computation/collatz-third-fresh-square-join-67-prime-13121.md) keeps the phases coupled; and the [least signed seams](https://github.com/eliottcassidy2000/abstract-structures/blob/fe4537fd68d2a7b6a1e39a8082b84fafca08cf4f/concepts/guarded-computation/collatz-least-fixed-pair-signed-47-seams-and-covering-rungs.md) keep table alignment separate from the square predicate.
