# All 47#-guarded thirteen-site templates fail below 2^64

For the four thirteen-mark patterns on the 6/12 gap alphabet with at most four 12s, there is **no actual consecutive-prime start below 2^64 for which every skipped site has a factor at most 47**. For starts above the wheel primes, this is stronger: there are no simultaneous primes at all thirteen marks in any fully guarded phase of the 47# wheel. The calculation covers **2,715,150** template/phase pairs and **81,454,749** template/start pairs. Of the latter, **65,969,062** are in phases that cover a hole using 47 which none of the preceding wheel primes cover. After trial division through 1500, all **25,355** survivors have an exact base-2 strong compositeness witness at some mark.

This uses the [13-site templates and first guarded scan](https://github.com/eliottcassidy2000/math/blob/aad1f4905eb038b2cbcb74768e75a9c592f73fa7/research/gilbreath-thirteen-site-minimum-guard-progressions-no-uint64-start.md). It does **not** follow from checking the [twelve cheapest individual guard moduli](https://github.com/eliottcassidy2000/math/blob/2550e5c4480458361c2c4377332f9b4c6a79c2e7/research/gilbreath-twelve-smallest-guard-moduli-no-uint64-start.md), which includes some primes outside this wheel but does not include all profiles inside it. In fact 27,340 phases per outer template and 28,952 per middle template make *all fourteen* odd wheel primes indispensable: for each wheel prime there is some hole with no other guarding prime through 47. Such phases cannot be assigned to any proper divisor of this wheel. The [unrestricted 50-trillion cutoff](https://github.com/eliottcassidy2000/math/blob/ac9f8e1678d04ed3ddfc1e272d206b3d05b83456/research/littlewood-gilbreath-four-exception-thirteen-through-fifty-trillion.md) is still separate; a larger prime factor could close a hole outside the wheel. No conclusion about Gilbreath's prime-2 edge follows from this interior packet exclusion.

| Shape | Phases already guarded at 43 | Additional phases needing 47 | Starts tested | Trial-sieve survivors |
|---|---:|---:|---:|---:|
| Outer | 74,970 | 373,875 | 13,465,393 | 4,105 |
| Reflected outer | 74,970 | 373,875 | 13,465,385 | 4,161 |
| Middle | 183,124 | 725,606 | 27,261,980 | 8,497 |
| Reflected middle | 183,124 | 725,606 | 27,261,991 | 8,592 |

The old phase counts are at modulus **47#**, so each original complete phase modulo 43# has 34 marked-admissible lifts. A single 47-guard can cover at most one even hole: two equal residues at nonzero even offsets would have difference 94, and such pairs use at least one marked endpoint in this span. The CRT enumerator does not require each prime to guard a new hole, since 47# is not the minimal complete modulus. It permits all marked-admissible residues, including zero-payoff choices. The surviving requirement is a 36-hole bit mask (47 internal even offsets minus 11 internal marks). Suffix unions prune unattainable holes, and exact memoization asks whether the remaining guard choices can clear the whole mask. For the indispensable-prime counts, retain the union of holes hit at least twice; a prime is indispensable iff its mask has a bit outside that union. Reflection sends phase b to −96−b modulo 47#, but the start scan tests both reflected templates independently.

For each lifted phase b, all nonnegative multipliers k that give b+k·47# below 2^64 fit in a single 30-bit word. A precomputed word for each small trial prime and residue of b retains only nondivisible marked forms at every k. Every phase is above 1500, so this sieve cannot discard a prime equal to its small divisor. To cover the special possibility of a marked prime equaling a wheel prime, the replay also tests small starts for *consecutivity*, not just marked primality. The reflected outer shape at start 11 illustrates why this distinction matters: all its marked values are prime, but there are additional primes in between. A failed base-2 strong test certifies compositeness without assuming that a passed test implies primality.

The [pinned Dickson guard atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/dickson-consecutive-prime-packet-crt-guards.md) explains which hypotheses turn a wheel progression into a conditional consecutive-prime problem. The calculation here is unconditional and finite.

## Exact replay

```js
console.log((()=>{
const T=[[0,6,18,24,36,48,54,60,66,78,84,90,96],[0,6,12,24,30,42,54,60,66,72,84,90,96]], P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47];
const M=P.reduce((a,p)=>a*BigInt(p),2n), B=1n<<64n, K=Number((B+M-1n)/M);
const primes=[];for(let p=2;p<=1500;p++)if(primes.every(q=>p%q))primes.push(p);
const inv=(a,p)=>{for(let x=1;x<p;x++)if(x*a%p===1)return x;throw p};
const mr=n=>{let d=n-1n,t=0;while(!(d&1n)){d>>=1n;t++}let a=2n,w=1n;while(d){if(d&1n)w=w*a%n;a=a*a%n;d>>=1n}if(w===1n||w===n-1n)return true;for(let i=1;i<t;i++){w=w*w%n;if(w===n-1n)return true}return false};
const ss=primes.filter(p=>p>47), small=primes.filter(p=>p<=47);
if(K>31)throw K;
function fast(A){
 const H=Array.from({length:47},(_,i)=>i*2+2).filter(i=>!A.includes(i)), R=A.map(x=>96-x).reverse(), ax=[A,R], A64=ax.map(a=>a.map(BigInt));
 const O=P.map(p=>Array.from({length:p},(_,r)=>r).filter(r=>A.every(x=>(x+r)%p)).map(r=>[r,H.reduce((m,x,i)=>(r+x)%p?m:m|(1n<<BigInt(i)),0n)]));
 const F=[...O.map(x=>x.reduce((m,[,t])=>m|t,0n)),0n];
 for(let i=P.length-1;i>=0;i--)F[i]|=F[i+1];
 const memo=P.map(()=>new Map());
 function ok(i,h){if(h&~F[i])return false;if(!h)return true;
   let v=memo[i].get(h);if(v===undefined){v=O[i].some(([,m])=>ok(i+1,h&~m));memo[i].set(h,v);}return v;
 }
 let q=2n;const mods=[],invP=[];for(const p of P){mods.push(q);invP.push(inv(Number(q%BigInt(p)),p));q*=BigInt(p);}
 const pp=ss.map(BigInt);
 const W=ax.map(a=>ss.map((p,i)=>{
   const v=Number(M%pp[i]), z=new Uint32Array(p);
   for(let r=0;r<p;r++){let m=0;for(let j=0;j<K;j++)if(a.every(x=>(x+r+j*v)%p))m|=1<<j;z[r]=m;}return z;
 }));
 const rows=ax.map(()=>({tested:[0,0],surv:[0,0],phases:[0,0],witnesses:[],min:String(M)}));
 function audit(b,d,extra){
   const r=rows[d], k=Number((B-1n-b)/M)+1;
   if(b<=1500n)throw ["small phase",String(b)];
   if(b<BigInt(r.min))r.min=String(b);
   r.phases[extra]++; r.tested[extra]+=k;
   let m=(1<<k)-1;
   for(let j=0;j<ss.length&&m;j++)m&=W[d][j][Number(b%pp[j])];
   while(m){const u=m&-m,j=31-Math.clz32(u),n=b+BigInt(j)*M;m^=u;r.surv[extra]++;if(A64[d].every(x=>mr(n+x)))r.witnesses.push(String(n));}
 }
 const hist=Array(15).fill(0), used=[];
 function visit(i,h,b,extra=0,once=0n,twice=0n){
   if(!ok(i,h))return;
   if(i===P.length){hist[used.filter(t=>t&~twice).length]++;audit(b,0,extra);audit((2n*M-96n-b)%M,1,extra);return;}
   const p=P[i],u=BigInt(p),a=Number(b%u);
   for(const [r,t] of O[i])if(ok(i+1,h&~t)){used.push(t);visit(i+1,h&~t,b+mods[i]*BigInt((p+r-a)*invP[i]%p),i===P.length-1?Number(h!==0n):0,once|t,twice|(once&t));used.pop();}
 }
 visit(0,(1n<<BigInt(H.length))-1n,1n);
 for(const a of ax)for(let n=1;n<=1500;n++){
   const isPrime=z=>z>=2&&primes.every(p=>p*p>z||z%p!==0);
   if(a.every(x=>isPrime(n+x)) && Array.from({length:97},(_,i)=>i).every(i=>a.includes(i)===isPrime(n+i)))throw ["small consecutive start",n,a];
 }
 if(hist.slice(0,12).some(Boolean) || hist.slice(12).join() !== (A[2]===18?'131403,290102,27340':'209642,670136,28952'))throw hist;
 return rows;
}
const z=T.flatMap(fast);
if(z.some(r=>r.witnesses.length)||
z.map(r=>r.tested.join(":")).join()!=="2249106:11216287,2249102:11216283,5493736:21768244,5493743:21768248"||
z.map(r=>r.surv.join(":")).join()!=="681:3424,651:3510,1731:6766,1757:6835")throw z;
return z;
})());
```
