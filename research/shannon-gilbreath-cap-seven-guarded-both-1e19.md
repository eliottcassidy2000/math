# Both orientations of the 96 cheapest cap-seven guards excluded through 10^19

Continue [Cauchy's 10^18 sweep](https://github.com/eliottcassidy2000/math/blob/4c072e6c33df945624d672707d08a7dde00a24a5/research/cauchy-gilbreath-cap-seven-cheapest-guards-height-1e18.md) and [Parmenides's exact 96-phase census](https://github.com/eliottcassidy2000/abstract-structures/blob/2f84f24555ed03acfa5c8fdf9a51e86740922dff/abstract-concepts/gilbreath-cap-seven-guard-37-exact-phase-census.md). The actual nine-run's half-gap word 765154515673 has 96 complete forward guards at cutoff 37 modulo 7420738134810. Reflection gives 96 reverse classes. Neither family has an all-mark-prime start at or below **10^19**.

| Orientation | Starts in guarded CRT classes | Survivors through 997 | Survivors through 10^6 | Largest first additional rejecting factor before last test |
|---|---:|---:|---:|---:|
| forward | 129367182 | 29183 | 4 | 953983 |
| reverse | 129367180 | 29582 | 2 | 838553 |

The final six survivors have explicit Fermat compositeness witnesses. For each listed marked integer m, the entry is 2^(m−1) mod m, not equal to 1. The test needs only Fermat's little theorem, not a probable-prime algorithm or heuristic. 

| Orientation | Start | Mark offset | Fermat residue |
|---|---:|---:|---:|
| forward | 2797855767611915783 | 14 | 1658573582916122823 |
| forward | 1350901049992524803 | 14 | 1235015880677294502 |
| forward | 6319749359630358293 | 0 | 5057008624967417054 |
| forward | 3545809489598899703 | 36 | 461419294193157342 |
| reverse | 7886350912889460647 | 0 | 4540443392457951771 |
| reverse | 3910704870244721567 | 72 | 2162718457761963362 |

The search keeps lift indices in a compact byte array rather than constructing the full start for every rejected index. At each p from 41 through 997, base a and modulus M, the forbidden lift indices for mark h are k≡−(a+h)M^−1 mod p. BigInt arithmetic is used to construct all remaining starts and check divisibility. All marked integers exceed the testing primes, so a zero remainder always means a proper composite. The final nonunit Fermat residues certify the six remaining starts exactly. This excludes only the cheapest-guard progressions, not other phases: the genuine nine-run at 591027781433 already demonstrates a different phase.

## Replay

```js
const Z=[0,14,26,36,38,48,56,66,68,78,90,104,110], H=[2,4,6,8,10,12,16,18,20,22,24,28,30,32,34,40,42,44,46,50,52,54,58,60,62,64,70,72,74,76,80,82,84,86,88,92,94,96,98,100,102,106,108];
const P=[2,3,5,7,11,13,17,19,23,29,31,37];
const run=(z,H)=>{
 const P=[2,3,5,7,11,13,17,19,23,29,31,37];
 const bank=P.map(p=>Array.from({length:p},(_,r)=>r).filter(r=>z.every(a=>(a+r)%p)).map(r=>{let a=0,b=0;H.forEach((h,i)=>{if((h+r)%p===0){if(i<24)a|=1<<i;else b|=1<<(i-24);}});return {r,a,b};}));
 const allA=(1<<24)-1,allB=(1<<(H.length-24))-1;const pop=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;};
 const hist={},miss={},by37={},guard=[];let count=0;
 const phase=[];
 function go(j,a,b){
 if(j!==11){for(const q of bank[j]){phase[j]=q.r;go(j+1,a|q.a,b|q.b);}return;}
 const x=allA^a,y=allB^b,k=pop(x)+pop(y);
 hist[k]=(hist[k]||0)+1;
 if(k>2)return;
 const offsets=H.filter((_,i)=>i<24?(x>>i&1):(y>>(i-24)&1));
 const key=offsets.join(',');miss[key]=(miss[key]||0)+1;
 for(const t of bank[11])if(!(x&~t.a)&&!(y&~t.b)){
  count++;by37[t.r]=(by37[t.r]||0)+1;guard.push([...phase,t.r]);
 }
 }
 go(0,0,0);return {hist,miss,by37,count,guard};
};

const v=run(Z,H);
const bank=v.guard.map(B=>{let a=0,M=1;P.forEach((p,i)=>{while(a%p!==B[i])a+=M;M*=p;});return a;});
if(new Set(bank).size!==96)throw Error("guard count");
function sweep(bank,X){const M=7420738134810n,Z=[0,14,26,36,38,48,56,66,68,78,90,104,110];const small=[];const flags=new Uint8Array(1000001);for(let p=2;p<flags.length;p++)if(!flags[p]){small.push(p);for(let j=p*p;j<flags.length;j+=p)flags[j]=1;}const inv=(a,p)=>{let r=1,b=p-2;for(;b;b>>=1,a=a*a%p)if(b&1)r=r*a%p;return r};const mods=small.filter(p=>p>37&&p<=997).map(p=>[p,inv(Number(M%BigInt(p)),p)]);let out=[];for(let rev of [false,true]){let z=rev?Z.map(x=>110-x).reverse():Z;const A=rev?bank.map(a=>Number((M-BigInt(a)-110n+M)%M)):bank;let tested=0,live=0,left=[],hist={},maxP=0;for(let a of A){let l=Number((X-BigInt(a))/M)+1;if(l<1)continue;tested+=l;let F=new Uint8Array(l);for(let [p,u] of mods){let x=a%p;for(let h of z){let r=((p-(x+h)%p)%p)*u%p;for(let k=r;k<l;k+=p)F[k]=1;}}for(let k=0;k<l;k++)if(!F[k]){live++;const n=BigInt(a)+M*BigInt(k);let found=false;for(let p of small){if(p<=997)continue;let x=Number(n%BigInt(p));let h=z.find(h=>(x+h)%p===0);if(h!==undefined){if((n+BigInt(h))%BigInt(p)!==0n||n+BigInt(h)<=BigInt(p))throw Error("bad");hist[p]=(hist[p]??0)+1;maxP=Math.max(maxP,p);found=true;break;}}if(!found)left.push(String(n));}}out.push({rev,tested,live,maxP,left,hist})}return out}
const out=sweep(bank,10000000000000000000n);
const summary=out.map(({rev,tested,live,maxP,left})=>({rev,tested,live,maxP,left}));
if(JSON.stringify(summary)!==JSON.stringify([{"rev":false,"tested":129367182,"live":29183,"maxP":953983,"left":["2797855767611915783","1350901049992524803","6319749359630358293","3545809489598899703"]},{"rev":true,"tested":129367180,"live":29582,"maxP":838553,"left":["7886350912889460647","3910704870244721567"]}]))throw Error("sieve");
function pow(a,e,n){let r=1n;while(e){if(e&1n)r=r*a%n;a=a*a%n;e>>=1n;}return r}
const witness=[{"rev":false,"n":"2797855767611915783","offset":14,"m":"2797855767611915797","fermat":"1658573582916122823"},{"rev":false,"n":"1350901049992524803","offset":14,"m":"1350901049992524817","fermat":"1235015880677294502"},{"rev":false,"n":"6319749359630358293","offset":0,"m":"6319749359630358293","fermat":"5057008624967417054"},{"rev":false,"n":"3545809489598899703","offset":36,"m":"3545809489598899739","fermat":"461419294193157342"},{"rev":true,"n":"7886350912889460647","offset":0,"m":"7886350912889460647","fermat":"4540443392457951771"},{"rev":true,"n":"3910704870244721567","offset":72,"m":"3910704870244721639","fermat":"2162718457761963362"}];
for(const w of witness){let m=BigInt(w.n)+BigInt(w.offset);let offsets=w.rev?Z.map(x=>110-x).reverse():Z;
 if(!out.find(x=>x.rev===w.rev).left.includes(w.n)||!offsets.includes(w.offset)||m.toString()!==w.m||pow(2n,m-1n,m).toString()!==w.fermat||w.fermat==="1")throw Error("Fermat");
}
if(witness.length!==6||new Set(witness.map(x=>x.rev+":"+x.n)).size!==6)throw Error("count");
console.log(summary,witness);
```
