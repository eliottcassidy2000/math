# The first actual prime tuple for the sharp twelve-site guard word

The [sharp induced twelve-site gap-cap result](https://github.com/eliottcassidy2000/math/blob/7af64fbd9bf428986b114003e618931b2ef7fbb2/research/gilbreath-induced-twelve-cycle-sharp-gap-cap-144.md) gives one all-wheel geometry up to reversal with maximum full gap 144, and no prime tuple through 10^9.

**The first selected-prime occurrence is at 29327567641, in the reflected orientation.** It is also the only occurrence of either orientation ending by 10^11. The twelve selected primes are

```
29327567641, 29327567653, 29327567677, 29327567713, 29327567809, 29327567869, 29327567999, 29327568143, 29327568251, 29327568287, 29327568299, 29327568323
```

There are **24 additional primes** inside the interval, all between its endpoints. Thus this is an actual selected-prime guard cycle, not a consecutive-prime guard cycle. In fact the largest full gap in the real consecutive tape inside the interval is 78, not 144. The 144 gap in the selected list contains four intervening primes. This is a concrete separation of guard geometry from tape geometry.

For another distinction, start the two arrays from their half-gaps. The selected row maxima through its apex are (72,36,28,24,12,11,5,3,2,2,2). The consecutive tape first becomes binary at depth 24. The extra points are not just duplicating already-known sites: they change the whole iteration.

## Segmented CRT proof of the least start

Use the wheel through 19 with half-slot offsets doubled, then on each progression mark forbidden residues for all primes 23 through 499. Each p marks linear positions j in b=r+Mj by the modular inverse of M. Small starts up to 499 are exempted from this compositeness filter, and are checked directly, in case a marked site equals a wheel prime. One-sided base-two strong probable-prime screening only rejects certified composites; final survivors are verified by exact trial division. The row counts below include every CRT class in the permitted starting range.

| Orientation | Starts after the 19-wheel | >499 surviving through 499 | All twelve pass base two | All twelve prime |
|---|---:|---:|---:|---:|
| Forward | 20,041,879 | 5,986 | 0 | 0 |
| Reflected | 20,041,882 | 6,065 | 1 | 1 |

```js
const run=(X)=>{
const V=[0,12,18,36,90,162,227,257,305,323,335,341],P=[];
for(let p=2;p<=Math.sqrt(X);p++)if(P.every(q=>q*q>p||p%q))P.push(p);
function sp(x){let n=BigInt(x),d=n-1n,s=0;while((d&1n)===0n){d>>=1n;s++}let y=1n,a=2n;for(;d;d>>=1n,a=a*a%n)if(d&1n)y=y*a%n;if(y===1n||y===n-1n)return true;while(--s>0){y=y*y%n;if(y===n-1n)return true;}return false;}
const isp=n=>n>=2&&P.every(p=>p*p>n||n%p);
function walk(V){
const A=V.map(x=>2*x);const U=X-A.at(-1);let M=1,R=[0];
for(const p of P.filter(p=>p<=19)){const S=[];for(const r of R)for(let j=0;j<p;j++){const b=r+j*M;if(A.every(x=>(b+x)%p))S.push(b);}R=S;M*=p;}
const wheel=P.filter(p=>p>19&&p<=499).map(p=>{let inv=1;while((M%p)*inv%p!==1)inv++;return [p,inv,[...new Set(A.map(a=>(p-a%p)%p))]];});
let raw=0,sieved=0,strong=0;let found=[];
for(let b=3;b<=499;b+=2)if(A.every(a=>isp(b+a)))found.push(b);
for(const r of R){
 const n=Math.floor((U-r)/M)+1;if(n<=0)continue;
 raw+=n;const f=new Uint8Array(n);
 for(const [p,inv,bad] of wheel){const z=r%p;for(const t of bad){const u=(t-z+p)*inv%p;for(let j=u;j<n;j+=p)f[j]=1;}}
 for(let j=0;j<n;j++)if(!f[j]){const b=r+j*M;if(b<=499)continue;sieved++;if(A.every(a=>sp(b+a))){strong++;if(A.every(a=>isp(b+a)))found.push(b);}}
}
return {raw,sieved,strong,found};}
return {X,a:walk(V),b:walk(V.map(x=>341-x).reverse())};};
const r=run(100000000000);
if(JSON.stringify(r)!=='{"X":100000000000,"a":{"raw":20041879,"sieved":5986,"strong":0,"found":[]},"b":{"raw":20041882,"sieved":6065,"strong":1,"found":[29327567641]}}')throw Error("sieve census");
const v=[0,6,18,36,84,114,179,251,305,323,329,341], a=29327567641;
const selected=v.map(x=>a+2*x);
const prime=n=>{for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;return true;};
const actual=Array.from({length:342},(_,i)=>a+2*i).filter(prime);
const dmax=x=>{let z=x.slice(1).map((y,i)=>(y-x[i])/2), out=[];while(z.length){out.push(Math.max(...z));z=z.slice(1).map((y,i)=>Math.abs(y-z[i]));}return out;};
if(actual.length!==36||!selected.every(x=>actual.includes(x))||dmax(actual).findIndex(x=>x<2)!==24||dmax(actual)[0]!==39)throw Error("actual tape");
console.log(r,actual.filter(x=>!selected.includes(x)),dmax(selected),dmax(actual));
```

This gives a finite height test of one exact extremal shape. It does not rule out all induced twelve-site cycles on consecutive primes at other gap caps or prove a Gilbreath run bound.
