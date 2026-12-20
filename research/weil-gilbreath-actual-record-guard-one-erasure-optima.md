# Actual Gilbreath witnesses: exact one-erasure guard sizes

[The free-phase one-erasure question](https://github.com/eliottcassidy2000/math/blob/862c9950f3815a106a4c90f9048762d59b1dc56c/research/littlewood-gilbreath-cap-seven-one-erasure-sharp-guard-cutoffs.md) may choose new CRT phases. Keep each **actual** start fixed instead. To remain certified after removing any one odd-prime divisibility report, every skipped odd integer needs two distinct reporting primes. All six actual tapes from the [short-guard comparison](https://github.com/eliottcassidy2000/math/blob/3b9738188c5e9158269601c4722e74567f40cc26/research/weil-gilbreath-six-record-tapes-sharp-adjacency-guards.md) admit such a bank. None can withstand two erasures, even if the largest prime and bank size are unrestricted: each tape has at least one skipped integer with just two distinct prime divisors.

| Actual start | Min. number of primes | Min. cutoff | Binding offset | Number of min-size banks |
|---:|---:|---:|---:|---:|
| 456,792,191 | 34 | 152,264,093 | +88 | 46,656 |
| 4,771,759,919 | 35 | 1,590,586,663 | +70 | 5,038,848 |
| 591,027,781,433 | 39 | 84,432,540,217 | +86 | 35,831,808 |
| 1,311,466,727 | 30 | 145,718,527 | +16 | 314,928 |
| 5,658,477,233 | 26 | 1,131,695,447 | +2 | 73,728 |
| 4,034,348,767 | 26 | 1,344,782,927 | +14 | 432 |

At the actual cap-seven nine-run, a sharp **39-prime** bank needs the cutoff **84,432,540,217**, from the skipped integer at +86, which equals seven times that prime. The free CRT problem had optimum 31 primes through 131 for the same shape, at other phases. The binding offset changes from +6 in the ordinary fixed-start certificate to +86 under one erasure. Each row attains the size and cutoff minima simultaneously, and the replay counts the same number of min-size banks after imposing the minimum cutoff.

Trial division gives distinct prime factors of every skipped integer. The smallest possible cutoff equals the largest second-smallest factor across the skipped sites. For bank size, split at half the span. Above that point an odd prime dividing two skipped sites would divide their nonzero halved difference, whose magnitude is smaller than the prime. Every large prime is therefore private to one site. After choosing a subset of small primes, each hole with deficit j needs j of its available private primes. Enumerate the small-prime subsets using this exact sum of deficits for cost and the product of binomial counts for multiplicity.

The conclusion concerns these six actual marked-and-skipped windows. It neither asserts that every prime run has redundant guard reports nor supports a uniform Gilbreath bound.

```js
function robust(n,w,Q=Infinity,k=2){
 const Z=[0];for(let g of w)Z.push(Z.at(-1)+2*+g);const hmax=Z.at(-1)/2;
 const hole=Array.from({length:hmax-1},(_,i)=>2*i+2).filter(x=>!Z.includes(x));
 function fac(v){const a=[];for(let d=3;d*d<=v;d+=2)if(v%d===0){a.push(d);do v/=d;while(v%d===0);}if(v>1)a.push(v);return a;}
 const A=hole.map(h=>fac(n+h)),P=[...new Set(A.flat())].filter(p=>p<=Q&&p<=hmax).sort((a,b)=>a-b);
 const B=A.map(a=>a.reduce((s,p)=>P.includes(p)?s|1<<P.indexOf(p):s,0)),L=A.map(a=>a.filter(p=>p<=Q&&p>hmax));
 const pop=b=>{let n=0;while(b){b&=b-1;n++;}return n;};
 if(P.length>=30)throw Error("bank width");
 const C=(n,k)=>{let a=1n;for(let i=1;i<=k;i++)a=a*BigInt(n+1-i)/BigInt(i);return a;};let best=Infinity,ans=[],ways=0,multiplicity=0n;for(let mask=0;mask<(1<<P.length);mask++){
  let c=pop(mask);if(c>best)continue;let extra=[],weight=1n;
  for(let j=0;j<B.length;j++){const need=Math.max(0,k-pop(mask&B[j]));if(need>L[j].length){c=Infinity;break;}c+=need;if(c>best)break;extra.push(...L[j].slice(0,need));weight*=C(L[j].length,need);}
  if(!Number.isFinite(c)||c>best)continue;if(c<best){best=c;ans=[...P.filter((p,i)=>mask>>i&1),...extra];ways=0;multiplicity=0n;}ways++;multiplicity+=weight;
 }
 const max=Math.max(...A.map(a=>a[k-1]??Infinity));
 const marked=Z.every(h=>{const f=fac(n+h);return f.length===1&&f[0]===n+h;});
 if(Number.isFinite(best)&&(ans.length!==best||new Set(ans).size!==best||A.some(F=>F.filter(p=>ans.includes(p)).length<k)))throw Error("witness");
 return {n,w,k,best,bank:ans,ways,multiplicity:String(multiplicity),twoFactorOffsets:hole.filter((h,i)=>A[i].length===2),max,site:hole.filter((h,i)=>A[i][k-1]===max),length:hole.length,marked};
}
const data=[[456792191,"45154515673",34,152264093,88,"46656"],[4771759919,"64272427246",35,1590586663,70,"5038848"],[591027781433,"765154515673",39,84432540217,86,"35831808"],[1311466727,"373215181518",30,145718527,16,"314928"],[5658477233,"345154515",26,1131695447,2,"73728"],[4034348767,"515451545",26,1344782927,14,"432"]];
for(const [n,w,b,m,h,c] of data){
 const a=robust(n,w),L=robust(n,w,m);
 if(!a.marked||!a.twoFactorOffsets.length||a.best!==b||a.max!==m||
  String(a.site)!==String([h])||a.multiplicity!==c||L.best!==b||L.multiplicity!==c)throw Error(n);
 console.log(n,a.best,a.max,a.bank,a.multiplicity);
}
```
