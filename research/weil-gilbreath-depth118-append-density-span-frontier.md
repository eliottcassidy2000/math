# Depth 118: optimize the last new mark, not just the admissible density

For the [depth-118 tape and exact missing-residue register](https://github.com/eliottcassidy2000/math/blob/a65db81606d27a7db93c9db559bc5d60587ef3bd/research/gilbreath-launch-minimal-missing-residue-register.md), append an h-term integer progression on its right. This extends the [fixed-step 144 and 1440 comparison](https://github.com/eliottcassidy2000/math/blob/fde00d101423b16c19c333eb0499af53e6533824/research/hardy-gilbreath-depth118-progression-append-144-1440.md) to every integer step 1≤D≤1440. The two objectives are maximizing the density of admissible starts and minimizing the distance from the old rightmost mark to the **last** new mark. The exact Pareto frontier (start and end are shifts from the old rightmost mark) is:

| New marks | Step | First feasible start | End at that start | Density |
|---:|---:|---:|---:|---:|
| 4 | 6 | 14 | 32 | 18225/3866599 |
| 4 | 30 | 26 | 116 | 72900/3866599 |
| 4 | 210 | 20 | 650 | 145800/3866599 |
| 6 | 30 | 306 | 456 | 100/51243 |
| 6 | 210 | 152 | 1202 | 200/17081 |

Thus 210 *doubles* the four-mark density at 1440 and *sextuples* the six-mark density, while bringing the last mark closer in both cases. For six marks, optimizing the first start alone instead would favor D=150, starting at shift 6; its end at 756 and lower density are both worse than D=30 starting at shift 306. Among all steps in the cap, max-density ties for four marks are 210,420,630,840,1050,1260, and for six marks are 210,420,630,840,1050.

## Exact procedure

For each active prime p let M_p be the missing set in the coordinate in which the second old mark is zero. The forbidden starting residues are the intersection over m∈M_p of {m−iD:0≤i<h}. CRT gives the product of the surviving fractions. The true end cost is the first acceptable positive start shift plus (h−1)D, not just the first shift. Exclude steps not divisible by 6 immediately because p=2 and p=3 are covered in full by any such progression when h≥4. For every other step, test all the marked primes. For the end optimum we can stop the first-start search at 1202: in both cases a known max-density step ends by that time, so a previously unread start cannot affect the frontier. Densities are still measured over the complete periodic CRT space, unaffected by that search cutoff.

This follows the [marked-band minimum versus gluing distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/e28ec8f959cba671bc3063e8cf57b7cc76165c75/abstract-concepts/collatz-marked-band-minima-and-seam-compatibility.md), the [common physical slot test](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/phase-window-common-physical-witness.md), and the [residue register versus singular-series ledger](https://github.com/eliottcassidy2000/math/blob/a65db81606d27a7db93c9db559bc5d60587ef3bd/research/gilbreath-launch-minimal-missing-residue-register.md). None of these optimizations asserts legal inverse launches or simultaneous primality. It gives a smaller exact target window before those tests.

```js
const R=664613997892457936451903530140172290n;
const bank=[[2,[1]],[3,[2]],[5,[3]],[7,[2]],[11,[4]],[13,[12]],[17,[4]],[19,[10]],[23,[10]],[29,[22]],[31,[22]],[37,[1,9]],[41,[5,6,38]],[43,[2,7,13,27,38]],[47,[14,30,40,41]]];
const gcd=(x,y)=>y?gcd(y,x%y):x;
function run(h){
 const out=[];
 for(let D=6;D<=1440;D+=6){
  let a=1n,b=1n,B=[];
  for(const [p,M] of bank) if(M.length<=h){
   let f=new Set();
   for(let x=0;x<p;x++){
    const occupied=new Set(Array.from({length:h},(_,i)=>(x+i*D)%p));
    if(M.every(m=>occupied.has(m)))f.add(x);
   }
   a*=BigInt(p-f.size);b*=BigInt(p);
   if(f.size)B.push([p,Number(R%BigInt(p)),f]);
  }
  const g=gcd(a,b);a/=g;b/=g;
  let n=1;while(n<=1202&&!B.every(([p,r,f])=>!f.has((r+n)%p)))n++;
  out.push([D,n,n<=1202?n+(h-1)*D:Infinity,a,b]);
 }
 const cmp=(x,y)=>x[3]*y[4]-y[3]*x[4];
 const max=out.reduce((x,y)=>cmp(x,y)>=0n?x:y);
 if(!out.some(x=>x[2]<=1202&&cmp(x,max)===0n))throw Error("search cap");
 const pareto=out.filter(x=>!out.some(y=>y[2]<=x[2]&&cmp(y,x)>=0n&&(y[2]<x[2]||cmp(y,x)>0n))).sort((x,y)=>x[2]-y[2]);
 return [pareto.map(x=>x.join(":")).join(","),out.filter(x=>cmp(x,max)===0n).map(x=>x[0]).join(",")];
}
if(run(4).join(";")!=="6:14:32:18225:3866599,30:26:116:72900:3866599,210:20:650:145800:3866599;210,420,630,840,1050,1260")throw Error(4);
if(run(6).join(";")!=="30:306:456:100:51243,210:152:1202:200:17081;210,420,630,840,1050")throw Error(6);
```
