# Exact census of the first joint twelve-mark clearance

For the fixed leading cap-83 row, [joint clearance first occurs at 233](https://github.com/eliottcassidy2000/math/blob/04e65562417a858623d8e219083a7306ac9be3ea/research/littlewood-gilbreath-twelve-marks-frozen-versus-joint-clearance.md). The [forced-last-bucket proof](https://github.com/eliottcassidy2000/math/blob/26f78120e538ebfa46d24c9c4e3c3755a4d72f8f/research/gilbreath-shift-thirty-joint-233-forced-last-and-old-span-debt.md) pins prime 233 to half-offset pair $\{105,338\}$ in every such clearance. There are exactly **49,344** physical CRT classes attaining complete clearance at this cutoff. Of these, **600** have precisely two old holes at cutoff 223, namely $\{105,120\}$, and **48,744** have three. No class has a different number of old holes. The three-hole case gives 19 distinct old masks, the largest fiber being $\{105,119,120\}$ with 14,760 classes. Together with the two-hole case there are 20 old masks.

For the pinned late triple $227:\{120,347\}$, $229:\{119,348\}$, $233:\{105,338\}$, there are 15,360 full classes: 600 clear old site 119 early and 14,760 pay for it at 229. Thus even the same late triple does not determine the old debt. These numbers count endpoint-compatible residue classes covering interiors; they certify no prime endpoint.

## Counting without covering-column overcount

In the [two-old-hole reduction](https://github.com/eliottcassidy2000/math/blob/f2672a7624e64bb91a58cf4c35b7c40ce006d3b8/research/littlewood-gilbreath-twelve-mark-joint-two-old-holes.md), every prime must select one bucket with one of the 28 outside sites. Pinning 233 leaves 27 primes and 27 outside sites. For each remaining prime/outside-site pair there is exactly one bucket, if it avoids the endpoint marks. Its inside sites are coverage requirements, not exact-use requirements: more than one chosen bucket may hit the same inside site.

Branch on the currently least-supported unmet column, considering prime, outside-site, and coverage columns alike. At a column, partition solutions by their **first** chosen candidate from a fixed order of its candidates. When branching on a later candidate, remove the earlier candidates without choosing them. When choosing a candidate, remove all competitors for its prime or its outside site; leave competitors for its coverage columns, because a later assignment can legitimately hit the same site. The first-candidate partition proves unique enumeration even when the branching column is only a coverage obligation. A word held separately accumulates old sites hit by primes at most 223; it cannot be reconstructed from the final coverage mask.

```js
const E=[0,30,62,99,137,167,215,245,275,305,335,365], ps=[];
for(let p=2;p<=233;p++)if(ps.every(q=>q*q>p||p%q))ps.push(p);
const s=69797929287393764063439298823113n,R=[];
for(let i=1;i<365;i++)if(!E.includes(i)&&ps.filter(p=>p<=83).every(p=>(s+2n*BigInt(i))%BigInt(p)!==0n))R.push(i);
const D=new Set([2,20,48,50,68,104,119,140,170,194,209,218,224,257,308,338,344,347,350,354,359,362]),O=R.filter(i=>!D.has(i)),H=[],Q=ps.filter(p=>p>83&&p<=229),P=[[233,105]];
const hits=(p,x)=>R.filter(v=>(v-x)%p===0);
const late=P.flatMap(([p,x])=>hits(p,x)), U=O.filter(v=>!late.includes(v));
const V=R.filter(v=>!late.includes(v)), W=V.filter(v=>D.has(v));
if(Q.length!==27||U.length!==27||R.length!==50) throw Error('setup');
const old=R.filter(x=>x<335), A=[];
for(let i=0;i<Q.length;i++)for(let j=0;j<U.length;j++){
 const q=Q[i],o=U[j];if(E.some(e=>(e-o)%q===0))continue;
 const g=hits(q,o);if(g.some(x=>H.includes(x)))continue;
 let cover=0n;for(const x of g){let k=W.indexOf(x);if(k>=0)cover|=1n<<BigInt(k+54);}
 const exact=(1n<<BigInt(i))|(1n<<BigInt(j+27));const om=q<=223?g.reduce((m,x)=>{let k=old.indexOf(x);return k<0?m:m|(1n<<BigInt(k));},0n):0n;A.push({bits:cover|exact,i,j,om,o});
}
const opts=Array(54+W.length).fill(0n), idx=new Map();
for(let i=0;i<A.length;i++){
 const b=1n<<BigInt(i);idx.set(b,i);for(let j=0;j<opts.length;j++)if((A[i].bits>>BigInt(j))&1n)opts[j]|=b;
}
const kills=A.map(v=>opts[v.i]|opts[v.j+27]);
const memo=new Map(),hist={},masks={},latePairs={};let nodes=0;
function count(av,need,mark=0n,a227=0,a229=0){
 if(!need){const p=old.filter((_,i)=>!(mark>>BigInt(i)&1n));hist[p.length]=(hist[p.length]??0)+1;let s=p.join();masks[s]=(masks[s]??0)+1;let key=a227+','+a229;latePairs[key]=(latePairs[key]??0)+1;return 1n;}
 const key=av.toString(36)+"|"+need.toString(36), past=memo.get(key);if(past===0n)return past;
 nodes++;let best=0n,min=Infinity;
 for(let ns=need;ns;ns&=ns-1n){
  const j=(ns&-ns).toString(2).length-1;let b=av&opts[j],n=0;
  if(!b){memo.set(key,0n);return 0n}
  for(let x=b;x&&n<min;x&=x-1n)n++;
  if(n<min){min=n;best=b;}
 }
 let ans=0n;
 for(let b=best;b;b&=b-1n){let l=b&-b,i=idx.get(l);ans+=count(av&~kills[i],need&~A[i].bits,mark|A[i].om,Q[A[i].i]===227?A[i].o:a227,Q[A[i].i]===229?A[i].o:a229);av&=~l;}
 memo.set(key,ans);return ans;
}
const total=count((1n<<BigInt(A.length))-1n,(1n<<BigInt(opts.length))-1n);
if(total!==49344n||hist[2]!==600||hist[3]!==48744||Object.keys(hist).length!==2||Object.keys(masks).length!==20||masks['105,120']!==600||masks['105,119,120']!==14760||latePairs['120,348']!==15360)throw Error('census');
```
