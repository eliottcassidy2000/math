# Making the sharp twelve-site word consecutive costs 37–45 further guard primes

The exact cap-144 geometry leaves [one twelve-site sharp word up to reversal](https://github.com/eliottcassidy2000/math/blob/7af64fbd9bf428986b114003e618931b2ef7fbb2/research/gilbreath-induced-twelve-cycle-sharp-gap-cap-144.md). Its odd-slot offsets are
```
0, 12, 18, 36, 90, 162, 227, 257, 305, 323, 335, 341
```
Once the forced holes at 3, 5 and 7 are used, making all **145** remaining interior unwanted odd sites composite by CRT takes **at least 37** further distinct guard primes. The explicit bank below uses **45**. This is a bracket, not a claim of optimum 37 or 45. It applies equally under reversal. It prices a modular preblocking certificate, not prime occurrence.

## Lower bound

At a guard prime p one can choose only one residue layer, and it must avoid every marked offset. Branch on the choices (including not using that prime) for 11,13,17,19,23, the first five primes with useful multilayer capacities. There are 50,960 branch leaves when only layers covering at least two of the 145 sites are retained. This loses no lower-bound validity: a singleton at an early prime is relaxed to a later unlimited cost-one singleton. At each leaf discard covered sites, then compute the maximum remaining capacity of each later prime. Give all those maxima full credit, even when they overlap physically, and give unlimited singleton guards. Sort capacities and count the fewest entries with sum at least the number left. Adding the chosen early guards and taking the minimum gives 37. Here all p>341 are genuine singleton rows because the offsets lie in [0,341], so every other prime is covered by the relaxation.

## Upper certificate

The following pairs (p,r) mean “block the odd-slot offsets congruent to r mod p.” Keep each listed multilayer, then assign one distinct prime above 341 to each listed remaining singleton (take the first eleven such primes). In the full integer chart b+2v, impose b≡−2r mod p. Because every layer avoids the marked offsets and there is one residue per prime, CRT supplies a common class of starts.

```
11:6 13:7 17:15 19:7 23:11 29:27 31:8 37:1 41:5 43:35 47:26 53:47 59:7 61:1 67:21 71:42 73:23 79:63 83:48 89:53 97:64 103:7 107:81 109:71 113:60 127:73 131:16 139:7 149:141 151:95 199:77 211:41 223:68 263:3
singletons: 92, 108, 122, 152, 158, 165, 183, 192, 203, 263, 272
```
These are 34 multilayer guards and 11 other guards. To use the certificate for actual compositeness, restrict to sufficiently large starts so that an unwanted site divisible by its guard prime is larger than that prime. Nothing here proves all twelve intended sites prime at any start.

## Replay

```js
const V=[0,12,18,36,90,162,227,257,305,323,335,341],H=341,P=[];
for(let i=3;i<=500;i+=2)if(!P.some(p=>p*p<=i&&i%p===0))P.push(i);
const R=p=>new Set(V.map(x=>x%p));
const U=Array.from({length:H-1},(_,i)=>i+1).filter(x=>!V.includes(x))
 .filter(x=>[3,5,7].every(p=>R(p).has(x%p)));
if(U.length!==145)throw Error("forced wheel");
const rows=P.filter(p=>p>7&&p<=H).map(p=>({p,S:Array.from({length:p},(_,r)=>r)
 .filter(r=>!R(p).has(r)).map(r=>({r,A:U.flatMap((x,i)=>x%p===r?[i]:[])}))
 .filter(x=>x.A.length>1)})).filter(x=>x.S.length);
function lower(rows,N,d){
 const occ=new Int8Array(N);let leaves=0,best=Infinity,witness;
 const max=rows.map(o=>Math.max(...o.S.map(q=>q.A.length)));
 function scan(i,t,u,W){if(i===d){leaves++;
  const hist=new Int16Array(16);
  for(let k=d;k<rows.length;k++){let c=1;for(const z of rows[k].S){let v=0;for(const j of z.A)if(!occ[j])v++;if(v>c)c=v;if(c===max[k])break;}hist[c]++;}
  let r=N-u,s=t;for(let j=15;j>=2&&r>0;j--){const q=Math.min(hist[j],Math.ceil(r/j));s+=q;r-=q*j;}s+=Math.max(0,r);
  if(s<best){best=s;witness=W.slice();}return;}
  scan(i+1,t,u,[...W,null]);for(const q of rows[i].S){let du=0;for(const j of q.A)if(occ[j]++===0)du++;
  scan(i+1,t+1,u+du,[...W,q.r]);for(const j of q.A)occ[j]--;}
 }
 scan(0,0,0,[]);return {d,best,witness,leaves};
}

const L=lower(rows,U.length,5);
if(L.best!==37||L.leaves!==50960)throw Error(JSON.stringify(L));
const A=[[11,6],[13,7],[17,15],[19,7],[23,11],[29,27],[31,8],[37,1],[41,5],[43,35],[47,26],[53,47],[59,7],[61,1],[67,21],[71,42],[73,23],[79,63],[83,48],[89,53],[97,64],[103,7],[107,81],[109,71],[113,60],[127,73],[131,16],[139,7],[149,141],[151,95],[199,77],[211,41],[223,68],[263,3]],tail=[92,108,122,152,158,165,183,192,203,263,272];
A.push(...tail.map((x,i)=>[P.filter(p=>p>H)[i],x]));
if(A.length!==45||new Set(A.map(x=>x[0])).size!==45||
   A.some(([p,r])=>R(p).has(r))||U.some(x=>!A.some(([p,r])=>x%p===r)))
 throw Error("upper certificate");
```
