# Actual-prime binary reset at spacing fourteen through 10^14

The [depth-18 spacing bound](https://github.com/eliottcassidy2000/math/blob/62ff42c0101b8fd88c0d9dac4d8165c4ef3f1a5b/research/littlewood-gilbreath-gap-ten-binary-reset-sharp-spacing.md) proves a binary reset with gap tens at least fifteen gap indices apart. With spacing *fourteen*, some words are admissible at every prime. Nevertheless **row 18 is binary for actual consecutive-prime windows above 11 ending at or below 10^14**, with ordinary gaps at most ten and successive tens separated by at least fourteen gap indices. This is a finite exclusion. The four admissible words still give conditional counterexamples at unrestricted height under Dickson.

Two words, and their reverses, are the only 19-gap shapes that attain height >=2 with this spacing and are admissible at every prime. In half-gaps the words are:

- A = (5,1,2,1,2,4,3,2,3,3,4,3,2,4,5,4,3,3,2).
- B = (5,1,2,3,4,3,2,1,2,3,4,3,2,4,5,4,3,3,2).

For the classification, stream each 19-gap cone on the 2310 wheel as in the spacing theorem, now letting the distance be 14. Retain the nonbinary apices and check offsets modulo 13,17,19. No higher prime can make a tuple of twenty sites inadmissible. Above start 2000, take the resulting four patterns and CRT the permitted starts through 31. Sieve those arithmetic progressions by every prime through 2000. There are only nine remaining orientation/start pairs, all ruled out by a marked composite. Starts from 12 through 2000 were handled directly by finding the actual next nineteen primes and testing their gaps and apex; no nonbinary cone met the spacing and cap. The [one-ten sieve through 10^13](https://github.com/eliottcassidy2000/math/blob/3cd9a778cac035074f497cf91aab1db35348fb77/research/gilbreath-isolated-gap-ten-depth-seventeen-through-ten-trillion.md) illustrates why a small-start check must test consecutiveness rather than just a tuple.

| Shape | CRT starts tested | Remaining start | Composite offset | One factor |
|---|---:|---:|---:|---:|
| A | 17199836 | 71725911952381 | 12 | 9539 |
| A | | 24557413747861 | 0 | 1178033 |
| B | 14742690 | 36130307397871 | 0 | 1362437 |
| B | | 21546842764441 | 10 | 94343 |
| reverse B | 14742684 | 30485030941567 | 10 | 108007 |
| reverse B | | 40103545767487 | 4 | 1695643 |
| reverse A | 17199747 | 40103545767487 | 4 | 1695643 |
| reverse A | | 76674568866097 | 0 | 342233 |
| reverse A | | 80546385534817 | 0 | 141371 |

The two appearances of 40103545767487 are distinct shapes rejected by the *same* composite site. No primality assumption is used for the large-start exclusion. The next row is XOR and so are all further rows in the window. This says nothing about the leading wall at 2 or unbounded windows.

## Replay

```js
const P=[];for(let p=2;p<=2000;p++)if(P.every(q=>p%q))P.push(p);
function offsets(g){let s=0;return [0,...g.map(v=>s+=2*v)];}
function apex(g){while(g.length>1)g=g.slice(1).map((v,i)=>Math.abs(v-g[i]));return g[0];}
const good=(O,r,p)=>O.every(x=>(x+r)%p!==0);
const admiss=(O,p)=>new Set(O.map(x=>x%p)).size<p;
const A=[5,1,2,1,2,4,3,2,3,3,4,3,2,4,5,4,3,3,2];
const B=[5,1,2,3,4,3,2,1,2,3,4,3,2,4,5,4,3,3,2];
const S=[A,B,B.slice().reverse(),A.slice().reverse()];
const W=2310,unit=Array.from({length:W},(_,r)=>[2,3,5,7,11].every(p=>r%p));
const edges=Array.from({length:20},()=>new Uint8Array(19));
const seen=new Set(), buf=[];
function visit(r,n,last){
 if(n===19){
  if(edges[19][18]>1&&[13,17,19].every(p=>admiss(offsets(buf),p)))seen.add(String(buf));
  return;
 }
 for(let b=1;b<=5;b++){
  if(b===5&&n-last<14)continue;
  const t=(r+2*b)%W;
  if(!unit[t])continue;
  let u=edges[n],v=edges[n+1];v[0]=b;
  for(let j=1;j<=n;j++)v[j]=Math.abs(v[j-1]-u[j-1]);
  buf.push(b);visit(t,n+1,b===5?n:last);buf.pop();
 }
}
for(let r=0;r<W;r++)if(unit[r])visit(r,0,-100);
if(seen.size!==4||S.some(g=>!seen.has(String(g))))throw Error("shapes");

const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
for(let a=12;a<=2000;a++)if(prime(a)){
 let a0=a, g=[],last=-100, valid=true;
 for(let p=a+1;g.length<19;p++)if(prime(p)){
  let b=(p-a0)/2;
  if(b>5||(b===5&&g.length-last<14)){valid=false;break;}
  if(b===5)last=g.length;
  g.push(b);a0=p;
 }
 if(valid&&apex(g)>1)throw Error("small start");
}
const table=[
 [[71725911952381,12,9539],[24557413747861,0,1178033]],
 [[36130307397871,0,1362437],[21546842764441,10,94343]],
 [[30485030941567,10,108007],[40103545767487,4,1695643]],
 [[40103545767487,4,1695643],[76674568866097,0,342233],[80546385534817,0,141371]]
];
for(let i=0;i<4;i++){
 const O=offsets(S[i]);let R=[0],M=1;
 for(const p of P.filter(p=>p<=31)){
  let next=[];for(const r of R)for(let j=0;j<p;j++)if(good(O,r+M*j,p))next.push(r+M*j);
  R=next;M*=p;
 }
 const G=P.filter(p=>p>31).map(p=>[p,Uint8Array.from({length:p},(_,r)=>+good(O,r,p))]);
 let count=0,hits=[];
 for(let r of R)for(let a=r;a+O.at(-1)<=10**14;a+=M)if(a>2000){
  count++;let j=0;while(j<G.length&&G[j][1][a%G[j][0]])j++;
  if(j===G.length)hits.push(a);
 }
 if(count!==[17199836,14742690,14742684,17199747][i]||String(hits)!==String(table[i].map(t=>t[0])))throw Error("sieve");
 for(const [s,o,f] of table[i])if(!O.includes(o)||f<=1||f>=s+o||BigInt(s+o)%BigInt(f)!==0n)throw Error("factor");
}
```
