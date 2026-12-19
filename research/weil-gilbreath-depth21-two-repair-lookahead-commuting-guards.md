# Two guard purchases at the depth-21 seam

Start from [Euclid's fixed depth-21 phase](https://github.com/eliottcassidy2000/abstract-structures/blob/21bf9697ae04592c26f9300023f63d9d2b4b3da4/abstract-concepts/gilbreath-depth21-cheapest-vs-longest-fixed-phase-repair.md) (269567 mod 930930) after accepting offsets 126 and 132. Keep the existing guard residues and accepted sites. Permit a purchase only when the next unguarded even offset would violate admissibility or make a new hot apex. Each purchase adds one odd prime, guarding that failed offset but no accepted offset. We count new cold columns after offset 132. There is no long-gap quota in this calculation.

With **two** purchases, the exact longest continuation is **23** cold columns. It ends at offset **272**; the next unguarded site 282 exhausts residues mod 19. The uniquely cheapest pair attaining 23 is **17 then 23**, giving the final phase 155734877 mod 363993630. The one-purchase longevity winner 41 also reaches 23, but needs 17 second and costs the larger modulus 648858210. In fact **17 then 41** and **41 then 17** lead to the same final phase **203212307 mod 648858210**, with the same accepted word. The purchase times differ: 17 first pauses before 216, whereas 41 first accepts 224 and pauses before 236. The residues commute because 216−134=2·41 and 236−134=6·17.

The common optimal continuation is
```
140,146,152,156,162,174,176,180,182,194,200,204,
210,212,224,240,242,246,254,260,264,266,272.
```
Both apices are binary at every new accepted site. First-hit depths stay as in the original marked prefix; this does not turn the cold apices into a first-hot statistic.

## All-prime upper bound via a finite horizon

Replay through offset H=400. At a failure b, any previously unused odd prime p>H/2 can guard only b among even offsets in [0,H]: any second congruent even offset would be at distance at least 2p. It also cannot strike an accepted site. Thus, for the two-purchase test, it is enough to keep the two smallest distinct primes above H/2 as representatives, along with every smaller unused odd prime. Their representatives have the least possible products for their respective large-prime choices. The exact test visits 1,158 two-purchase branches, none reaching H. This proves the bound over all primes, not merely over a prime list; the same argument with three representatives works if three purchases are allowed.

For the initial repair only 17, 29, 41 and legal primes above 41 occur, as in Euclid's one-purchase result. The maximizing branches all start with 17 or 41. Every legal second purchase after 17 reaches 23; after 41 only 17 reaches 23, and the other branches reach 22. Every first prime other than 17 and 41 gives 15 after two purchases. The strict product minimum follows from the same replay, respecting the true size of a large representative. This rule does not allow preemptively treating an acceptable site as composite or retuning any previous phase.

Archive lenses: [shared witness gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) keeps one phase and one accepted prefix; [local update vs global read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) separates the apex replay from first-hit depth; [exact vs noisy traces](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/archive-notes.md) distinguishes matching final phases from matching the order of purchases. These are finite admissible continuations, not verified consecutive-prime blocks.

## Three purchases

The same finite-horizon argument with H=550 checks 93,337 branches. None reaches the horizon. The **unique** longest three-purchase plan is **17, 23, 19**, buying **54** cold columns in total, ending at offset **506**, then failing at offset **512** mod 29. The third purchase is made at offset 282. In particular, the equality of the two-purchase traces does not guarantee equal third-purchase performance: replacing 23 by 41 buys the same 23 columns at two purchases, but does not reach 54 with a third purchase.

```js
const O0=[0,2,6,12,20,26,30,36,42,44,50,56,60,62,72,74,84,86,90,96,104,110,114,116,126,132];
const G0=[3,5,7,11,13,31].map(p=>[p,(p-269567%p)%p]);
const prime=p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return p>1};
function search(H,budget){
 const primes=Array.from({length:H+100},(_,i)=>i+2).filter(prime);
 const reps=[...primes.filter(p=>p<=H/2),...primes.filter(p=>p>H/2).slice(0,budget)].filter(p=>p>2);
 const A=[];
 const update=(L,x)=>{const F=[x];for(const y of L){x=Math.abs(y-x);F.push(x);}return F;};
 function run(O,G){
  O=O.slice();
  let L=[],R=[];for(let j=1;j<O.length;j++){const g=(O[j]-O[j-1])/2;L=update(L,g);if(j>1)R=update(R,g);}
  const res=primes.filter(p=>p>2&&p<=H/2+1).map(p=>[p,new Set(O.map(j=>j%p))]);
  for(let x=O.at(-1)+2;x<=H;x+=2){
   if(G.some(([p,r])=>x%p===r))continue;
   const bad=res.find(([p,S])=>p<=O.length+1&&S.size===p-1&&!S.has(x%p));
   if(bad)return {O,x,why:bad[0]};
   const g=(x-O.at(-1))/2, l=update(L,g),r=update(R,g);
   if(l.at(-1)>1||r.at(-1)>1)return {O,x,why:"hot"};
   for(const [p,S] of res)S.add(x%p);
   O.push(x);L=l;R=r;
  }
  return {O,x:null,why:"horizon"};
 }
 function go(O,G,L){
  const a=run(O,G);
  if(L.length>=budget||a.x===null){
   A.push([L,a.O.length-O0.length,a.O.at(-1),a.x,a.why]);return;
  }
  let any=false;
  for(const p of reps)if(!G.some(g=>g[0]===p)&&a.O.every(y=>y%p!==a.x%p)){
   any=true;go(a.O,[...G,[p,a.x%p]],[...L,p]);
  }
  if(!any)throw Error("no guard allowed");
 }
 go(O0,G0,[]);
 return A;
}
const A=search(400,2),B=search(550,3);
const prod=w=>w.reduce((a,b)=>a*b,1);
const optimum=T=>{const n=Math.max(...T.map(x=>x[1]));return T.filter(x=>x[1]===n).sort((a,b)=>prod(a[0])-prod(b[0]));};
const a=optimum(A),b=optimum(B);
if(A.length!==1158||B.length!==93337||[...A,...B].some(x=>x[3]===null))throw Error('unclosed horizon');
if(String(a[0])!=='17,23,23,272,282,19'||a.filter(x=>prod(x[0])===391).length!==1)throw Error('two');
if(b.length!==1||String(b[0])!=='17,23,19,54,506,512,29')throw Error('three');
```
