# The full cap-six phase has a unique fixed two-lie bank

Extends the [one-lie hybrid calculation](https://github.com/eliottcassidy2000/math/blob/16260b975b89cf86b2d3edd3b756a10019b5ce32/research/gauss-gilbreath-full-phase-hybrid-one-lie.md). Use its same twenty tapes, output (reject, or accept and give g_3−g_6 mod 3), three report families, and independently faultable reports with no rereads. The exact fixed budget for two lies is **20**, with a unique optimal bank among the informative reports:
```
occupancy offsets: 6 10 18 22 36 40 42 46
indexed half-gaps: 1 2 3 4 5 6 7
indexed offsets:   2 3 4 6 7
```
It also handles any lie/erasure mix with 2t+s≤4. No procedure of either kind handles 2t+s≥5 even using every report. In particular occupancy plus gaps alone, or occupancy plus indexed offsets alone, cannot correct two lies.

## Five neighboring conflicts force the whole bank

Prefix/suffix changes at a single splice produce five cross-output pairs whose full report difference sets are:
```
O18 O22 G3 G4 P4
O10 O18 G2 G3 P3
O6  O10 G1 G2 P2
O36 O40 G5 G6 P6
O42 O46 G6 G7 P7
```
Distance five forces every report in each of the five sets; their union is exactly the displayed bank. On the full phase every cross-output pair differs on at least five bank reports, so no other reports are needed. An unrestricted two-lie test between a cross-output pair at distance four or less fails even adaptively: one can answer jointly and spend at most two lies for each possible tape. With erasures the corresponding threshold is distance ≤2t+s by erasing part of those differing reports and dividing the rest between lies. The first displayed conflict has only four differences in O+G and three in O+P.

## Replay

Use the phase enumeration and report arrays A,O,G,P from the linked one-lie proof (before its function solve). The following checks the exact 20-column bank and its five forcing witnesses; it also checks that no fixed bank smaller than 15 achieves distance four (one lie and one erasure, or three erasures), and finds 144 optimal banks at that distance.
```js
const Q=['O','G','P'].flatMap(k=>hy[k].map(([i,...v])=>[k+i,v]));
const D=[];
for(let i=0;i<20;i++)for(let j=0;j<i;j++)if(A[i].y!==A[j].y)
 D.push(Q.reduce((s,[_,v],k)=>s|(v[i]!==v[j]?1<<k:0),0));
const pop=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
const K=D.filter(m=>pop(m)===5).reduce((s,m)=>s|m,0);
if(pop(K)!==20||Math.min(...D.map(m=>pop(m&K)))!==5)throw Error('bank');
const L=[...new Set(D)].sort((a,b)=>pop(a)-pop(b))
 .filter((m,i,R)=>!R.slice(0,i).some(r=>(r&m)===r));
const seen=new Set();let best=25,count=0;
function go(B,k){
 if(k>best||seen.has(B))return;seen.add(B);
 let X=0,need=0,cost=Infinity;
 for(let d of L){let h=4-pop(B&d),r=d&~B,n=pop(r);if(h<=0)continue;
  if(h>n||k+h>best)return;
  let c=1;for(let i=1;i<=h;i++)c=c*(n-i+1)/i;
  if(c<cost){X=r;need=h;cost=c;}}
 if(!need){if(k<best){best=k;count=0;}count++;return;}
 function add(S,n,t){if(!n){go(B|t,k+need);return;}
  while(S){let x=S&-S;S^=x;add(S,n-1,t|x);}}
 add(X,need,0);
}
go(0,0);
if(best!==15||count!==144)throw Error('distance four');
```
The fixed bank ladder for all three types thus reaches 11,15,20 at distances 3,4,5. The novel distinction at two lies is that both indexed read types become mandatory. This concerns a finite tape-report model, not actual prime occurrence.
