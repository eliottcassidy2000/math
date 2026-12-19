# The fixed physical fault-budget spectrum of the cap-ten frontier

Use the setup of the [two-error test](https://github.com/eliottcassidy2000/math/blob/cab0e39eda1ad7574945208e1379efa76aeb845c/research/shannon-gilbreath-frontier-two-wrong-reads-ten-checks.md): trusted span 292, full prime wheel, all 43 third-row entries, and any additional distinct physical checks from rows 0–2 or prefix positions. The output distinguishes the two target tapes as a class; any report, including an added one, may be wrong.

| Maximum number of wrong reports | 0 | 1 | 2 | 3 | 4 | 5 or more |
|---|---:|---:|---:|---:|---:|---:|
| Minimum fixed extra physical checks | 0 | 3 | 10 | 20 | 32 | impossible |

For three and four errors the explicit banks are:
```
three: row 0: 11 12 15 16 17 18 25 26 29 30 44 45
       row 1: 10 12 14 25 43 44
       row 2: 9 42
four:  row 0: 9 11 12 15 16 17 18 25 26 29 30 34 44 45
       row 1: 10 12 14 16 18 25 26 28 29 43 44
       row 2: 9 10 11 24 42 43
       prefix position: 44
```
Indices are zero based, and for prefix positions the starting point is omitted. Only rivals with third-row distance k≤2f matter for f faults; each requires 2f+1−k extra mismatches against each of the two reference tapes. The replay enumerates all such rivals, reduces the demands by containment, and certifies the minimum by branching on a remaining required support. For three errors, five disjoint supports already force 5+5+3+2+5=20. For four errors, a branch search proves 31 fails and checks the 32 bank.

The ceiling at five errors does not depend on optimization. Shifting only the penultimate site from offset 282 to 288 keeps the span and passes every prime wheel. Compared with the original reference, it changes two gaps, two row-1 cells, two row-2 cells, two row-3 cells, and the one prefix position. Even the full physical register has distance just nine; an exact common transcript can be arranged with at most five corruptions on either tape. This also rules out adaptive use of this same register at five errors, since an adversary can present that ambiguous transcript throughout. This argument does not rule out new pooled reports built from the physical inputs under a different error model.

Replay the following twice, at faults=3 and faults=4:
```js
const faults=3;
const O=[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292], T=O.map(x=>x===78?82:x);
const D=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
const W=D(D(D(D(O).map(x=>x/2)))), P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47];
const g=[],pos=[0],R=[], ab=Math.abs;
const out=(a,b,c,d)=>ab(ab(ab(d-c)-ab(c-b))-ab(ab(c-b)-ab(b-a)));
const bit=i=>1n<<BigInt(i);
function dfs(s,m,e,k){
  let i=g.length;
  if(i===46){
    if(!P.some(p=>new Set(pos.map(x=>x%p)).size===p)) R.push([e,k,pos.slice()]);
    return;
  }
  for(let x=1;x<=5;x++){
    const z=s+2*x,r=45-i,j=i-3;
    if(z+2*r>292||z+10*r<292)continue;
    const b=i>=3&&out(g[i-3],g[i-2],g[i-1],x)!==W[j];
    if(b&&k===2*faults)continue;
    const n=m.map((a,h)=>a&~(1<<(z%P[h])));
    if(!n.every(Boolean))continue;
    g.push(x);pos.push(z);dfs(z,n,b?e|bit(j):e,k+Number(b));g.pop();pos.pop();
  }
}
dfs(0,P.slice(0,4).map(p=>((1<<p)-1)^1),0n,0);

const src=[a=>a,D,a=>D(D(a)),a=>{let p=0;return a.map(x=>p+=2*x)}];
const gaps=p=>D(p).map(x=>x/2);
const rec=[];
for(let d=0;d<4;d++)for(let i=0;i<src[d](gaps(O)).length;i++)rec.push([d,i]);
let mp=new Map(), hist={};const bit0=i=>1n<<BigInt(i), pop=x=>{let y=0;for(;x;x&=x-1n)y++;return y;};
for(const [e,k,p] of R)if(k){hist[k]=(hist[k]||0)+1;for(const q of [O,T]){
 const v=rec.reduce((b,[d,i],j)=>src[d](gaps(p))[i]===src[d](gaps(q))[i]?b:b|bit0(j),0n);
 if(!mp.has(v)||mp.get(v)<2*faults+1-k)mp.set(v,2*faults+1-k);
}}
const Z=[...mp].filter(([x,d])=>![...mp].some(([y,e])=>x!==y&&(x&y)===y&&e>=d));
function find(t){
 const seen=new Set;
 function recu(S,l) {
  if(seen.has(S))return null;seen.add(S);
  let req=Z.map(([x,d])=>[x&~S,d-pop(x&S)]).filter(([,d])=>d>0);
  if(!req.length)return S;
  if(req.some(([x,d])=>pop(x)<d)||req.some(([,d])=>d>l))return null;
  req=req.sort(([x,d],[y,e])=>(pop(x)-d)-(pop(y)-e));
  let low=0,F=0n;for(const [x,d] of req)if((x&F)===0n){F|=x;low+=d;}if(low>l)return null;
  let [ss,h]=req[0];for(let q=ss;q;q&=q-1n){const b=q&-q;const a=recu(S|b,l-1);if(a!==null)return a;}
  return null;
 }
 return [recu(0n,t),seen.size];
}

const target=faults===3?20:32;
const [nothing]=find(target-1),[bank]=find(target);
if(nothing!==null||bank===null)throw Error("fixed budget");
```

All statements are finite inverse-fiber results, not prime adjacency.
