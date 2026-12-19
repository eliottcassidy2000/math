# Exactly ten mixed checks correct two wrong frontier reports

Extend the [one-error sharp budget](https://github.com/eliottcassidy2000/math/blob/a51ecf3f123ec48ef038758e15846c360747ea57/research/shannon-gilbreath-cap-ten-frontier-one-wrong-read-three-checks.md) and the [erasure hypergraph](https://github.com/eliottcassidy2000/abstract-structures/blob/0bbb217449d9d2d9efc1a210d47257c568e6ffa4/concepts/local-update-global-read/gilbreath-cap-ten-erasure-hypergraph-through-seven.md). Span 292 is trusted, the full prime wheel is imposed, and all 43 named third-row entries are supplied. Two reports may be wrong anywhere, including the added reports. The task is to recognize the pair of reference tapes, not to tell them apart.

Exactly ten distinct extra physical reports are necessary and sufficient when allowed to choose from gaps, rows 1–2, or prefix positions. One optimal bank reads the zero-based gap indices
```
11, 12, 15, 16, 17, 25, 44, 45
```
and the two first difference indices 10 and 43. Prefix positions alone cannot do it, even if read in full: some distance-two row rivals change only one prefix position, and hence stay at total distance three instead of the required five.

The finite enumeration finds 5, 5, 7 outsiders at third-row distances 2, 3, 4, respectively, with none at distance 1. Larger distances require no extra check. Compare each outsider to each reference tape: an outside tape initially at distance k needs at least 5−k further mismatches on the chosen checks. This is both necessary and sufficient by intersection of radius-two Hamming balls. Removing duplicates and demands already implied by smaller supports leaves just five demands on the extra-read addresses. Four of them have pairwise disjoint supports, requiring 3+3+1+3=10 reports. They come from the rivals in the {8,12}, {12,16}, {23,24,25,26}, and {41,42} third-row erasure branches, respectively. The fifth demand overlaps the terminal branch and the displayed bank also satisfies it. Thus this is a direct disjoint-support certificate, not just an optimization result.

The recursion below is [Erdős's frontier enumeration](https://github.com/eliottcassidy2000/math/blob/d97b0d5194cbcc6db090e7412e99c22fe0123ddd/research/erdos-gilbreath-seven-erasure-prefix-repair-budgets.md) restricted to four row discrepancies, with the multicover check appended. It counts congruence-admissible tapes, not consecutive-prime witnesses.

```js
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
    if(b&&k===4)continue;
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
 if(!mp.has(v)||mp.get(v)<5-k)mp.set(v,5-k);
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

const ten=[[0,11],[0,12],[0,15],[0,16],[0,17],[0,25],[0,44],[0,45],[1,10],[1,43]];
const chosen=rec.reduce((z,[d,i],j)=>ten.some(([h,k])=>d===h&&i===k)?z|bit0(j):z,0n);
if(R.length!==19 || Z.length!==5 || Z.some(([x,d])=>pop(x&chosen)<d))throw Error("upper");
const [a,b,c,d]=Z.slice(0,4), disjoint=[a,b,c,d].every(([x],i,A)=>A.slice(0,i).every(([y])=>!(x&y)));
if(!disjoint||[a,b,c,d].reduce((s,[x,w])=>s+w,0)!==10)throw Error("lower");
```
