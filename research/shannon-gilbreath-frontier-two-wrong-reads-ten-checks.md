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


## Adaptive extension: exactly five extra physical checks

Read the third row first, with no feedback restrictions on the subsequent extra physical reads. Worst-case cost drops from ten fixed reads to **five adaptive reads**, under the same trusted-span and two-error assumptions. Among the 41 distinct ambiguous starting states (remaining error counts for all possible tapes), the numbers requiring 1,2,3,4,5 more reads are respectively 11,17,9,2,2. The two hard transcripts are the exact reference third row, and that row with a lone 1 at index 12. The latter also controlled the one-error problem, but here the *exact* row is hard as well.

For a given transcript, a tape begins with residual budget 2 minus its Hamming mismatch count. One exact candidate per reference tape and the 17 rivals above suffice because a candidate initially farther than four can never share a transcript within two of the reference row. For each available report, decrease a candidate's budget by one iff the answer differs from that candidate's true value, and discard negative budgets. A state resolves as soon as all candidates are of the same class. The code tests whether at least one available physical read resolves every successor state in the remaining depth. Candidate values and one generic other answer exhaust the distinct successors. A read constant on surviving candidates can be skipped (the adversary may give the common answer, leaving the state unchanged). Reports with the same equality partition are interchangeable up to renaming their answers, but their multiplicity is kept so no physical address is read twice. Initial reads only need values 0 through 3 and one other value; all initially plausible true row entries lie in that range.

Append this replay after the earlier one:
```js

const NN=R.length, T0=R.map(([e,k,p])=>k===0), words=R.map(([e,k,p])=>D(D(D(gaps(p)))));
const profiles=new Map,near=(a,b)=>a.reduce((s,x,i)=>s+Number(x!==b[i]),0);
function insert1(q){
const d=words.map(w=>2-near(w,q)),key=d.map(x=>x<0?"x":x).join("");
if(d.some((v,i)=>v>=0&&!T0[i]))profiles.set(key,{d,q:[...q]});
}
insert1(W);
let q=[...W];for(let i=0;i<q.length;i++)for(let v=0;v<=4;v++)if(v!==W[i]){
 q[i]=v;insert1(q);
 for(let j=i+1;j<q.length;j++)for(let w=0;w<=4;w++)if(w!==W[j]){q[j]=w;insert1(q);q[j]=W[j];}
 q[i]=W[i];
}
const answers=rec.map(([d,i])=>R.map(([e,k,p])=>src[d](gaps(p))[i]));
let parts=new Map;for(let j=0;j<answers.length;j++){
const h=answers[j],u=[...new Set(h)],k=h.map(x=>u.indexOf(x)).join(",");if(!parts.has(k))parts.set(k,{h,j,count:0});parts.get(k).count++;}
const pool=[...parts.values()].filter(x=>new Set(x.h).size>1);
function solve(B,K){
 let memo=new Map(),used=pool.map(p=>p.count);
 function go(d,k){
 let y=false,n=false;
 for(let i=0;i<d.length;i++) if(d[i]>=0){if(T0[i])y=true;else n=true;}
 if(!(y&&n))return -1;
 if(k===0)return -2;
 const all=d.flatMap((v,i)=>v>=0?[i]:[]);
 const mem=d.map(x=>x<0?"x":x).join("")+"/"+k+"/"+used.join(".");
 if(memo.has(mem))return memo.get(mem);
 let choices=[];
 for(let t=0;t<pool.length;t++)if(used[t]){
  const h=pool[t].h, so=new Set(all.map(i=>h[i]));if(so.size<2)continue; 
  so.add(-1);let q=[];
  for(let v of so){let a=d.map((z,i)=>z>=0?z-Number(h[i]!==v):-1);
    q.push([a,a.reduce((s,w)=>s+Math.max(0,w+1),0)]);}
  choices.push([t,q.sort((a,b)=>b[1]-a[1])]);
 }
 choices.sort((a,b)=>a[1][0][1]-b[1][0][1]);
 for(const [t,q] of choices){used[t]--;let y=q.every(([a])=>go(a,k-1)!==-2);used[t]++;if(y){memo.set(mem,t);return t;}}
 memo.set(mem,-2);return -2;
 }
 return [go(B,K),memo.size];
}

if(profiles.size!==41)throw Error("starting states");
const costs={};
for(const p of profiles.values()){
 let k=1;while(solve(p.d,k)[0]===-2)k++;
 costs[k]=(costs[k]||0)+1;
}
if(JSON.stringify(costs)!==JSON.stringify({1:11,2:17,3:9,4:2,5:2}))throw Error("minimax");
```
