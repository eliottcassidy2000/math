# Three wrong frontier reports: nine adaptive checks are sharp

Use the [same trusted-span frontier and allowed physical reports](https://github.com/eliottcassidy2000/math/blob/20c94a084f03ec17bd4e4f5167c4c306821fddfa/research/shannon-gilbreath-frontier-three-four-errors-and-ceiling.md). With three wrong reports the sharp fixed bank takes twenty extra checks. If one reads the full third row first and then chooses the extra individual checks adaptively, the exact worst-case cost is **nine**.

## Lower bound: a weighted disjoint-support argument

On the exact reported third row, the reference tape still has a budget of three errors. Each of the three distance-two rivals from the [two-error disjoint-support proof](https://github.com/eliottcassidy2000/math/blob/f4d111f1ae86c6cc360cede7e81464e2d1302809/research/gilbreath-exact-row-adaptive-star-lower-bound.md) has one error left. Their sets of distinguishing extra reads are pairwise disjoint. Follow the reference answers until the last of the three sets is about to be queried for a second time. Two other sets have already cost at least two reads each. The last rival has so far spent just one error on its set, so answer according to that rival from this point. The reference can still match three differing answers as errors. Thus this final set costs one read before the deviation and four at or after it, and the total is at least 2+2+1+4=9. If some set is never touched twice on the reference-answer path, the test cannot resolve that path. More generally the same argument with f≥2 faults gives 4f−3, without proving an upper bound for other fault counts.

## Upper bound: exact finite decision recursion

A true tape farther than six third-row cells from the reference cannot be compatible with any transcript that the reference could also have produced. Enumerate all outsiders within six and group the possible third-row transcripts by the remaining error budgets of all candidate tapes. There are 330 ambiguous states. The counts by minimum number of additional reads 1 through 9 are **46, 110, 73, 55, 22, 13, 9, 0, 2**. The two hard profiles have representative transcripts the exact reference row, and a single 1 at zero-based index 12. In the proof search each new read decrements precisely the budgets of candidates that disagree with the report. Rows can return 0–3, so a single extra symbol represents all other reported values. A read constant on every surviving tape never helps the worst case; the common answer leaves the state unchanged. Each remaining read is available at most once, except that different raw addresses with the same answer partition are counted with multiplicity.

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
    if(b&&k===6)continue;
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
 if(!mp.has(v)||mp.get(v)<7-k)mp.set(v,7-k);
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

const NN=R.length, T0=R.map(([e,k,p])=>k===0), words=R.map(([e,k,p])=>D(D(D(gaps(p)))));
const profiles=new Map,near=(a,b)=>a.reduce((s,x,i)=>s+Number(x!==b[i]),0);
const q=[...W], d=words.map(w=>3-near(w,W));
const move=(j,v,sgn)=>{for(let i=0;i<words.length;i++)d[i]+=sgn*(Number(words[i][j]!==W[j])-Number(words[i][j]!==v));};
function inits(start,k) {
 if(d.some((v,i)=>v>=0&&!T0[i])){
   const key=d.map(x=>x<0?"x":x).join("");
   if(!profiles.has(key))profiles.set(key,{d:[...d],q:[...q]});
 }
 if(k<=0||Math.max(...d.filter((_,i)=>!T0[i]))< -k)return;
 for(let i=start;i<q.length;i++)for(let v=0;v<=4;v++)if(v!==W[i]){
    q[i]=v;move(i,v,1);inits(i+1,k-1);move(i,v,-1);q[i]=W[i];
 }
}
inits(0,3);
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
 for(let i=0;i<d.length;i++)if(d[i]>=0&&T0[i])for(let j=0;j<d.length;j++)if(d[j]>=0&&!T0[j]&&d[i]+d[j]>=k)return -2;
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

const counts={};
for(const p of profiles.values()){
 let j=1;while(j<=9&&solve(p.d,j)[0]===-2)j++;
 counts[j]=(counts[j]||0)+1;
}
if(JSON.stringify(counts)!==JSON.stringify({1:46,2:110,3:73,4:55,5:22,6:13,7:9,9:2}))
 throw Error("adaptive census");
```

This is for congruence-admissible tapes and noisy physical reports, not pooled check bits or consecutive-prime witnesses.
