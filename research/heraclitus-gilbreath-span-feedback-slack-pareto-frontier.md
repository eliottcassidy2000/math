# The full span-tag versus feedback frontier of the cap-14 cone

Extend the [tight-budget span-symbol thresholds on actual primes](https://github.com/eliottcassidy2000/math/blob/222fd10f7064eb6553b4e27d4545024bee869acb/research/gilbreath-noisy-span-tradeoff-actual-prime-certificates.md). Same model: width at least five, ordinary gaps at most 14 with at most two above 8, trusted top parity and all adjacent direction signs (including ties), and an optional fixed tag of the compressed span S=∑ floor(half-gap/2). The target is the first **positive** hot depth or none; new queries are distinct physical second-bit cells. Let t be the number of possible wrong answers, e the number of flagged erasures, and D=2t+e+1. We no longer require that the new-query budget equal D, and explicitly allow feedback.

**Without a span tag**, the exact values on actual consecutive primes are:

| Lies t | Allowed erasures e | Fixed locations after the trusted transcript | Feedback after each answer |
|---:|---|---|---|
| 0 | 0, 1, 2, 3, 4 | 2, 3, 5, 6, 8 | **2, 3, 4, 5, 6** |
| 1 | 0, 1, 2 | 5, 6, 8 | **5, 6, 7** |
| 2 | 0 | 8 | **8** |

For D≥6, no number of reads always suffices without a tag. For the **complete frontier** with at most s trusted span symbols:

- For s=2, the optimal budget is D for D≤6 and impossible otherwise.
- For s=3 the same holds through D=8; for s=4 it holds through D=12.
- Five symbols let you use zero fresh reads at any fault budget.

Feedback therefore helps only in the untagged part of the frontier. With no lies it saves as many as two reads in the displayed range. With two lies and no erasures it saves none. These are translated-cone information bounds, not prime-2 descent.

## Proof

Use [Fermat's exhaustive collision recursion](https://github.com/eliottcassidy2000/math/blob/7ee82dc7fa804c7b71828235bb1bb6cc611b3d3c/research/fermat-gilbreath-parity-sign-collision-extinction-all-widths.md) through width 16. A pair with equal transcript shares both restricted transcripts, and at least one restricted pair is still different; extending on both sides is exhaustive. No admissible collisions survive at width 16 or higher. Above prime 17 the wheel bound automatically applies. For starts ≤17 we compare their actual prefixes with every matching candidate whose overlapping width-16 windows are admissible, and compare the small starts with each other. This adds just one unlike-target fiber outside the wheel census: 11212 against 33636, at width five and distance nine. Both words also occur on actual consecutive primes (starts 3 and 67777). It does not change any budget in the table.

There are 216 unlike-target transcript fibers in the wheel calculation. Of these, 210 are pairs and six are triples. Exactly one triple has three distinct targets, with words 12151, 34353, 36373; these occur on actual consecutive primes at starts 18041, 6323, 426383. The unordered informative cell types (which candidate is the outlier in a binary read) have multiplicities 6,3,3. The other five triples have two target labels.

For two unlike-label pairs on a fiber, if either full distance is below D no bank works. Otherwise use common separating cells first, followed by dedicated cells for each pair: the minimum is 2D−min(D,|intersection|). For the three-label triple, each selected informative cell separates exactly two pairs. For a total of B cells of three types with capacities a_i, each type's usage is at most B−D; a bank exists precisely when ∑min(a_i,B−D)≥B (and B≥D). For (6,3,3) at D≤5 this is exactly B≥ceil(3D/2). The exact census checks that every other fiber meets that budget. The actual triple gives the lower bound. The extra small-start fiber is only a pair and has distance nine. For D≥6 the actual words 23451 and 23453, starting at 13903 and 15073, disagree on exactly five cells and have distinct first-hit labels.

For feedback, partition fresh cells by their bit vector across the fiber, up to complementation. Record the count left in each type, each candidate's remaining lie allowance (−1 if impossible), and the shared remaining erasure budget. For each fresh type, take one plus the maximum cost of its two answer branches and (if available) its erased branch; minimize over types. A state with one target label has zero cost. An uninformative cell cannot help in the worst case, because the adversary can give its common truthful answer. The recursion is exact and finite since every query uses a new cell. The displayed actual triple attains all nine finite feedback lower bounds, including the different costs at the same value of D. There is no claim that only D matters within the untagged adaptive game.

For s=2,3,4, the cited fixed-budget constructions supply the upper bounds. A budget below D cannot resolve even one retained unlike-label pair: erase the first e distinguishing reads, then split at most 2t remaining differing answers between the two candidates. Thus below D a tag would already have to solve the problem alone, which needs five symbols by the actual span clique. Above the distance cutoffs for s=2,3,4, the actual-distance cliques in the cited paper force a retained pair of full distance below D; feedback and extra reads cannot rescue it.

## Replay

The word and collision routines below are inherited from the cited collision-extinction note. The extra loop independently checks all actual starts ≤17 at every relevant width through 16.

```js
function measure(w){
 let row=w.slice(),key=w.map(x=>x&1).join('')+'/',mask=0n,k=0n,H=-1;
 for(let d=0;row.length;d++){
  for(const x of row)mask|=BigInt(x>>1&1)<<k++;
  if(d>0&&H<0&&row[0]>1)H=d;
  const t=row.slice(1).map((v,i)=>v-row[i]);key+=t.map(x=>Math.sign(x)+1).join('');row=t.map(Math.abs);
 }
 return [key,mask,H];
}
function admissible(w){
 if(w.filter(x=>x>4).length>2)return false;
 for(const p of [3,5,7,11,13,17,19,23,29,31]){
  if(p>w.length+1)break;
  let x=0,S=new Set([0]);for(const h of w)S.add(x=(x+2*h)%p);
  if(S.size===p)return false;
 }
 return true;
}
function pop(x){let n=0;while(x){x&=x-1n;n++;}return n}
function replay(C){
 let P=new Map(),all=[];
 for(let i=1;i<=C;i++)for(let j=i+2;j<=C;j+=2)P.set(i+'|'+j,[[i],[j]]);
 for(let n=1;n<=29;n++){
  let groups=new Map(),bad=0,min=Infinity;
  for(const [u,v] of P.values()){
   const A=measure(u),B=measure(v);if(A[0]!==B[0])throw Error('collision');
   const g=groups.get(A[0])||new Set();g.add(u.join(','));g.add(v.join(','));groups.set(A[0],g);
   if(A[2]!==B[2]){bad++;min=Math.min(min,pop(A[1]^B[1]));}
  }
  if(n>=5)all.push([n, [...groups.values()].map(v=>[...v].map(w=>w.split(',').map(Number)))]);
  if(!P.size)return all;
  let Q=new Map(),memo=new Map();
  function key(w){const s=w.join(',');if(!memo.has(s))memo.set(s,admissible(w)?measure(w)[0]:null);return memo.get(s)}
  for(const [u,v] of P.values())
   for(let a=1;a<=C;a++)for(let b=(a%2?1:2);b<=C;b+=2)for(let L=0;L<2;L++){
    let x=L?[a,...u]:[...u,a],y=L?[b,...v]:[...v,b],s=x.join(','),t=y.join(',');
    if(s>t){[s,t]=[t,s];[x,y]=[y,x];}
    if(Q.has(s+'|'+t))continue;
    const A=key(x);if(A&&A===key(y))Q.set(s+'|'+t,[x,y]);
   }
  P=Q;
 }
 throw Error('not extinguished by width 29');
}

function cost(g,D){
 let m=[];for(let i=0;i<g.length;i++)for(let j=i+1;j<g.length;j++)if(g[i].h!==g[j].h)m.push(BigInt(g[i].mask)^BigInt(g[j].mask));
 if(!m.length)return 0;
 const ds=m.map(pop);if(Math.min(...ds)<D)return Infinity;if(m.length===1)return D;
 if(m.length===2)return 2*D-Math.min(D,pop(m[0]&m[1]));
 const cap=[pop(m[0]&m[1]),pop(m[0]&m[2]),pop(m[1]&m[2])];
 for(let b=D;b<=cap.reduce((a,v)=>a+v,0);b++)if(cap.reduce((a,c)=>a+Math.min(c,b-D),0)>=b)return b;
 throw Error("triangle");
}
function obs(gs,D,B){
 let H=new Map;
 for(const g of gs)for(let k=1;k<(1<<g.a.length);k++){
  const w=g.a.filter((_,i)=>k>>i&1);if(cost(w,D)<=B)continue;
  const K=[...new Set(w.map(u=>u.S))].sort((a,b)=>a-b);if(!H.has(K.join()))H.set(K.join(),{K,w,n:g.n,cost:cost(w,D)});
 }
 const T=[...H.values()].sort((a,b)=>a.K.length-b.K.length),J=[];
 for(const a of T)if(!J.some(b=>b.K.every(x=>a.K.includes(x))))J.push(a);
 return J;
}
function color(H,k){
 if(H.some(e=>e.K.length===1))return null;
 const V=[...new Set(H.flatMap(e=>e.K))].sort((a,b)=>H.filter(e=>e.K.includes(b)).length-H.filter(e=>e.K.includes(a)).length),q={};
 function go(i,max){if(i===V.length)return {...q};
  for(let j=0;j<=Math.min(k-1,max+1);j++){q[V[i]]=j;if(!H.some(e=>e.K.every(v=>q[v]===j))){const x=go(i+1,Math.max(max,j));if(x)return x;}}
  delete q[V[i]];return null;
 }return go(0,-1);
}
function shapes(g){let A=Array(1<<g.length).fill(0),m=g.map(x=>BigInt(x.mask));for(let j=0n;j<120n;j++){let b=0;for(let i=0;i<g.length;i++)b|=Number(m[i]>>j&1n)<<i;b=Math.min(b,((1<<g.length)-1)^b);if(b)A[b]++;}return A;}
function solve(g,t,e,plan){
 let C=shapes(g),memo=new Map();
 function f(L,E,C){
  if(new Set(g.filter((_,i)=>L[i]>=0).map(x=>x.h)).size<=1)return 0;
  const key=[L,E,C].join(";");
  if(memo.has(key))return memo.get(key);
  let best=Infinity,arg=-1;
  for(let m=1;m<C.length;m++)if(C[m]>0){
   const hits=L.filter((v,i)=>v>=0&&(m>>i&1)).length,c=L.filter(v=>v>=0).length;
   if(!hits||hits===c)continue;
   let V=C.slice();V[m]--;
   const costs=[0,1].map(b=>f(L.map((l,i)=>l<0?-1:Math.max(-1,l-Number((m>>i&1)!==b))),E,V));
   if(E)costs.push(f(L,E-1,V));
   const val=1+Math.max(...costs);
   if(val<best){best=val;arg=m;}
  }
  if(plan)plan.set(key,arg);memo.set(key,best);return best;
 }
 return {value:f(g.map(()=>t),e,C),shape:C,memo:memo.size};
}
const data=[];
const prime=n=>n>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(n))-1)},(_,i)=>i+2).every(d=>n%d!==0);
function actual(p,w){let q=p,S=new Set([p]);for(const h of w){q+=2*h;S.add(q);}
 for(let n=p;n<=q;n++)if(S.has(n)!==prime(n))throw Error("prime certificate");
 return w;
}
const wheel=replay(7),early=new Map(),P=[];
for(let p=3;p<=400;p+=2)if(prime(p))P.push(p);
for(let i=0;P[i]<=17;i++){
 let V=[[]],row=[],closed=false;
 for(let j=i;j+1<P.length;j++){
  row.push((P[j+1]-P[j])/2);
  if(row.at(-1)>7||row.filter(x=>x>4).length>2){closed=true;break;}
  const [key]=measure(row),Q=[];
  for(const w of V)for(let h=1;h<=7;h++){
   const z=w.concat(h);
   if(z.filter(x=>x>4).length<=2&&admissible(z.slice(-16))&&measure(z)[0]===key)Q.push(z);
  }
  V=Q;
  if(row.length>=5){
   if(!early.has(key))early.set(key,new Map());
   const T=early.get(key);
   for(const w of [row,...V])T.set(w.join(),w.slice());
  }
 }
 if(!closed)throw Error("extend the list of small primes");
}
const lift=w=>{const [key,mask,h]=measure(w);return{w,key,mask,h,S:w.reduce((s,x)=>s+(x>>1),0)};};
for(const [n,gs]of wheel)for(const g of gs){
 const a=g.map(lift);
 if(new Set(a.map(x=>x.h)).size>1)data.push(a);
}
if(data.length!==216||data.filter(a=>a.length===3).length!==6)throw Error("fiber census");
const ex=[...early.values()].map(g=>[...g.values()].map(lift)).filter(a=>a.some(x=>!admissible(x.w))&&new Set(a.map(x=>x.h)).size>1);
if(ex.length!==1||ex[0].map(x=>x.w.join("")).join()!=="11212,33636"||pop(ex[0][0].mask^ex[0][1].mask)!==9)throw Error("small-start fiber");
actual(3,[1,1,2,1,2]);actual(67777,[3,3,6,3,6]);
data.push(ex[0]);
for(const [D,k] of [[1,2],[6,2],[7,3],[8,3],[9,4],[12,4],[13,5]]){
 const H=obs(data.map(a=>({a,n:a[0].w.length})),D,D);
 if(!color(H,k)||color(H,k-1))throw Error("tag threshold");
}
if(!color(obs(data.map(a=>({a,n:a[0].w.length})),1,0),5))throw Error("five-tag extension");
const witness=[[18041,"12151"],[6323,"34353"],[426383,"36373"]].map(([p,s])=>{const w=actual(p,Array.from(s,Number)),[key,mask,h]=measure(w);return{key,mask,h};});
if(witness.some(w=>w.key!==witness[0].key)||new Set(witness.map(w=>w.h)).size!==3)throw Error("triple witness");
const a=actual(13903,[2,3,4,5,1]),b=actual(15073,[2,3,4,5,3]),A=measure(a),B=measure(b);
if(A[0]!==B[0]||A[2]===B[2]||pop(A[1]^B[1])!==5)throw Error("pair witness");
const cases=[[0,0,2],[0,1,3],[0,2,4],[0,3,5],[0,4,6],[1,0,5],[1,1,6],[1,2,7],[2,0,8]];
for(const [t,e,m]of cases){
 const D=2*t+e+1;
 if(Math.max(...data.map(a=>cost(a,D)))!==Math.ceil(3*D/2)||cost(witness,D)!==Math.ceil(3*D/2))throw Error("fixed");
 if(Math.max(...data.map(a=>solve(a,t,e).value))!==m||solve(witness,t,e).value!==m)throw Error("feedback");
}
```
