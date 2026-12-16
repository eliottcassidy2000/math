# Four scattered arcs repair the truthful Rule 30 phase anchor against one lie

At pivot 10, [37 consecutive arcs identify the phase in the absence of errors, and 53 consecutive arcs are sharp for one wrong bit](https://github.com/eliottcassidy2000/abstract-structures/blob/2e357234cad682b9e18a840e0ae4eb0d3212a0cf/concepts/exact-vs-noisy-traces/rule30-one-anchor-noisy-consecutive-windows.md). Keep that original 37-arc anchor, which can itself contain the lie. **Complete phase then costs exactly four more physical arcs, fixed or adaptive.** A fixed bank at offsets 117, 119, 120, 131 attains 41 total arcs. If the four extras themselves must form an interval they do not suffice: the sharp second interval has length five, for example offsets 116–120. For parity alone the original 37 arcs need exactly two more, at offsets 40 and 41, for a total of 39. Offsets here start at 0.

This is a tradeoff between *physical arc count*, *geometry of the repair*, and *span*. The 41-arc phase bank is not a subset of the old 53-consecutive-arc bank: if we insist on exactly four extras after the length-37 anchor, the earliest possible last offset is 131.

## Frontiers for both a fixed bank and feedback

Each number is an **additional** arc count. Fixed scattered banks and adaptive trees have the same minima on the following eight anchor lengths. The last column gives the smallest possible span of a fixed bank that attains the minimum in the phase column (largest offset plus one).

| Initial consecutive arcs | Parity repair | Full phase repair | Minimum phase span |
| ---: | ---: | ---: | ---: |
| 36 | 3 | 4 | 286 |
| 37 | 2 | 4 | 132 |
| 38 | 2 | 3 | 268 |
| 39 | 1 | 3 | 263 |
| 40 | 1 | 3 | 137 |
| 41 | 0 | 3 | 127 |
| 42 | 0 | 3 | 67 |
| 43 | 0 | 3 | 65 |

For anchor length 37 the raw alternating transcript encoded as the little-endian integer 45812984490 leaves phases 473, 475, 477, 986, 988, 990. Only phase 988 can still spend the lie. With three follow-up queries, the five spent candidates need one leaf each, while the unspent one needs at least four leaves (truthful or one lie at any of the three positions). That is nine leaves in a depth-three binary tree. This simple lower bound applies even with feedback. With length 38 the corresponding transcript leaves five spent candidates, already too many for two follow-ups. For parity at length 37, the transcript 91625968988 leaves phases 472 (lie unspent) and 987 (lie spent): no single query can guarantee different outcomes. The rest of the adaptive table is checked by exact minimax on every nontrivial one-lie list.

## Exact search and scope

Start with the [same marked Rule 30 tournament anchor](https://github.com/eliottcassidy2000/abstract-structures/blob/0747860fae5dd8ed7c5f39b5a220b99cb6b04d73/concepts/exact-vs-noisy-traces/rule30-one-anchor-exact-xor-phase-price.md). For a pair of phases with different target labels, subtract the number of mismatches in the initial window from three. A positive deficit specifies how many selected extras must be mismatch positions of that pair. The fixed problem is therefore a multicover. Spare offsets with identical mismatch patterns are interchangeable; at most three copies ever matter, because all deficits are at most three, and we keep the earliest copies when pricing span. In the search, any successful set must hit a chosen unsatisfied pair. Branch on the first chosen offset hitting it, and exclude earlier options in that branch. The replay checks the attained first span and the immediately preceding infeasible one.

For feedback enumerate every initial raw transcript within Hamming distance one of a true phase, retaining the remaining lie budget for each candidate. A spare offset is just a binary column on that list; when two such columns are identical, their actual multiplicity is still kept. On each answer decrement the lie allowance exactly on incompatible candidates and recurse on the reduced list. Full-period repetition is irrelevant to the listed lower bounds: a class has at most three demanded copies in the fixed problem, and within the listed budgets the minimax lower checks also use the same nonrepeated physical offsets of the first period. The elementary lower bounds above allow even a more generous physical query pool.

We are solving a **prescribed consecutive first window plus repair** problem. These results neither give the global optimum with no prescribed window nor address the unmarked moving Rule 30 center.

## Replay (JavaScript)

```js
const OUT=console.log;
function word(k){const P=1<<k,lim=(1n<<BigInt(4*k+16))-1n;const F=x=>(x^((x<<1n)|(x<<2n)))&lim;let y=1n;for(let i=0;i<P/2;i++)y=F(y);const q=y^1n,a=BigInt((q&-q).toString(2).length-1);const z=[];y=1n;for(let i=0;i<P;i++){z.push(Number(y>>a&1n));y=F(y);}return z;}
function pairs(k,w,d,j=k){let z=word(k),P=z.length,mask=P-1,tag=(1<<j)-1,A=[];for(let x=0;x<P;x++)for(let y=x+1;y<P;y++)if((x^y)&tag){let t=0;for(let s=0;s<w&&t<d;s++)t+=z[(x+s)&mask]^z[(y+s)&mask];if(t<d)A.push([x,y,d-t]);}return {z,A};}

function solve(z, A, w, cap,H=z.length){
 const P=z.length;
 const N=A.length, full=(1n<<BigInt(N))-1n, B=A.map((r,i)=>1n<<BigInt(i));let two=0n,three=0n;
 A.forEach((a,i)=>{if(a[2]===2)two|=B[i];if(a[2]===3)three|=B[i];});
 let S=[];const uniq=new Map;
 for(let s=w;s<H;s++){let b=0n;for(let i=0;i<N;i++){const [x,y]=A[i];if(z[(s+x)%P]!==z[(s+y)%P])b|=B[i];}if(!b)continue;
  if(!uniq.has(b))uniq.set(b,[s]);else if(uniq.get(b).length<3)uniq.get(b).push(s);
 }
 for(const [b,ids] of uniq)for(const id of ids)S.push([b,id]);
 const hit=B.map(x=>S.flatMap(([b],i)=>b&x?[i]:[]));
 function nbits(x){let n=0;for(;x;x&=x-1n)n++;return n;}
 function dfs(r,t,u,k,sel,ban){
   if(!r)return sel;
   if(!k||(k===1&&t)||(k<=2&&u))return null;
   if(k===1){for(let i=0;i<S.length;i++){if(!ban.has(i)&&(S[i][0]&r)===r)return [...sel,S[i][1]];}return null;}
   let best=null;
   for(let j=0;j<N;j++)if(r&B[j]){
    const arr=hit[j].filter(i=>!ban.has(i)), d=(u&B[j])?3:(t&B[j])?2:1;
    if(arr.length<d)return null;
    if(!best||arr.length-d<best[0])best=[arr.length-d,arr];
   }
   // Witness partition: first chosen column hitting one unsatisfied pair.
   const cand=best[1].map(i=>[i, nbits(S[i][0]&r)]).sort((a,b)=>b[1]-a[1]);const forbid=new Set(ban);
   for(const [i] of cand){forbid.add(i);const b=S[i][0];
    const a=dfs((r&~b)|(t&b),(t&~b)|(u&b),u&~b,k-1,[...sel,S[i][1]],forbid);if(a)return a;
   }return null;
 }
 for(let k=0;k<=cap;k++){const r=dfs(full,two|three,three,k,[],new Set);if(r)return r;}
 return null;
}

function lists(k,w){
 const z=word(k),P=z.length,mask=P-1,map=new Map;
 function add(v,x,a){if(!map.has(v))map.set(v,[]);map.get(v).push([x,a]);}
 for(let x=0;x<P;x++){let v=0n;for(let i=0;i<w;i++)v|=BigInt(z[(x+i)&mask])<<BigInt(i);
  add(v,x,1);for(let i=0;i<w;i++)add(v^(1n<<BigInt(i)),x,0);}
 return {z,map};
}
function can(z,ls,w,k,j){
 const m=ls.length;if(m<2)return true;const P=z.length,mask=P-1;
 const target=ls.map(([i])=>i&((1<<j)-1));
 if(target.every(t=>t===target[0]))return true;
 const sig=new Map();
 for(let i=w;i<P;i++){let a=0;for(let h=0;h<m;h++)a+=(z[(i+ls[h][0])&mask]<<h);sig.set(a,Math.min((sig.get(a)??0)+1,k));}
 const Q=[...sig], A=ls.map(r=>r[1]); const memo=new Map;
 function dfs(a,d){
  let f=null,distinct=false,total=0;
  for(let i=0;i<m;i++)if(a[i]>=0){if(f===null)f=target[i];else if(f!==target[i])distinct=true;total+=a[i]?d+1:1;}
  if(!distinct)return true;if(!d)return false;
  if(j===Math.log2(P)&&total>2**d)return false;
  const key=d+":"+a.join()+":"+Q.map(r=>r[1]).join();if(memo.has(key))return memo.get(key);
  const avail=[];
  for(let i=0;i<Q.length;i++)if(Q[i][1]){const [s]=Q[i];const row=[a.map((v,h)=>v<0?-1:v-((s>>h)&1)),a.map((v,h)=>v<0?-1:v-(1-((s>>h)&1)))];
   const sizes=row.map(B=>B.reduce((p,v)=>p+(v>=0?(v?d:1):0),0));
   avail.push([i,row,Math.max(...sizes)]);
  }
  avail.sort((l,r)=>l[2]-r[2]);
  for(const [i,row] of avail){Q[i][1]--;const ok=dfs(row[0],d-1)&&dfs(row[1],d-1);Q[i][1]++;if(ok){memo.set(key,true);return true;}}
  memo.set(key,false);return false;
 }
 return dfs(A,k);
}

const check=(x,m)=>{if(!x)throw Error(m);};
function verify(z,A,S){for(const [x,y,d] of A)check(S.reduce((n,s)=>n+(z[(x+s)%z.length]^z[(y+s)%z.length]),0)>=d,"bad repair");}
const table=[
 [36,3,4,3,4,286],[37,2,4,2,4,132],[38,2,3,2,3,268],[39,1,3,1,3,263],
 [40,1,3,1,3,137],[41,0,3,0,3,127],[42,0,3,0,3,67],[43,0,3,0,3,65],
];
for(const [w,fp,ff,ap,af,L] of table){
 for(const [j,need,ad] of [[1,fp,ap],[10,ff,af]]){
  const {z,A}=pairs(10,w,3,j),b=solve(z,A,w,need);
  check(b!==null&&b.length===need,"fixed minimum");verify(z,A,b);
  if(j===10){check(solve(z,A,w,need,L-1)===null,"span lower");verify(z,A,solve(z,A,w,need,L));}
  const J=lists(10,w), bad=[...J.map.values()].filter(S=>S.length>=2);
  check(bad.every(S=>can(z,S,w,ad,j)),"adaptive upper");
  if(ad>0)check(bad.some(S=>!can(z,S,w,ad-1,j)),"adaptive lower");
 }
}
const {z,A}=pairs(10,37,3,10);verify(z,A,[117,119,120,131]);
verify(z,A,[116,117,118,119,120]);
for(let s=37;s+4<=1024;s++)check(A.some(([x,y,d])=>[s,s+1,s+2,s+3].reduce((n,b)=>n+(z[(x+b)%1024]^z[(y+b)%1024]),0)<d),"four-arc second interval");
OUT("verified Table, physical spans, one-lie trees, and two-window distinction");
```
