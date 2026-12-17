# Eight adaptive marking queries identify a hidden quartic intercept’s full local rule

The [ten-mark obstruction](https://github.com/eliottcassidy2000/math/blob/1734403975cc49620a4797e66516397b21fb149d/research/gilbreath-quartic-alias-local-ten-mark-interaction.md) concerns checking one given marking at one intercept. Here the intercept is hidden. You can submit a set of named marks and learn one bit: does a compatible checkpoint exist at that intercept? The goal is to recover its **whole local compatibility rule**, not its exact intercept and not the global legality of a fixed hidden marking. The [1,296 marking fingerprints](https://github.com/eliottcassidy2000/math/blob/9d6b190fccb12d9065c03a8c1a0b95f1dc8e203b/research/gilbreath-quartic-alias-full-six-state-fingerprint-census.md) are the transposed problem.

**Exact result.** The 2,145 intercepts give 186 different local rules, and precisely eight adaptive bits are needed to recover the rule. No query in a sufficient eight-bit tree uses more than nine marks. This arity is sharp even with an unlimited number of queries: all queries of size at most eight together leave only 172 classes. For example intercepts 0 and 15 agree through size eight and differ on the nine-mark mask ef11 in the source bit order. Thus size ten is needed to describe some individual rules as forbidden-subset lists, but size nine suffices to recognize the rule from this known family.

## Why the computation certifies both cutoffs

For each phase, enumerate the allowed shifts by the reduced CRT root-image test. The maximal masks of the surviving shifts are a canonical antichain for that phase's local rule. Distinct antichains differ on at least one membership query. The 186 distinct antichains immediately give the depth lower bound: seven questions have at most 128 leaves. The census by allowed query arity sizes 1,…,9 is 1,13,33,43,63,103,158,172,186.

For the depth upper bound the replay builds a decision tree using only queries of arity at most nine. It skips constant or duplicate splits and any split with a branch larger than that child's binary information capacity. Choices are tried in increasing larger-branch size. Once it finds a tree, a separate traversal follows actual yes/no answers for every one of the 2,145 phases, verifies the allowed arity and depth, and compares the terminal antichain against its direct root-image census. So the upper bound depends only on verification of a concrete tree, not on a heuristic lower bound. All counts here are for modular checkpoint patterns; no claim of prime occurrence is made.

```js
const D=[0,2,6,8,30,32,36,38],N=[60,62,66,68,-30,-28,-24,-22],P=[3,5,7,11,13];
const mod=(x,p)=>(x%p+p)%p;
const V=P.map(p=>new Set(Array.from({length:p},(_,j)=>(j**4+3*j)%p)));
const bit=(s,L,Q)=>L.reduce((m,d,i)=>Q.some(p=>(s+d)%p===0)?m|1<<i:m,0);
const shifts=Array.from({length:15015},(_,s)=>s).filter(s=>bit(s,D,P)===255)
 .map(s=>[s,bit(s,D,P.slice(0,4))|(bit(s,N,P)<<8)]);
const tests=D.map((_,i)=>(1<<i)|(1<<(8+i)))
 .concat(D.slice(0,4).map((_,i)=>(1<<(8+i))|(1<<(12+i))));
const legal=Array.from({length:256},(_,e)=>e).filter(e=>!((e>>4)&e))
 .map(e=>(255^e)|(e<<8));
if(legal.length!==81)throw Error("legal pattern count");



const tables=[], seen=new Map(), phase=[];
for(let b=0;b<2145;b++){
 const L=[...new Set(shifts.filter(([s])=>P.every((p,i)=>V[i].has(mod(s-b,p)))).map(x=>x[1]))].sort((a,b)=>b-a);
 const M=L.filter((m,i)=>!L.slice(0,i).some(s=>(s&m)===m)), key=M.join();
 if(!seen.has(key)){seen.set(key,tables.length);tables.push(M);}
 phase.push(seen.get(key));
}
const n=tables.length,full=(1n<<BigInt(n))-1n;
if(n!==186)throw Error("class count");
const pc=x=>{let w=0;for(;x;x&=x-1)w++;return w;};
const questions=new Map();
const hist=[];
for(let k=1;k<=9;k++){
 for(let q=1;q<65536;q++)if(pc(q)===k){
  let a=0n;
  for(let i=0;i<n;i++)if(tables[i].some(m=>(m&q)===q))a|=1n<<BigInt(i);
  if(!a||a===full)continue;
  const b=a&1n?a^full:a;
  if(!questions.has(b))questions.set(b,[q,a]);
 }
 const z=[...questions.keys()];
 hist.push(new Set(tables.map((_,i)=>z.map(b=>Number((b>>BigInt(i))&1n)).join(""))).size);
 if(k===8&&!z.every(b=>((b>>BigInt(phase[0]))&1n)===((b>>BigInt(phase[15]))&1n)))throw Error("short distinguishes 0 and 15");
}
if(hist.join()!=="1,13,33,43,63,103,158,172,186")throw Error("arity census");
const Q=[...questions.values()],bad=Array.from({length:9},()=>new Set());
function pop(x){let c=0;for(;x;x&=x-1n)c++;return c;}
function solve(S,n,d){
 if(n===1)return {L:S};
 if(n>1<<d||bad[d].has(S))return null;
 const opts=[],used=new Set(),cap=1<<(d-1);
 for(const [q,P] of Q){
  const X=S&P,Y=S^X;if(!X||!Y)continue;
  const key=X<Y?X:Y;if(used.has(key))continue;used.add(key);
  const x=pop(X),w=Math.max(x,n-x);
  if(w<=cap)opts.push([w,q,X,Y,x]);
 }
 opts.sort((a,b)=>a[0]-b[0]);
 for(const [w,q,X,Y,x] of opts){
  const yes=solve(X,x,d-1);if(!yes)continue;
  const no=solve(Y,n-x,d-1);if(no)return {q,yes,no};
 }
 bad[d].add(S);return null;
}
const tree=solve(full,n,8);if(!tree)throw Error("eight-query tree not found");
for(let b=0;b<2145;b++){
 let node=tree,read=0;const i=phase[b];
 while(!node.L){if(pc(node.q)>9||++read>8)throw Error("bad query");node=tables[i].some(x=>(x&node.q)===node.q)?node.yes:node.no;}
 if(node.L!==(1n<<BigInt(i)))throw Error("wrong decoded class");
}

```
