# Sharp cutoff 569 for the globally minimum-guard bank at Euclid's fixed phases

[Euclid's 40-fresh-prime optimum](https://github.com/eliottcassidy2000/math/commit/3725479f95a5b3a68a10d9ec8a9adb64fd15815c) is global over all 388,800 safe small-wheel phase choices through 89, with a witness of cap 647. Keeping his actual small-wheel phases, I reduce the maximum prime to **569** with the same globally optimum 40 fresh guards. Moreover 569 is **sharp for these fixed phases with 40 guards**. This is not the global cutoff optimum over other phases.

## Exact partition reduction

The fixed small phase residue assignment leaves 103 holes. A feasible set cover with 40 fresh primes can be disjointified by assigning each hole to one selected prime. All primes are distinct, and the resulting 40 nonempty packets each belong to one safe residue class. Conversely such a partition is a valid cover. A redundant or unused guard in a 40-bank would contradict Euclid's global count lower bound, so no omitted empty packet is necessary.

For cap 563 (the predecessor prime of 569), enumerate **all subsets** of each safe residue class of size at least two, not just whole classes. Each subset has its actual prime label. Size>=3 packets are large; each earns bonus size−2. If their total bonus is w, the remaining pairs/singletons must have exactly w−23 singletons, since 103 holes and 40 packets impose 103=80+w−singletons. Thus w>=23. Branch on incompatible large packets by either inclusion or exclusion. A safe bound for the remaining bonus is the sum of maximal available bonus over distinct primes. For each partial packing with w>=23, solve the leftover pairs and exactly w−23 singleton sites, retaining the actual prime on every pair. Singleton primes are chosen by an exact final bipartite matching, excluding already used primes. This accounts for overlapping original classes via every disjoint assignment, not just known whole-packet covers.

At 563 the exhaustive replay visits 750431 large-branch nodes, 33 pair/singleton subproblems, and 97 pair/singleton nodes. The highest compatible bonus encountered is 23. No branch succeeds; the search has no cutoff. Hence no bank of 40 exists at this cap and these fixed phases.

## Upper bank

The new bank has 63 odd primes total, cap 569, sum of primes 11397, and CRT modulus

    714619623804385813937478886567756433293493689743803541847070935039994189631686424976817833494723311182768169928856605029115298590.

The least positive representative used here is

    206331784762442341926017536148144165567353107650345513997307981772973726686022181793308698176906580601745193908463678524463845639.

The raw phase density improves by about 3.44236 over Euclid's displayed 647 bank. The new choice is not claimed globally optimum product or even the product optimum at fixed phases and cap 569. Dickson remains required for actual infinitely many consecutive-prime blocks.

## Complete finite replay (JavaScript)

```js
const g=[9,13,9,8,1,11,1,2,3,13,9,2,1,5,9,10,9,5,1,8,1,11,1,5,12,13,12,5,1,11,10,11,7,11,1,11,7,3,2,3,13,9,8,7,11,1,11,7,6,5,1,5,4,5,9,13,12,2,6,13,12,2,6,7,8,1,5,1,2,3,7,11,4,11,10,9,2,6,10,9,8,1,5,9,10,11,1,11,7,3,2,3,7,11,1,11,7,3,2,1,11,1,2,1,11,1,8,1,11,7,8,7,11,1,8,1,11,1,2,6,10,9,2,9,10,9,5,1,11,10,9,2,9,10,9,2,9,10,9,2,9,10,11,7,3,2,1,11,4,11,1,2,3,7,11,4,11,12,13,9,5,12],sm=[[3,2],[5,3],[7,6],[11,1],[13,10],[17,16],[19,10],[23,7],[29,18],[31,7],[37,34],[41,1],[47,3],[61,14],[43,23],[53,49],[59,30],[67,18],[71,4],[73,7],[79,12],[83,21],[89,61]],fresh=[[97,83],[101,56],[103,95],[107,64],[109,95],[113,60],[127,25],[139,15],[151,72],[167,58],[181,19],[199,83],[211,117],[229,112],[241,94],[251,43],[197,151],[277,175],[311,24],[379,156],[271,21],[409,312],[179,178],[557,235],[569,376],[233,126],[163,10],[491,196],[283,27],[349,188],[191,83],[499,46],[313,234],[281,133],[149,97],[269,208],[293,61],[353,291],[563,37],[331,215]];
const S=new Set([0]);let a=0;for(let d of g){a+=d;S.add(a);}
const holes=Array.from({length:a+1},(_,i)=>i).filter(x=>!S.has(x)),
R=holes.filter(x=>sm.every(([p,r])=>x%p!==r)),cap=563,
bank=[...sm,...fresh];
if(R.length!==103||fresh.length!==40||new Set(bank.map(([p])=>p)).size!==63||
 Math.max(...fresh.map(([p])=>p))!==569||
 [...S].some(x=>bank.some(([p,r])=>x%p===r))||
 holes.some(x=>bank.every(([p,r])=>x%p!==r)))throw Error("upper");
let x=1n,m=2n;for(let [p,r] of bank){let P=BigInt(p),k=0n;
 while((x+m*k+2n*BigInt(r))%P!==0n)k++;
 x+=m*k;m*=P;
}
if(m!==714619623804385813937478886567756433293493689743803541847070935039994189631686424976817833494723311182768169928856605029115298590n)throw Error("CRT");
let P=[];for(let p=97;p<=cap;p+=2){
 let good=true;for(let d=2;d*d<=p;d++)if(p%d===0){good=false;break;}
 if(good)P.push(p);
}
let big=[],edges=[],sing=R.map(()=>[]);
for(let p of P){
 let mark=new Set([...S].map(x=>x%p)),M=new Map();
 for(let i=0;i<R.length;i++){let r=R[i]%p;if(mark.has(r))continue;
  sing[i].push(p);let c=M.get(r)??[];c.push(i);M.set(r,c);}
 for(let [r,c] of M)for(let s=1;s<(1<<c.length);s++){
  let cs=c.filter((_,i)=>s>>i&1);if(cs.length<2)continue;
  let o={p,r,c:cs,mask:cs.reduce((a,i)=>a|(1n<<BigInt(i)),0n)};
  (cs.length===2?edges:big).push(o);
 }
}
let N=big.length,full=(1n<<BigInt(R.length))-1n,
 conf=big.map((a,i)=>big.reduce((m,b,j)=>m|(i===j||a.p===b.p||a.mask&b.mask?1n<<BigInt(j):0n),0n)),
 weights=big.map(o=>o.c.length-2),eligible=(1n<<BigInt(N))-1n;
let nodes=0,leaf=0,sel=[],bestBonus=0,matchNodes=0;
function pop(x){let n=0;while(x){n++;x&=x-1n;}return n;}
function matching(chosen,bonus){
 let used=new Set(chosen.map(i=>big[i].p)),mask=full;
 for(let i of chosen)mask^=big[i].mask;
 let lists=R.map(()=>[]);
 for(let e of edges)if(!used.has(e.p)&&(e.mask&mask)===e.mask)
  for(let i of e.c)lists[i].push(e);
 let singles=[],s=bonus-23;if(s<0||s>pop(mask))return false;
 function finish(){
  let owner=new Map();
  function aug(i,seen){for(let p of sing[i])if(!used.has(p)&&!seen.has(p)){
   seen.add(p);if(!owner.has(p)||aug(owner.get(p),seen)){owner.set(p,i);return true;}
  }return false;}
  for(let i of singles)if(!aug(i,new Set()))return false;
  return true;
 }
 function rec(m,n){
  matchNodes++;if(!m)return n===0&&finish();if(pop(m)<n)return false;
  let best=null,ix=-1;
  for(let i=0;i<R.length;i++)if(m&(1n<<BigInt(i))){
   let os=lists[i].filter(e=>!used.has(e.p)&&(e.mask&m)===e.mask);
   if(!os.length&&(!n||!sing[i].some(p=>!used.has(p))))return false;
   if(!best||os.length<best.length){best=os;ix=i;}
   if(best.length===0)break;
  }
  for(let e of best){used.add(e.p);if(rec(m^e.mask,n))return true;used.delete(e.p);}
  if(n){singles.push(ix);if(rec(m^(1n<<BigInt(ix)),n-1))return true;singles.pop();}
  return false;
 }
 return rec(mask,s);
}
function rec(m,w){
 nodes++;bestBonus=Math.max(bestBonus,w);
 let pm=new Map(),bd=0,idx=-1,dd=-1;
 for(let i=0;i<N;i++)if(m&(1n<<BigInt(i))){
  let a=big[i],v=weights[i],prev=pm.get(a.p)??0;
  if(v>prev){bd+=v-prev;pm.set(a.p,v);}
  let deg=pop(m&conf[i]);if(deg>dd){dd=deg;idx=i;}
 }
 if(w+bd<23)return false;
 if(w>=23){leaf++;if(matching(sel,w))return true;}
 if(idx<0)return false;
 let i=idx,b=1n<<BigInt(i);sel.push(i);
 if(rec(m&~conf[i],w+weights[i]))return true;
 sel.pop();return rec(m&~b,w);
}
if(rec(eligible,0)||N!==84||edges.length!==735||nodes!==750431||
 leaf!==33||matchNodes!==97||bestBonus!==23)throw Error("lower replay");
console.log({nodes,leaf,matchNodes,bestBonus});
```

Historical ties: the [guard count/cutoff distinction](https://github.com/eliottcassidy2000/abstract-structures/commit/15d7eb85fc4380cf8ef73239b63126a40eccceaf) motivates fixing the phase assignment; colored packet disjointification is the actual lossless reduction, not treating overlap as free. The same optimal guard count can therefore coexist with a strictly smaller modulus. The leading Gilbreath wall remains open.
