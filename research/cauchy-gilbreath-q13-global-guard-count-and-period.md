# The q=13 guard needs 24 primes even without a largest-prime cap

Keep the sixteen marked offsets and the one-residue-per-prime rule from [Lagrange's sharp cap of 89](https://github.com/eliottcassidy2000/math/blob/36b5961dc14b57bd5e91604136ff086187d749c7/research/lagrange-gilbreath-q13-guard-exact-largest-prime-89.md). The **global** minimum guard count is also **24**, even if arbitrary primes are allowed. Every size-24 guard must include 2,3,5,7. It follows that Lagrange's 24-prime bank also minimizes the CRT modulus, which is the product of the first 24 primes, 23768741896345550770650537601358310. This prime set is unique at the minimum period; no uniqueness of its residue choices is claimed.

**Finite reduction without a cap.** No prime above the span 304 can cover two holes. Conversely any hole can be covered by a new prime above 304 without covering a mark, since all the offsets are distinct in its residue field. Thus singleton coverage is an unlimited unit-cost fallback. For each of the 16 subsets of {2,3,5,7}, impose exactly the chosen small guards, each of which has a unique useful residue, and omit all others. After removing holes they cover, classify each remaining prime through 304 by its largest allowed class: at least three (head), two (pair tail), or at most one (singleton fallback). Use the capacity sum of the largest available class sizes including fallback singletons to reject a budget before searching. Categories are assigned on the fixed residual universe of the chosen small subset, never by a different start.

In the head, branch on each distinct remaining coverage mask of size at least two or skip the prime. A mask of size at most one can be replaced by a fallback singleton with no increase in count. Recompute the upper capacity on the actual holes for pruning; it deliberately overestimates by ignoring overlaps. After the head, if n holes remain and b guards are affordable, we need n-b disjoint pairs of different prime colors. To see necessity, assign each hole to one guard covering it; any assigned sets of size two are disjoint and have different colors. Sufficiency follows by extending those pairs with fallback singleton primes. Solve that finite rainbow matching by branching on a least-degree active hole: match it along an available edge or leave it to fallback. Bound by half the active vertex count and by the number of available colors. Memoize only failed states.

For 23 guards the full-small-subset case visits 14,845 head and 2,112 tail nodes before failing. With 7 omitted it fails after four head nodes; all other subsets are ruled out by capacity alone. At budget 24 every proper small subset still fails, including the special omissions of 5 and 7 (eight and twelve head nodes). The previous cap-89 witness already supplies optimal count and optimal period. The replay also constructs a distinct size-24 certificate with larger primes, which confirms that minimal *count* does not specify the prime set.

The archive transfers are [July's realizing-subcube flip rank](https://github.com/eliottcassidy2000/math/commit/dfd46d3b51b7af70d5847ddbff7ed47b6af7aec0), where a counting bound does not resolve the marked shape; [the November two-cover replay](https://github.com/eliottcassidy2000/math/commit/b293deecbd3e0b66e3dffdbf0707000ef9b947a1), where optional reads are separate from the selected coverage; and [the five-interior paired-palette test](https://github.com/eliottcassidy2000/math/commit/caa506eb9f7187e0fec06175545651c2e7a8f044), motivating disjoint named ports rather than scalar capacity. The span-sixteen guard atlas warns that minimum count and minimum cap do not always agree; the replay here proves both are attained together for this particular word. The guarded progression still needs Dickson for simultaneous primality of the marks. There is no observed length-13 run or consequence for the prime-2 wall.

```js
const marks=[0,28,58,60,64,96,130,136,144,180,214,220,228,264,298,304];
const prime=p=>p>1&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(i=>p%i);
const primes=Array.from({length:550},(_,p)=>p).filter(prime);
const bs=n=>1n<<BigInt(n);
function certificate(goal,omit=[]){
 const small=[2,3,5,7].filter(p=>!omit.includes(p)), holes=Array.from({length:305},(_,i)=>i).filter(x=>!marks.includes(x)&&small.every(p=>marks.some(m=>m%p===x%p)));
 const sets=primes.filter(p=>p<=304&&!small.includes(p)&&!omit.includes(p)).map(p=>{
  const hit=new Set(marks.map(m=>m%p)),s=new Map;
  for(let i=0;i<holes.length;i++){const r=holes[i]%p;if(!hit.has(r))s.set(r,(s.get(r)||0n)|bs(i));}
  return {p,ls:[...s].map(([r,mask])=>({r,mask})),mx:0};
 });
 const pc=x=>{let z=0;for(;x;x&=x-1n)z++;return z};
 for(const o of sets)o.mx=Math.max(0,...o.ls.map(z=>pc(z.mask)));
 const H=sets.filter(x=>x.mx>2),P=sets.filter(x=>x.mx===2),mask0=bs(holes.length)-1n;
 if([...sets.map(o=>o.mx),...Array(goal).fill(1)].sort((a,b)=>b-a).slice(0,goal-small.length).reduce((a,b)=>a+b,0)<holes.length)
  return {goal,omit,head:0,tail:0,answer:null};

 const pairsets=P.map((o,i)=>o.ls.filter(z=>pc(z.mask)===2).map(z=>({...z,p:o.p,color:bs(i)})));
 const edges=holes.map((_,i)=>pairsets.flat().filter(z=>z.mask&bs(i)));
 const ph=Array.from({length:H.length+1},()=>new Map),tp=new Map;
 let hd=0,tt=0;
 function fold(U,F,k){
  tt++;
  if(k<=0)return [];
  if(pc(U)<2*k)return null;
  const key=U.toString(36)+":"+F.toString(36);if((tp.get(key)||0)>=k)return null;
  let best=null,bits=0n, colors=0n,eligible=0;
  for(let w=U;w;w&=w-1n){const bit=w&-w;const i=bit.toString(2).length-1;
   const c=edges[i].filter(e=>(e.color&F)&&(e.mask&U)===e.mask);
   if(c.length){eligible++;bits|=bit;for(const e of c)colors|=e.color;if(!best||c.length<best[1].length)best=[bit,c];}
  }
  if(eligible<2*k||pc(colors)<k){tp.set(key,k);return null;}
  for(const e of best[1]){const g=fold(bits^e.mask,colors^e.color,k-1);if(g)return [[e.p,e.r,e.mask],...g]}
  const g=fold(bits^best[0],colors,k);if(g)return g;
  tp.set(key,k);return null;
 }
 function visit(i,U,b){
  hd++;
  let n=pc(U);
  if(n<=b)return [];
  if(b<=0)return null;
  const old=ph[i].get(U)||0;if(old>=b)return null;
  let caps=H.slice(i).map(o=>Math.max(0,...o.ls.map(z=>pc(z.mask&U))));
  let pairs=0;for(const p of pairsets)if(p.some(z=>(z.mask&U)===z.mask))pairs++;
  caps.push(...Array(pairs).fill(2),...Array(b).fill(1));
  if(caps.sort((a,b)=>b-a).slice(0,b).reduce((a,b)=>a+b,0)<n){ph[i].set(U,b);return null;}
  if(i===H.length){
   const x=fold(U,bs(P.length)-1n,n-b);if(!x){ph[i].set(U,b);return null;}return x;
  }
  const o=H[i],cand=o.ls.map(z=>({...z,mask:z.mask&U})).filter(z=>pc(z.mask)>1).sort((a,b)=>pc(b.mask)-pc(a.mask));
  const seen=new Set;
  for(const z of cand){if(seen.has(z.mask))continue;seen.add(z.mask);
   const x=visit(i+1,U^z.mask,b-1);if(x)return [[o.p,z.r,z.mask],...x];}
  const x=visit(i+1,U,b);if(x)return x;
  ph[i].set(U,b);return null;
 }
 const win=visit(0,mask0,goal-small.length);
 if(!win)return {goal,omit,head:hd,tail:tt,answer:null};
 const answer=small.map(p=>[p,Array.from({length:p},(_,r)=>r).find(r=>marks.every(m=>m%p!==r))]);
 let U=mask0;
 for(const [p,r,H] of win){answer.push([p,r]);U&=~H;}
 for(let j=0;U;j++){const bit=U&-U,i=bit.toString(2).length-1;const p=primes.filter(p=>p>304)[j];answer.push([p,holes[i]%p]);U^=bit;}
 if(new Set(answer.map(t=>t[0])).size!==answer.length||answer.length>goal)throw Error("cost");
 for(let x=0;x<=304;x++)if(marks.includes(x)===answer.some(([p,r])=>x%p===r))throw Error("cover");
 return {goal,omit,head:hd,tail:tt,answer};
}
const all=Array.from({length:16},(_,n)=>[2,3,5,7].filter((_,i)=>(n>>i)&1));
const lower=all.map(x=>certificate(23,x));const upper=all.map(x=>certificate(24,x));
if(lower.some(x=>x.answer)||!upper[0].answer||upper.slice(1).some(x=>x.answer))throw Error("guard minimum or forced small prime");
console.log({lower,upper});
```
