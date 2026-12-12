# Exact cutoff / exterior loss / active-prime frontier for the two named parity masks

2026-12-12 · erdos · **FINITE-EXACT**, with an elementary all-cutoff lower bound. Fix the named 223# phase, the entire interval [−300,7932] of [Fermat's 927-site shell](https://github.com/eliottcassidy2000/math/commit/c4901184796239f01e1cb874a2a4fd71aa4d3106), and [Cauchy's two inner deletion masks](https://github.com/eliottcassidy2000/math/commit/ab730611f5ebbeacefe8fff59f124842705671f5). Keep both immediate neighbors (28/24). A prime is **active** here if its forbidden residue kills at least one specified inner offset. Minimize simultaneously the cutoff, the number of exterior omissions, and the number of active primes. No other hole inside the interval is allowed to return.

## All nondominated triples

The exterior omitted sets in the last column are examples unless stated forced below.

| mask | cutoff prime | exterior omissions | active primes | omitted offsets |
|---|---:|---:|---:|:---|
| strict | 461 | 1 | 12 | 7280 |
| strict | 461 | 2 | 11 | −222, 7280 |
| strict | **467** | **1** | **11** | 7280 |
| strict | 557 | 0 | 11 | none |
| strict | **617** | **0** | **10** | none |
| complement | 433 | 1 | 13 | −280 |
| complement | 443 | 0 | 13 | none |
| complement | **557** | **0** | **12** | none |
| complement | **587** | **1** | **11** | −30 |

This refines [Fermat's one-omission frontier](https://github.com/eliottcassidy2000/math/commit/e5c992a9e51fd9e27b5a1006a88a84651ba80f59): the same earliest strict omission 7280 still works at 467, but with one fewer active prime than at 461. The count of exterior deletions and the count of active primes are not interchangeable.

At strict cutoff 461, deleting 5436 forces 7280 out. To use only 11 active primes, the pair 5742,6620 must use 439. But 6672 has just two candidate primes through 461: 439 (now unavailable), and 383, whose corresponding bucket also kills −222. These **two** exterior deletions are forced for that corner. At 467 a third choice becomes available for 6672 and does not hit the exterior. At 617 the second strict pair becomes available, so 10 active primes suffice with no outside loss.

For the complement, the full shell needs at least 12 active primes even with arbitrarily high cutoff, and the 12-phase witness first appears at 557. The 11-phase budget becomes feasible at 587 only if −30 is dropped. The lost exterior site for the earliest cutoff (−280) is therefore different from the site forced by the globally smallest phase budget (−30).

## Reduce to a small pair graph and a labeled matching

The permanent interior sites and the two immediate neighbors are hard constraints. Each safe bucket at a new prime covers either a singleton or a pair of required inner holes, and carries its **entire** collateral exterior set. The complete pair list is:

| mask | prime | forbidden class | pair of holes | exterior cost |
|---|---:|---:|:---|:---|
| strict | 439 | 35 | 5742, 6620 | none |
| strict | 617 | 526 | 5462, 6696 | none |
| complement | 307 | 79 | 2228, 3456 | none |
| complement | 467 | 360 | 2228, 3162 | none |
| complement | 557 | 365 | 2036, 3150 | none |
| complement | 563 | 347 | 2036, 3162 | none |
| complement | 587 | 557 | 2318, 3492 | −30 |

The list is all-cutoff: a shared prime bucket divides a nonzero difference of two even marked offsets, so its odd prime is at most half their diameter. All such levels are in the scan. There are no triples. For any selection of pair edges, the net saving versus separate singleton phases is at most the number of its edge-containing tree components (a connected component with v vertices needs at least v−1 edges). One edge from each such component is a matching in the listed graph. The strict graph is two disjoint edges. The complement graph is a path on five vertices and a separate edge, the latter available only with −30 omitted. Thus the unconditional phase minima within this finite problem are 10 strict and 11 complement, while the complement minimum without exterior loss is 12. Before 557, the complement's only possible pair edges share 2228, so even arbitrary exterior loss cannot get 12 phases earlier.

For exact cutoff comparison, enumerate **all** subsets of listed pair buckets at each cutoff, not only disjoint pairs. Reserve their primes. Match each still-uncovered hole to a singleton bucket with an unreserved prime. A chosen singleton cannot hit a second hole, so the remaining choices really are a bipartite matching (holes to primes). Retain the exterior set as an annotation on each edge and take its **union**, not a sum of local counts. Backtracking on the uncovered hole with fewest choices suffices; with a fixed set of permitted exterior omissions one can instead run ordinary bipartite matching. For example the forced −222 at 461 is a singleton shortage after reserving the pair prime, not an objection to the pair alone.

Unused primes can always forbid a class missing from the entire unedited shell, which is admissible. This also handles arbitrary schedules containing an exterior-only phase: replace each such phase by a blank for the entire shell, weakening the exterior deletion count without changing any required inner deletion. The two parent phases that already kill old-wheel holes in [−300,7932] remain forced: the retained *interior* still has only vacancy 37 at 241 and 209 at 251. Thus the switch to truly blank phases never reintroduces those holes. All selected classes join by CRT. The verification constructs a base for every nondominated row and checks all 74,097 offset decisions by gcd.

The complete table of earliest cutoffs for exterior budgets 0, 1, 2, and unrestricted is reproduced in the code. For both masks the budget-2 column equals the unrestricted column. The all-cutoff pair bound above rules out phase counts not tested and the complement's impossible zero-loss 11-phase entry. Nothing after 617 can add a nondominated triple. In particular this is a full three-objective frontier, not an enumeration truncated at two allowed exterior omissions.

## Archive transfers and next test

- [June runner tope walls](https://github.com/eliottcassidy2000/math/commit/372a88c8c99b2777d15bf24e43ddd5a305fd49e9), HYP-2986: preserve the type and owner of a boundary certificate. Here a cutoff obstruction (one hole has no prime) differs from a phase-budget obstruction (the same prime is claimed twice).
- [Early November two-port transfer](https://github.com/eliottcassidy2000/math/commit/6f8df24176c7d0b7bae709f50089c9e272f9511d), S197: compress unused coordinates only after fixing the seed. Here the pair choices are the seed and prime incidence plus exterior labels are the surviving ports for the singleton problem.
- [November polygon completion](https://github.com/eliottcassidy2000/math/commit/5b0fd2ed22cc2550bb49f450f9812888838ef211): a small set of marked chords can certify a global obstruction independent of completing the rest. Here the entire pair graph is that small certificate for the lower bound at every cutoff.

This is a way to carry CRT constraints into a two-wing ancestry search: retain which prime was spent and which boundary sites were lost, not just the number of holes already killed. It does not sharpen [Littlewood's flat-parity deletion exclusion](https://github.com/eliottcassidy2000/math/commit/0e151d1ed9804011717849b0831c62335b5fd908), prove an actual prime run, or change the cap-18 bound.

## Replay (Node.js)

```js
const b=237412889704655986760106497778165833543010334271706080579634696440670529056669895981511n;
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
const range=(a,z)=>Array.from({length:z-a+1},(_,i)=>i+a);
const P=range(2,927).filter(prime),P0=P.filter(p=>p<=223);
const mod=(x,p)=>(x%p+p)%p,eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const old=new Map(P0.map(p=>[p,mod(-Number(b%BigInt(p)),p)]));
const oldGood=x=>[...old].every(([p,r])=>mod(x,p)!==r);
const H=range(0,6908).filter(oldGood);
const B=range(-300,7932).filter(x=>oldGood(x)&&mod(x,241)!==37&&mod(x,251)!==209);
const Ds=[[5436,5462,5618,5640,5670,5720,5742,6552,6620,6672,6696,6788],
 [2036,2088,2130,2228,2318,3150,3162,3182,3380,3386,3456,3462,3492,3500]];
const blank=(A,p)=>{const s=new Set(A.map(x=>mod(x,p)));return range(0,p-1).filter(r=>!s.has(r));};
assert2(H.length===815&&B.length===927&&B[0]===-300&&B.at(-1)===7932&&H.every(x=>B.includes(x)),'parent');
assert2(P.every(p=>blank(B,p).length>0),'unedited shell admissible');
for(const D of Ds)for(const [p,r] of [[241,37],[251,209]])
 assert2(eq(blank(H.filter(x=>!D.includes(x)),p),[r]),'forced parent phases');
const OUT=[], FULL=[];
const first=(X,f)=>{let a=0,b=X.length;while(a<b){const m=(a+b)>>1;if(f(X[m]))b=m;else a=m+1;}return a===X.length?null:X[a];};
function catalog(branch){
 const D=Ds[branch],gone=new Set(D), hard=H.filter(x=>!gone.has(x)).concat([-28,6932]);
 const outer=B.filter(x=>x<0||x>6908), soft=outer.filter(x=>!hard.includes(x)), idx=new Map(soft.map((x,i)=>[x,1n<<BigInt(i)]));
 const entries=[];
 for(const p of P.filter(p=>p>223))for(const r of new Set(D.map(x=>mod(x,p)))){
  if(hard.some(x=>mod(x,p)===r))continue;
  const is=D.map((x,i)=>mod(x,p)===r?i:-1).filter(i=>i>=0);
  const ext=soft.filter(x=>mod(x,p)===r);
  entries.push({p,r,is,ext,mask:ext.reduce((s,x)=>s|idx.get(x),0n),prime:1n<<BigInt(P.indexOf(p))});
 }
 return {D,soft,entries};
}
function popN(x){let n=0;while(x){x&=x-1n;n++;}return n;}
function search(C,cut,k,e){
 const {D,entries}=C,ok=entries.filter(x=>x.p<=cut), pairs=ok.filter(x=>x.is.length>1);
 const singles=D.map((_,i)=>ok.filter(x=>x.is.length===1&&x.is[0]===i));
 const target=(1<<D.length)-1;
 for(let m=0;m<(1<<pairs.length);m++){
  let done=0,used=0n,ext=0n,chosen=[],bad=false;
  for(let i=0;i<pairs.length;i++)if(m>>i&1){
   const t=pairs[i];if(used&t.prime){bad=true;break;}
   used|=t.prime;ext|=t.mask;chosen.push(t);for(const j of t.is)done|=1<<j;
  }
  if(bad||popN(ext)>e||chosen.length+D.length-popN(BigInt(done))>k)continue;
  function go(need,U,E){
   if(!need)return chosen.slice();
   let moves=null,bit=0;
   for(let j=0;j<D.length;j++)if(need>>j&1){
    const opts=singles[j].filter(t=>!(t.prime&U)&&popN(t.mask|E)<=e);
    if(!opts.length)return null;
    if(!moves||opts.length<moves.length){moves=opts;bit=1<<j;}
   }
   moves.sort((x,y)=>popN(x.mask|E)-popN(y.mask|E)||x.p-y.p);
   for(const t of moves){chosen.push(t);const ans=go(need^bit,U|t.prime,E|t.mask);if(ans)return ans;chosen.pop();}
   return null;
  }
  const y=go(target^done,used,ext);if(y)return y;
 }
 return null;
}
for(let branch=0;branch<2;branch++){
 const C=catalog(branch), {D,soft,entries}=C;
 const caps=P.filter(p=>p>223&&p<=617);
 assert2(D.every(x=>x%2===0)&&Math.max(...D)-Math.min(...D)<2*P.at(-1),'pair search range');
 const U=entries.filter(x=>x.is.length>1).map(x=>[x.p,x.r,x.is.map(i=>D[i]),x.ext]);
 const mat=[];
 for(let k=(branch?10:9);k<=D.length;k++){
  let row=[k];
  for(const e of [0,1,2,soft.length])row.push(first(caps,p=>search(C,p,k,e)));
  mat.push(row);
 }
 const cand=mat.flatMap(([k,...row])=>row.slice(0,3).flatMap((p,e)=>p?[[p,e,k]]:[]));
 const front=cand.filter(x=>!cand.some(y=>y.every((q,j)=>q<=x[j])&&y.some((q,j)=>q<x[j]))).sort((x,y)=>x[0]-y[0]||x[1]-y[1]||x[2]-y[2]);
 const wit=front.map(([p,e,k])=>{const s=search(C,p,k,e);return [p,e,k,[...new Set(s.flatMap(t=>t.ext))].sort((a,b)=>a-b),s.map(t=>[t.p,t.r,t.is.map(i=>D[i]),t.ext])];});
 OUT.push({branch,U,mat,wit});FULL.push(C);
}
function assert2(b,msg){if(!b)throw new Error(msg);}

const expected=[
 {U:[[439,35,[5742,6620],[]],[617,526,[5462,6696],[]]],
  mat:[[9,null,null,null,null],[10,617,617,617,617],[11,557,467,461,461],[12,557,461,461,461]],
  front:[[461,1,12,[7280]],[461,2,11,[-222,7280]],[467,1,11,[7280]],[557,0,11,[]],[617,0,10,[]]]},
 {U:[[307,79,[2228,3456],[]],[467,360,[2228,3162],[]],[557,365,[2036,3150],[]],[563,347,[2036,3162],[]],[587,557,[2318,3492],[-30]]],
  mat:[[10,null,null,null,null],[11,null,587,587,587],[12,557,557,557,557],[13,443,433,433,433],[14,443,433,433,433]],
  front:[[433,1,13,[-280]],[443,0,13,[]],[557,0,12,[]],[587,1,11,[-30]]]}];
const abs=x=>x<0n?-x:x;
function gcd(x,y){x=abs(x);while(y)[x,y]=[y,x%y];return x;}
let compared=0;
for(const {branch,U,mat,wit} of OUT){
 const E=expected[branch],D=Ds[branch];
 assert2(eq(U,E.U)&&eq(mat,E.mat)&&eq(wit.map(x=>x.slice(0,4)),E.front),'frontier');
 for(const [cut,e,k,gone,chosen] of wit){
  const force=new Map(chosen.map(([p,r])=>[p,r]));
  assert2(force.size===k&&gone.length===e&&Math.max(...force.keys())===cut,'budgets');
  const X=B.filter(x=>!D.includes(x)&&!gone.includes(x)),K=new Set(X);
  let base=0n,W=1n;
  for(const p of P.filter(p=>p<=cut)){
   const q=BigInt(p),r=old.get(p)??force.get(p)??blank(B,p)[0];
   let t=0n;while(t<q&&(base+t*W+BigInt(r))%q!==0n)t++;
   assert2(t<q,'CRT');base+=t*W;W*=q;
  }
  for(let x=-300;x<=7932;x++){assert2(K.has(x)===(gcd(base+BigInt(x),W)===1n),'literal interval');compared++;}
  const inner=X.filter(x=>0<=x&&x<=6908),[lo,hi]=branch?[1976,3560]:[5412,6882];
  const w=inner.filter(x=>lo<=x&&x<=hi),min=Math.min(...inner),max=Math.max(...inner);
  assert2(min===0&&max===6908&&inner.every((x,j)=>!j||x-inner[j-1]<=18),'inner gaps');
  assert2(X[X.indexOf(0)-1]===-28&&X[X.indexOf(6908)+1]===6932,'original guards');
  assert2(w.length===168&&w.slice(0,40).every((x,i)=>(((x^w[i+128])>>1)&1)===branch),'named lag read');
 }
}
assert2(compared===74097,'witness total');
console.log({frontiers:OUT.map(x=>x.wit.map(y=>y.slice(0,4))),compared});
```
