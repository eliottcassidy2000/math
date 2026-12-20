# Odd half-gap runs: unconditional ceiling 28 under cap five or six

Consider consecutive odd primes with half-gaps at most five. A raw run of odd half-gaps uses only gaps **2,6,10**, so the same claim holds under half-gap cap six. The maximum possible length is at most **28**, unconditionally. The bound is sharp for admissible marked shapes, and conditionally sharp for actual consecutive primes under Dickson. In contrast, an exact segmented scan of actual primes gives maximum **14** for starts at most a billion: the unique first site of a fourteen-gap run is **4201**, with last site 4289.

These are **raw parity** runs at a fixed half-gap cap, not positive third-row divisibility runs (compare [the cap-four to cap-nine third-row staircase](https://github.com/eliottcassidy2000/math/blob/8942d70b078a0381825ac559962b94e9afa5c7aa/research/littlewood-gilbreath-cap-four-through-nine-sharp-prime-run-staircase.md)). Modulo two, absolute differences are XOR; consequently any such length-L raw odd run gives an all-even block of length L−d in every half-gap difference row at depth 1≤d<L. This does not follow from, or prove, an unbounded gap cap.

## Exact wheel proof

Use the wheel W=1155=3·5·7·11 in half-offset coordinates. A state is the residue of the current prime divided by 2 (using the inverse of 2 modulo W), and each permitted arc adds 1, 3, or 5 while preserving a unit residue. For any start above 17, every marked prime must survive this wheel and avoid all-zero translations at 13 and 17.

At length 29 the wheel permits **1,024** word/phase pairs and **960** distinct words. Exactly **720** of those words hit every residue mod 13, and all remaining **240** hit every residue mod 17. Hence no phase at any actual start above 17 can support length 29. Starts at or below 17 are trivially covered by direct trial division of the interval through 307: a length-29 candidate would have span at most 290. This is an all-height obstruction, not a finite sieve cutoff.

At length 28 there are 2,048 word/phase pairs and 1,920 distinct words. Exactly **352** of these are fully admissible, checking every prime through the number of marks (29). The shortest admissible span is **168**, e.g. half-gap word `3331353315135153331335315153`. This can also be verified directly by counting the missing classes of its 29 offsets at each small prime.

For conditional adjacency, take any admissible shape, give each skipped even offset its own prime larger than the entire span, and impose by CRT that the skipped value be divisible by that prime. No marked value is hit by any of these guards. At unassigned primes the affine progression is invertible and the original offset set admissible. Dickson for these marked affine forms gives infinitely many prime hits that are automatically consecutive. This is the familiar composite-guard move from [Banks–Freiberg–Turnage-Butterbaugh](https://arxiv.org/abs/1311.7003), not an invocation of their unconditional subselection theorem as if it proved the entire prescribed pattern.

## Exact catalog and actual-prime replay

```js
function catalogH5(L,W=1155){
 const P=[3,5,7,11,13,17,19,23,29,31], U=Uint8Array.from({length:W},(_,x)=>P.every(q=>W%q||x%q)?1:0);
 const succ=Array.from({length:W},(_,x)=>[1,3,5].flatMap(g=>U[(x+g)%W]?[[g,(x+g)%W]]:[]));
 const M=new Map();let paths=0;
 function go(x,T,k,s){
    if(!k){paths++;if(!M.has(T))M.set(T,[]);M.get(T).push(s);return;}
    for(const [g,y] of succ[x])go(y,T+g,k-1,s);
 }
 for(let a=0;a<W;a++)if(U[a])go(a,"",L,a);
 const good=[],fail={};
 for(const [w,R] of M){let Z=[0];for(const c of w)Z.push(Z.at(-1)+2*+c);
   let h=P.find(p=>new Set(Z.map(z=>z%p)).size===p); if(!h)good.push([w,R,Z]);else fail[h]=(fail[h]||0)+1;}
 return {L,paths,fail,words:M.size,admissible:good.length,good};
}
const a=catalogH5(29),b=catalogH5(28);
if(a.paths!==1024||a.words!==960||a.admissible||
   a.fail[13]!==720||a.fail[17]!==240||
   b.paths!==2048||b.words!==1920||b.admissible!==352||
   Math.min(...b.good.map(x=>x[2].at(-1)))!==168)throw Error("wheel ledger");

function scan(N){
 const B=1<<20,P=[];for(let p=3;p*p<=N+512;p+=2)if(P.every(q=>q*q>p||p%q))P.push(p);
 const X=new Uint8Array(B);let old=0,run=0,start=0,best=0,W=[],hits=[],hist=Array(40).fill(0),argmin=[];
 function close(){if(run)hist[run]++;}
 for(let lo=3;lo<=N+512;lo+=2*B){
  const k=Math.min(B,Math.floor((N+512-lo)/2)+1);X.fill(0,0,k);
  for(const p of P){if(p*p>lo+2*k-2)break;let m=Math.max(p*p,Math.ceil(lo/p)*p);if(!(m&1))m+=p;for(let z=(m-lo)/2;z<k;z+=p)X[z]=1;}
  for(let j=0;j<k;j++)if(!X[j]){
   const q=lo+2*j,g=q-old;
   if(g===2||g===6||g===10){
    if(!run){start=old;W=[old];}
    if(start<=N){run++;W.push(q);if(run>best){best=run;hits=[];hits.push([start,W.slice()]);}else if(run===best)hits.push([start,W.slice()]);}
   }else {close();run=0;}
   old=q;
  }
 }
 close();return {N,best,hits,hist};
}
const s=scan(1000000000);
if(s.best!==14||s.hits.length!==1||s.hits[0][0]!==4201||
   s.hits[0][1].at(-1)!==4289||s.hist[12]!==1)throw Error("prime ledger");
console.log({best:s.best,hits:s.hits,hist:s.hist});
```
