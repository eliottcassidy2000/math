# Euler's five-symbol span lower bound holds on actual primes

Euler's [cap-14 span-graph theorem](./gilbreath-five-span-tags-exact-first-hit-without-fresh-reads.md) proved five symbols suffice with no fresh reads at widths at least five, and found a wheel clique on {4,6,7,8,9}. **Every edge of that same clique is realized by genuine consecutive-prime windows.** The five-symbol lower bound is therefore unconditional for actual translated cones as well. Here the tag depends only on the compressed span S=Σ floor(half-gap/2), and the other trusted reads are the top parity and full direction log. The cap is ordinary gap at most 14, with at most two gaps above 8.

Each row below lists its two starts and the corresponding half-gap words. The starts need not have the same residual prime location, since that location is not part of the trusted transcript.
```
6,9  1871 12497  1,2,1,5,6 | 3,4,3,5,6
6,8  20873 26393  3,4,5,1,2 | 3,4,5,3,4
7,9  10303 42709  5,4,5,1,2 | 5,4,5,3,4
4,8  65707 578563  3,2,1,5,1 | 5,4,3,5,3
6,7  13903 15073  2,3,4,5,1 | 2,3,4,5,3
8,9  34721 424121  4,5,4,5,1 | 4,5,4,5,3
4,6  1597 10313  2,3,1,2,3 | 4,5,1,2,3
4,7  90001 10303  3,2,3,1,2 | 5,4,5,1,2
7,8  86837 6977  3,4,3,2,4 | 3,4,3,2,6
4,9  1277 1174463  1,2,3,1,3,2 | 3,4,5,1,5,4
```
The code below certifies every required prime and every composite interloper by trial division, and checks the common trusted transcript and differing first-hot label. The last row requiring any start above a million is the 4,9 edge at start 1,174,463.

## Exact wheel tradeoff when fresh bits are allowed

Also in width at least five, suppose the mixed-fault distance demand is D=2t+e+1 and at most **D distinct fresh second-bit cells** may be read, selected after the trusted transcript and fixed before their answers. The exact minimum number of trusted span symbols on the wheel is:
```
distance D     1–6   7–8   9–12   13 and above
span symbols    2     3      4          5
```
The no-fresh case separately takes five symbols. The table is a wheel theorem, not a matching actual-prime lower bound in every noisy regime.

The reason the graph-coloring test becomes a **hypergraph** test is the tight budget D. With just D reads, each unlike-label pair in a surviving fiber must differ in **every** selected cell, so their separating supports must have common intersection of size at least D. For each original trusted parity/sign fiber, enumerate its subsets whose common unlike-label support is smaller than D; the set of compressed spans in that subset cannot be monochromatic. Conversely these are all the obstructions. This genuinely adds constraints beyond individual pairs; already at D=1 the minimal obstruction is a three-span set, not a pair. Exact backtracking is tiny. Existence at the highest D in a range and nonexistence at the lowest D suffice by monotonicity. For all D≥13 the no-fresh five-color tag is already sufficient.

## Replay

Supply the published `audit(C,N,K)` routine from Euler's note, which puts all unfiltered collisions in `pinned`. The wheel replay needs the following functions; width-16 extinction in that routine makes it exhaustive.
```js
const key=w=>{let a=w,t=w.map(x=>x%2).join("")+"/";while(a.length>1){a=a.slice(1).map((x,i)=>x-a[i]);t+=a.map(x=>1+Math.sign(x)).join("");a=a.map(Math.abs);}return t;};
const S=w=>w.reduce((a,x)=>a+(x>>1),0);
const bits=w=>{let a=w,out=[];while(a.length){out.push(...a.map(x=>(x>>1)&1));a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));}return out;};
const dist=(u,v)=>bits(u).reduce((s,x,i)=>s+(x^bits(v)[i]),0);
function build(c=7,target="hot",limit=6,nmin=4,cmod=0){
 let groups=new Map();
 for(const [n,u,v,h,j] of audit(c,17).pinned)if(n>=nmin){
  const k=key(u);
  if(!groups.has(k))groups.set(k,new Map());
  for(const [w,f]of [[u,h],[v,j]])groups.get(k).set(w.join(","),[S(w),target==="hot"?f:w.join(","),bits(w),w]);
 }
 let cons=new Map(),physical=new Map();
 for(const group of groups.values()){
  const ss=[...group.values()];
  for(let mask=1;mask<2**ss.length;mask++){
   let a=ss.filter((_,i)=>mask>>i&1),common=null;
   for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)if(a[i][1]!==a[j][1]){
    const B=a[i][2].map((x,k)=>x^a[j][2][k]);
    common=common?common.map((x,k)=>x&B[k]):B;
   }
   if(common&&common.reduce((r,v)=>r+v,0)<limit){
    const s=[...new Set(a.map(x=>x[0]))].sort((x,y)=>x-y);
    let k=s.join(",");
    if(!cons.has(k)){cons.set(k,s);physical.set(k,a.map(x=>[x[0],x[1],x[3]]));}
   }
  }
 }
 const all=[...cons.values()].sort((a,b)=>a.length-b.length),min=[];
 for(const x of all)if(!min.some(y=>y.every(z=>x.includes(z))))min.push(x);
 return [min,physical,groups];
}
function coloring(C,k){
 let X=[...new Set(C.flat())].sort((a,b)=>C.filter(x=>x.includes(b)).length-C.filter(x=>x.includes(a)).length),a={};
 const rec=i=>{if(i===X.length)return {...a};for(let j=0;j<k;j++){a[X[i]]=j;if(C.every(y=>!y.every(z=>a[z]===j))){let v=rec(i+1);if(v)return v}}delete a[X[i]];return null};
 return rec(0);
}
const expected=[[1,2],[6,2],[7,3],[8,3],[9,4],[12,4],[13,5]];
for(const [d,k] of expected){
  const [C]=build(7,"hot",d,5);
  if(!coloring(C,k)||coloring(C,k-1))throw [d,k];
}
const P=n=>n>=2&&Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).every(d=>n%d!==0);
function verifyPrimeWord(start,w){
 let p=start, mark=new Set([p]);for(const a of w){p+=2*a;mark.add(p);}
 for(let n=start;n<=p;n++)if(P(n)!==mark.has(n))throw [start,w,n];
}
function hot(w){
 let a=w,d=0;while(a.length>1){a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));d++;if(a[0]>1)return d;}
 return 0;
}
for(const [edge,a,b,u,v] of [["6,9",1871,12497,[1,2,1,5,6],[3,4,3,5,6]],["6,8",20873,26393,[3,4,5,1,2],[3,4,5,3,4]],["7,9",10303,42709,[5,4,5,1,2],[5,4,5,3,4]],["4,8",65707,578563,[3,2,1,5,1],[5,4,3,5,3]],["6,7",13903,15073,[2,3,4,5,1],[2,3,4,5,3]],["8,9",34721,424121,[4,5,4,5,1],[4,5,4,5,3]],["4,6",1597,10313,[2,3,1,2,3],[4,5,1,2,3]],["4,7",90001,10303,[3,2,3,1,2],[5,4,5,1,2]],["7,8",86837,6977,[3,4,3,2,4],[3,4,3,2,6]],["4,9",1277,1174463,[1,2,3,1,3,2],[3,4,5,1,5,4]]]){
 verifyPrimeWord(a,u);verifyPrimeWord(b,v);
 if(key(u)!==key(v)||hot(u)===hot(v)||[S(u),S(v)].sort((x,y)=>x-y).join(",")!==edge)throw edge;
}
```

## Archive connections

- [Pentagon clique-sum selectors](../05-knowledge/results/hadamard_erdos151_pentagon_clique_sum_selector_20261212.md) distinguish pair incidences and monochromatic triangles. Here the monochromatic-subset obstruction likewise depends on the whole fiber when only D cells are available.
- [Span 282 finite exclusion](./gilbreath-fivegram-span-282-actual-prime-exclusion-and-cross-hole-frontier.md) distinguishes a wheel witness from a true prime word. The explicit clique closes that distinction for the zero-fresh lower bound here.
- [Two Mazur shadow sectors](../05-knowledge/results/mazur_two_sectors_e7_genus2_20261130/README.md) use the graph among named lifts rather than only its image. In this audit the group of words lying over one trusted transcript is exactly where the higher-order support conditions live.

This is a translated gap-cone audit, not a claim about the global prime-2 wall.
