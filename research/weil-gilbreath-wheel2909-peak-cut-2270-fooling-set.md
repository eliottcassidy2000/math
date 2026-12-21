# 2,270 states are necessary at the width-2,359 wheel seam

Extend [Gauss's 2,215 lower bound](https://github.com/eliottcassidy2000/math/blob/7d20552ce810f111aed4adcae6f3c2de9388c691/research/gauss-gilbreath-peak-cut-state-addressed-fooling-set.md) on the exact same 2,909 wheel window [967754,968226]. At row 19 and after 437 letters, every exact seam needs at least **2,270** states, **96.2%** of the explicit upper bound 2,359. This is a fooling-set lower bound for all fresh-state replacements, not a chromatic estimate on old-state merges or a new wheel cutoff.

There are only 16 suffix letters. Enumerate all suffix words exactly in reverse, keeping their *full* cut-state support masks. For each anchor state i, discard support B only if there is a smaller support B' containing i. Such a replacement keeps the pair accepted through i and cannot create a forbidden cross-splice. The same dominance applies to prefix masks, though here prefixes are sampled, not exhausted. This is the [anchor-preserving antichain distinction](https://github.com/eliottcassidy2000/math/blob/e944441544de103a928aaa1a2eb7ee2f921a6684/research/nemenyi-gilbreath-anchored-antichain-language-splits.md) applied to optimizing the lower-bound witness rather than detecting a rectangle. Global antichain pruning is not valid: it can remove the support needed by a particular named state.

There are 2,774 distinct suffix words and 2,377 retained (anchor, suffix support) records. Five prefix trials per state leave 2,523 prefix records. Their compatible same-anchor combinations number 2,541; 1,861 of those pairs are singleton on both shores. The successful greedy bank has 2,270 pairs. Inclusion is checked by mask intersection and exclusion by checking the two cross-splices: at least one must be absent. Each pair of bank words must therefore use different states in *any* exact gluing graph. Greedy selection and prefix sampling find a certificate but do not certify maximality.

## Replay after construction of the row-19 graph

Use the [2,909 setup](https://github.com/eliottcassidy2000/math/blob/88e8713d75e6bdc35cc52cc457f699cb9d5130c3/research/gilbreath-two-anchor-wheel-2909-narrower-windows.md), with structural quotients repeated to stability (reduce mode 2). Construct the graph on the indicated two forced ranks, apply 19 exact folds, and structurally reduce after each. Here G is the resulting graph and H its reverse, with each transition list ordered as in the structural suffix quotient (numeric sort of label, then successor, and first occurrence for a new class). If a different reduction convention changes the random sample, the exact certificate check still applies to any selected bank.

```js
const K=437,F=G.length-1,W=G[K].length,H=reverse(G);
if(W!==2359||F-K!==16)throw Error("wrong cut");
const bit=Array.from({length:W},(_,i)=>1n<<BigInt(i));
let part=new Map([["",[0]]]);
for(let i=0;i<F-K;i++){
 let nxt=new Map;
 for(let [w,S] of part){
  let by=new Map;
  for(let j of S)for(let [a,b] of H[i][j]){
   if(!by.has(a))by.set(a,new Set);by.get(a).add(b);
  }
  for(let [a,v] of by)nxt.set(w+String.fromCharCode(a+1),[...v]);
 }
 part=nxt;
}
const pre=Array.from({length:W},()=>[]),suf=Array.from({length:W},()=>[]);
function insert(S,m,w){
 if(S.some(t=>(t.m&m)===t.m))return;
 for(let i=S.length-1;i>=0;i--)if((S[i].m&m)===m)S.splice(i,1);
 S.push({m,w});
}
for(let [w,S] of part){
 const m=S.reduce((s,j)=>s|bit[j],0n);
 for(let j of S)insert(suf[j],m,w);
}
function read(w){
 let S=[0];
 for(let i=0;i<w.length;i++){
  let a=w.charCodeAt(i)-1,T=new Set;
  for(let j of S)for(let [x,y] of G[i][j])if(x===a)T.add(y);
  S=[...T];
 }
 return S.reduce((s,j)=>s|bit[j],0n);
}
let seed=141014;
function rnd(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%n;}
for(let trial=0;trial<5;trial++)for(let j=0;j<W;j++){
 let b=j,z=[];
 for(let i=F-K;i<F;i++){
  let u=H[i][b],q=u[rnd(u.length)];z.push(q[0]+1);b=q[1];
 }
 let w=String.fromCharCode(...z.reverse());insert(pre[j],read(w),w);
}
function pop(x){let n=0;for(;x;x&=x-1n)n++;return n;}
let all=[];
for(let i=0;i<W;i++)for(let a of pre[i])for(let b of suf[i])
 all.push({a,b,wt:pop(a.m)+pop(b.m)});
let best=[];
for(let t=0;t<15;t++){
 let win=[],pool=all.map(o=>({o,score:o.wt+(t?2*rnd(3000)/3000:0)}))
                    .sort((a,b)=>a.score-b.score);
 for(let {o} of pool)if(win.every(p=>!(o.a.m&p.b.m)||!(p.a.m&o.b.m)))win.push(o);
 if(win.length>best.length)best=win;
}
for(let [j,x] of best.entries()){
 if(!(x.a.m&x.b.m))throw Error("unaccepted");
 for(let i=0;i<j;i++)if((x.a.m&best[i].b.m)&&(best[i].a.m&x.b.m))
  throw Error("cross-splice");
}
console.log({suffixes:part.size,candidates:all.length,lower:best.length});
```

The [copied seam lower bound](https://github.com/eliottcassidy2000/math/blob/dc3e849d94cb8972e0067191180ccd946aef8d82/research/euclid-gilbreath-dyadic-copy-seam-width-with-fixed-wheel-marks.md) has an exact diagonal relation; here only incompatibility of secondary splices is required. The [exact weighted missing-pair check](https://github.com/eliottcassidy2000/math/blob/e3942848b789a48a441ff4966f7efb7ca8d214f2/research/weil-gilbreath-multi-vertex-wheel-language-split-count.md) is the opposite use of the same support product. The [Dedekind merge gap](https://github.com/eliottcassidy2000/math/blob/62a46e91a5e3a01fbc174d09bdfb990670869c0b/research/weil-language-cut-dedekind-gap-merge-versus-fresh-states.md) cannot explain away this witness because the lower bound applies even to a fresh graph. To compress the fixed peak substantially, the remaining route is to change the surrounding window or supply more arithmetic data.
