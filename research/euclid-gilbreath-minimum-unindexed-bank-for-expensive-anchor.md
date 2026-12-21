# Exactly eleven unindexed primes exclude the expensive 2,909-wheel assignment

[Gauss's bank](https://github.com/eliottcassidy2000/math/blob/d79ee6652f6f4d2bc2f1a3a30c9718a83372b9e2/research/gauss-gilbreath-peak-unindexed-prime-bank-width61.md) is globally minimum for excluding the particular costly assignment p[968185]=14957573, not merely minimal within its own listed primes. There are exactly 24 optimal banks (ignoring irrelevant primes outside the forced range). All 24 give peak reduced width 61 at row 33 in the full [967754,968226] window; 23 coalesce at row 80 and one at row 90. This does not prove that every bank of width 61 must exclude the assignment or that 11 is the minimum for any stated width target.

## Localizing the optimization and obtaining the lower bound

The verified indexed ranks 968183 and 968209 are forced at 14957519 and 14958133, respectively. Thus the [forced-collar locality](https://github.com/eliottcassidy2000/math/blob/b01dd459da8de18ef17e82ffed53149f03e0224f/research/euclid-gilbreath-peak-entropy-blindness-and-forced-collar.md) has an even simpler raw analogue here: splicing at these two ranks decouples every true prime outside them. Any outside witnesses can be satisfied by using the actual tape outside the named interval. There are just 25 genuine interior primes. Every strictly increasing completion of the interior in the pinned wrong branch omits a subset of this list. A bank excludes the branch exactly when it meets all these missing sets.

The exact enumeration gives 22,608 completions, 15,544 distinct omission masks and 146 inclusion-minimal missing sets. Five are singletons, forcing individually
```
14957633 14957653 14957681 14957729 14957737
```
Consequently the same branch cannot be excluded with one erased named witness even if every available genuine prime is initially supplied: deleting any one of these five permits a path which omitted only that prime.

The other 141 minimal sets involve 19 labels. No choice of at most five of these hits all 141 (16,664 choices checked). Of the 27,132 six-label choices, 24 hit all. This proves the optimal 5+6 budget. The pinned prime itself cannot help since the branch already contains it. Every optimal bank was separately evaluated by the original wheel fold NFA with the unindexed no-skipping predicate.

## Exact minimal-set and cover replay

Use setup and halfGaps from the [Hadamard replay](https://github.com/eliottcassidy2000/math/blob/3b3f2f5fc40b201880cd3b6eaffc4b6265edbebc/research/hadamard-gilbreath-peak-width-one-indexed-anchor.js), then run:

```js
const z=setup(2909,halfGaps()), L=968183, H=968209, R=968185;
if(z.E[L]!==z.L[L] || z.E[H]!==z.L[H]) throw Error("forced");
const W=Array.from(z.pr.slice(L+1,H)), idx=new Map(W.map((v,i)=>[v,i]));
let prev=new Map([[z.pr[L],new Map([[0,1]])]]);
for(let i=L+1;i<=H;i++){
 const V=z.C.slice(z.E[i],z.L[i]+1)
   .filter(p=>!((p^z.pr[i])&2) && (i!==R || p===14957573));
 const next=new Map();
 for(const x of V){
  const bins=new Map(),u=idx.has(x)?1<<idx.get(x):0;
  for(const [y,M] of prev)if(y<x)for(const [w,n] of M){
   const p=w|u; bins.set(p,(bins.get(p)||0)+n);
  }
  next.set(x,bins);
 }
 prev=next;
}
const P=prev.get(z.pr[H]), all=(1<<W.length)-1;
const pc=x=>x.toString(2).replaceAll("0","").length;
const raw=[...P.keys()].map(x=>all^x).sort((a,b)=>pc(a)-pc(b));
const E=[];for(const x of raw)if(!E.some(y=>(x&y)===y))E.push(x);
const F=E.filter(x=>pc(x)===1).reduce((a,b)=>a|b,0), A=E.filter(x=>!(x&F));
const V=W.map((_,i)=>1<<i).filter(x=>A.some(y=>x&y)), sol=[];
function find(i,n,s){
 if(!n){if(A.every(x=>x&s))sol.push(W.filter((_,j)=>(s|F)>>j&1));return;}
 for(let j=i;j<=V.length-n;j++)find(j+1,n-1,s|V[j]);
}
for(let k=0;k<=6&&!sol.length;k++)find(0,k,0);
if(P.size!==15544 || E.length!==146 || pc(F)!==5 || sol.length!==24 ||
 sol.some(x=>x.length!==11) || [...P.values()].reduce((a,b)=>a+b,0)!==22608)
 throw Error("enumeration");
console.log(sol);
```

For a full-width replay, use each returned bank instead of W in Gauss's linked witness verifier, whose fold and trim operate on the full original window. This is a finite relaxed-wheel certificate, not a statement about the infinite prime wall.
