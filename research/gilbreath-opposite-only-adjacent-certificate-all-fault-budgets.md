# Gilbreath parity: exact fault budgets for selected adjacent disagreements

The [tight distance-two classification](https://github.com/eliottcassidy2000/abstract-structures/blob/0ddb31ede1b07d106f705583527078af4f05b8c4/concepts/exact-vs-noisy-traces/gilbreath-known-reserve-distance-two-graph-classification.md) allows arbitrary named within-lane XORs. Its [short shifted-tape precursor](https://github.com/eliottcassidy2000/abstract-structures/blob/5f79a26e7fb1d6f0bff1e883a93bf8d846df058c/abstract-concepts/gilbreath-tail-reserve-short-xor-certificates.md) uses positive comparisons along a path. Here each submitted comparison must be both physically adjacent within its lane and unequal on the known tape. No comparison is repeated. The verifier uses the named XOR answers; their selection is not treated as independent trusted evidence of the answer.

Let each maximal alternating run have n vertices (include singleton runs), and let M=Σ floor(n/2), H=Σ floor((n−1)/2). Certify reserve at least k≥1, with t arbitrary wrong reports and e known erasures; write f=2t+e. The exact optimum is:

* **k+f** if M≥k+f.
* Otherwise let x=M−k+1. It is **2k+f−1** if x>0, 2x≥f+1, and H≥k+f−x.
* Otherwise impossible.

The second branch includes the sharp 2k path budget at f=1, but specifies whether the fixed physical order actually permits it.

## Proof by parity of the component length

A selected bank is a disjoint union of alternating paths and isolated vertices. Write B for its clean component-minority sum, and C for the number of selected paths having even vertex count. The bank costs exactly 2B−C edges. To lower the reserve by x=B−k+1, erase a cut of size at least 2x−min(x,C), and this bound is attained. Indeed, in a path on n vertices, removing r edges leaves r+1 alternating pieces. Flipping components freely attains their summed minorities, whose loss equals one half the increase in the number of odd pieces. At most r+1 pieces can be odd, with parity matching n, and the maximum is attained by cutting off r singletons. Thus even paths yield one loss at price one and further losses at price two; odd paths price every loss at two. Any such lower-reserve completion differs on at most the erased edges. Conversely the actual mismatch cut yields the same bound via that component argument. A true codeword and any below-threshold codeword have disjoint report balls exactly when their distance exceeds f.

For a prescribed B≤M the feasible C are exactly max(0,B−H)≤C≤B. On one run, a positive reserve with zero even components needs 2B+1 vertices; with at least one even component, all its reserve can be packed into even components using only 2B vertices. In particular pick the first H reserves across runs at zero even components. For additional reserve use a full even-length run, replacing the former odd choice there by an even choice and buying one extra reserve. Every larger C is attainable by splitting off two vertices from a positive path with at least three vertices and retaining the rest. Hence the interval claimed for C.

If there are k+f disjoint unequal pairs, choose them. It is never possible to use fewer than k+f edges, since k−1 truthful reports alone are compatible with a below-threshold tape and leaving at most f other coordinates cannot separate its report ball. Otherwise x≤f on every possible certificate. The distance constraint then forces C≤2x−f−1. Thus feasibility for a given x is exactly 2x≥f+1 and H≥k+f−x; if feasible one can choose C=2x−f−1 for cost 2k+f−1. Both conditions increase in ease as x grows, so use the maximum M−k+1.

## Exact finite prime widths

Use the same 16 erased prime phases, tail convention, and running half-gap-minus-one threshold as in the [full adjacent comparison scan](https://github.com/eliottcassidy2000/math/blob/9389e7ca5f0ceff0812cfb58aaade02cae5fb9d3/research/gilbreath-two-wrong-adjacent-reports-sharp-342-cut.md). Through 30,000,000, considering endpoints with sufficient depth, the least uniform widths for f=0 through 8 are **404, 408, 414, 418, 421, 425, 426, 429, 431**. The preceding width fails at exactly one endpoint in each case: 26,548,787 at f=0, and **21,109,091** for every f=1,…,8. Every first successful width already works in the cheap branch for every endpoint, so its worst-case named transmission budget is **104+f**. A common finite test near the old witnesses alone would miss the new worst prime.

This is a locality/width tradeoff. With arbitrary named within-lane pairs, [one erasure at width 324 needs 105 reads](https://github.com/eliottcassidy2000/math/blob/4b9fea570c9598662006de9ecb44a82091346f64/research/gilbreath-one-erased-named-comparison-sharp-width-budget.md); insisting on adjacent disagreements alone needs width **408** for that same cost. The earlier complete adjacent-bank result may read equal pairs too and is a different column of the tradeoff.

For a concrete middle case, allow either answer on adjacent comparisons, choose the bank after seeing the tape, and tolerate one erased named read. At prime 26,312,717 width 330 is impossible even with the full bank; width 331 has exact optimum **141**. At width 336 this falls to **131**. The exact optimization for this middle case partitions each lane into intervals, one for each queried connected component. For each interval keep its clean reserve and its worst one-cut loss. For each ceiling ℓ on the latter, minimize total edges in partitions with all intervals obeying the ceiling and clean sum at least k+ℓ, then take the least over ℓ. This is ordinary prefix dynamic programming, not a heuristic interval selection. Width and reports address a known parity tape, not discovery, actual consecutive-prime supply, integer carry heights or the leading Gilbreath conjecture.

## Exact replay

The native scan prints f, first feasible width, failure count and last witness at the preceding width, expensive certificates and maximum cost at the first feasible width, the first all-cheap width, failure count and last witness and expensive count at its preceding width, and worst cost at that all-cheap width.

```cpp
#include <bits/stdc++.h>
using namespace std;
int opt(int M,int H,int k,int f){
 if(M>=k+f)return k+f;
 int x=M-k+1;
 if(x<=0 || 2*x<f+1 || H<k+f-x)return 0;
 return 2*k+f-1;
}
int main(){
 constexpr int X=30000000,Q=520,F=9;
 vector<int> p; vector<unsigned char> bad(X+1),w;
 for(int j=3;j<=X;j+=2)if(!bad[j]){
   p.push_back(j); w.push_back((j>>1)&1);
   if(1LL*j*j<=X)for(int n=j*j;n<=X;n+=2*j)bad[n]=1;
 }
 for(int b=1;b<(int)w.size();b*=2)for(int i=0;i<(int)w.size();i++)if(i&b)w[i]^=w[i^b];
 struct Stat{int fails=0,last=0,late=0,cost=0;};
 Stat stat[Q+1][F]; int row[Q]={},largest=0;
 for(int i=0;i<(int)p.size();i++){
   if(i)largest=max(largest,(p[i]-p[i-1])/2);
   const int k=max(largest,i+1<(int)p.size()?(p[i+1]-p[i])/2:0)-1;
   int M=0,H=0,x=w[i],run[16]={};
   for(int j=0;j<Q;j++){
     swap(x,row[j]); x^=row[j];
     int& a=run[j&15];
     if(j>=16&&row[j]!=row[j-16]){if(a&1)++M;else ++H;++a;}else a=1;
     int q=j+1;if(q<318||i<q)continue;
     for(int f=0;f<F;f++){
       int z=opt(M,H,k,f);auto& s=stat[q][f];
       if(!z){++s.fails;s.last=p[i];}
       else{if(z>k+f)++s.late;s.cost=max(s.cost,z);}
     }
   }
 }
 for(int f=0;f<F;f++){
   int q=318,r=318;while(q<=Q&&stat[q][f].fails)++q;
   while(r<=Q&&(stat[r][f].fails||stat[r][f].late))++r;
   const auto a=stat[q-1][f],b=stat[q][f],c=stat[r-1][f],d=stat[r][f];
   cout<<f<<' '<<q<<' '<<a.fails<<' '<<a.last<<' '<<b.late<<' '<<b.cost<<' '<<r<<' '<<c.fails<<' '<<c.last<<' '<<c.late<<' '<<d.cost<<'\n';
 }
}
```

The following independent oracle exhausted 55,482 tape/partition/threshold/fault cases on up to eight sites. It evaluates distance to every below-threshold tape in every allowed adjacent subset, not the interval formulas.

```js
(() => {
const pc=x=>{let p=0;for(;x;x&=x-1)p++;return p;};
function budget(M,H,k,f){if(M>=k+f)return k+f;const x=M-k+1;if(x<=0||2*x<f+1||H<k+f-x)return 0;return 2*k+f-1;}
let count=0;
for(let n=2;n<=8;n++)for(let cut=1;cut<=n;cut++){
 const lo=(1<<cut)-1,full=(1<<n)-1,hi=full^lo;
 const min=(w,A)=>Math.min(pc(w&A),pc((~w)&A));
 const B=Array.from({length:full+1},(_,w)=>min(w,lo)+min(w,hi));
 const valid=((1<<(n-1))-1)&~(1<<(cut-1));
 const v=B.map((_,w)=>(w^(w>>1))&valid);
 for(let t=0;t<=full;t++){
  let M=0,H=0;
  for(let s of [v[t]&((1<<(cut-1))-1),v[t]>>cut]){
   let run=0;while(s||run){if(s&1)run++;else{M+=(run+1)>>1;H+=run>>1;run=0;}s>>=1;}
  }
  for(let k=1;k<=B[t];k++){
   const best=Array(7).fill(0);
   const alt=v.filter((_,i)=>B[i]<k).map(w=>w^v[t]);
   for(let mask=v[t];mask;mask=(mask-1)&v[t]){const cost=pc(mask);let d=100;
    for(const w of alt){d=Math.min(d,pc(w&mask));if(d===0)break;}
    for(let i=0;i<Math.min(d,best.length);i++)if(!best[i]||cost<best[i])best[i]=cost;}
   for(let f=0;f<best.length;f++){if(best[f]!==budget(M,H,k,f))throw [n,cut,t,k,f,M,H,best[f],budget(M,H,k,f)];count++;}
  }
 }
}
if(count!==55482)throw count;
})();
```

One-erasure middle-case replay (Node.js), recomputing the prime tapes:

```js
function optimize(row,L,k){
 const lanes=Array.from({length:L},(_,j)=>row.filter((_,r)=>r%L===j));
 const segs=lanes.map(u=>u.map((_,i)=>{let s=0,lo=0,hi=0,out=[];for(let j=i;j<u.length;j++){s+=2*u[j]-1;lo=Math.min(lo,s);hi=Math.max(hi,s);const n=j-i+1;out.push([j+1,j,(n-Math.abs(s))/2,(Math.max(Math.abs(s-2*lo),Math.abs(s-2*hi))-Math.abs(s))/2]);}return out;}));
 const max=Math.max(0,...segs.flat(2).map(x=>x[3]));let best=1e9, by=[];
 for(let ell=0;ell<=max;ell++){
  const cap=k+ell;const inf=1e9;let base=Array(cap+1).fill(inf);base[0]=0;
  for(const u of segs){
   const f=Array.from({length:u.length+1},()=>Array(cap+1).fill(inf));f[0]=base;
   for(let i=0;i<u.length;i++)for(let b=0;b<=cap;b++)if(f[i][b]<inf)
    for(const [j,last,B,E] of u[i])if(E<=ell){const x=Math.min(cap,b+B);f[j][x]=Math.min(f[j][x],f[i][b]+last-i);}
   base=f.at(-1);
  }
  by.push(base[cap]===inf?null:base[cap]);best=Math.min(best,base[cap]);
 }
 const clean=segs.reduce((s,l)=>s+(l[0]?.at(-1)?.[2]??0),0);
 const fullWorst=segs.reduce((s,l)=>Math.max(s,l[0]?.at(-1)?.[3]??0),0);
 return {k,clean,full:clean-fullWorst,best:best===1e9?null:best,by};
}
function collect(X,Q,wanted){
 const bad=new Uint8Array(X+1),p=[];
 for(let j=3;j<=X;j+=2)if(!bad[j]){p.push(j);if(j*j<=X)for(let n=j*j;n<=X;n+=2*j)bad[n]=1;}
 const w=Uint8Array.from(p,j=>j>>1&1);
 for(let b=1;b<w.length;b*=2)for(let j=0;j<w.length;j++)if(j&b)w[j]^=w[j^b];
 let prev=new Uint8Array(Q),cap=0,result={};
 for(let m=0;m<p.length;m++){
  if(m)cap=Math.max(cap,(p[m]-p[m-1])/2);
  let x=w[m];for(let r=0;r<Q;r++){const y=prev[r];prev[r]=x;x^=y;}
  if(wanted.has(p[m]))result[p[m]]={row:[...prev.slice(0,Math.min(m,Q))],k:Math.max(cap,m+1<p.length?(p[m+1]-p[m])/2:0)-1};
 }
 return result;
}
const a=collect(30000000,336,new Set([26312717]))[26312717];
for(const [q,b] of [[330,null],[331,141],[336,131]])
 if(optimize(a.row.slice(0,q),16,a.k).best!==b) throw q;
```
