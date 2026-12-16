# One erased or wrong named bin in the frozen-cohort crossover bank

This extends the [35-value named histogram bank](https://github.com/eliottcassidy2000/math/blob/e0589c543fb74657068636d9651cccbdc8475054/research/heraclitus_gilbreath_frozen_cohorts_exact_named_bin_budgets.md), with the same fixed exact-integer bins and free cohort totals. Only the post-359 snapshot and the six actual first lead cutoffs are used. Allow one arbitrary located erasure across the entire fixed instrument, **not one erasure per cohort**.

The exact global fixed budget is **40**. The unique bank of that size reads bins 2–11 from cohort 0 and every legal bin from cohorts 1, 2, 3, i.e. allocation (10,11,10,9). The exact individual robust budgets in pair order (0,1),(0,2),(0,3),(1,2),(1,3),(2,3) are **19,19,19,20,20,19**, versus 16,17,14,16,6,3 with no faults. Erasure price here is about ambiguity at the actual crossover, not early stochastic dominance.

A single wrong **unlocated** bin is qualitatively different. None of the six strict leads can be certified robustly even with access to every histogram bin, at its actual crossover: in each matchup two histograms with opposite rankings differ in just two named bins and have the same known cohort totals.

## Exact proof

For a set S of requested bins let L(S),U(S) be the sharp no-fault bounds (put unread mass in the largest or smallest unread bin, respectively). Let `L⁻(S)=min_{j in S} L(S−j)` and `U⁺(S)=max_{j in S} U(S−j)`, including the no-erasure choice. For a winner A and runner-up B the two inequalities `L⁻(A)>U(B)` and `L(A)>U⁺(B)` are jointly necessary and sufficient: the erased coordinate is on exactly one side, and each extreme is an attainable integer histogram. This is stronger than checking just the actual erased value is small and is weaker than imposing simultaneous erasures. Pretest each cohort mask against fully observed opponents; the four separate floors force 40 reads and each floor has one candidate. The joint proof checks those candidates together.

For a wrong value, let D be the positive true weighted score difference. Moving mass n from j to k in one cohort subtracts n times a known positive step E from D (the orientation depends on the cohort). Set n=floor(D/E)+1. Whenever n is at most the mass in j, the move strictly reverses the actual lead and changes only those two bin counts. A report that takes one changed coordinate from each histogram is within one wrong value of both. This also defeats any adaptive distinct-bin protocol since it can be given the same full ambiguous report string on both inputs. The replay locates all six explicit transfers. Here “integer” refers to number of CRT classes, not probabilities or a perturbed real mass grid.

## Exact replay

```js
const U=[338,344,345,347,348,350,354,357,359,362,363];
const frozen=[[0,48550776],[1,1289040],[32,11634408],[33,225360],[256,2427384],[288,764856],[512,7704984],[513,201840],[544,763032],[768,512136],[800,78504]];
const E=[0,30,62,99,137,167,215,245,275,305,335,365], P=[];
for(let p=2;p<=33331;p++)if(P.every(q=>q*q>p||p%q))P.push(p);
const pc=n=>{let v=0;while(n){n&=n-1;v++;}return v;};
const full=(1<<U.length)-1;
const aOf=p=>p-new Set(E.map(x=>x%p)).size;
const legal=p=>U.reduce((m,u,i)=>m|((E.some(e=>(u-e)%p===0)?0:1)<<i),0);
let A=Array(full+1).fill(1n);
for(let p of P)if(p>223&&p<=359){
 const a=aOf(p),b=legal(p);
 A=A.map((v,s)=>v*BigInt(a-pc(s&b)));
}
const W=Array.from({length:4},()=>Array(U.length+1).fill(0n));
for(const [cleared,wt] of frozen){
 const m=full^cleared,Z=A.slice();
 for(let b=1;b<=full;b<<=1)if(b&m)
   for(let s=m;;s=(s-1)&m){if(!(s&b))Z[s]-=Z[s|b];if(!s)break;}
 for(let s=m;;s=(s-1)&m){W[pc(cleared)][pc(s)]+=BigInt(wt)*Z[s];if(!s)break;}
}

const max=[11,10,9,8],pairs=[[0,1,33331],[0,2,1231],[0,3,547],[1,2,499],[1,3,373],[2,3,367]],cuts=new Map();
let H=Array(12).fill(0n);H[0]=1n;
for(const p of P)if(p>359&&p<=33331){const a=BigInt(p-12);for(let j=11;j>0;j--)H[j]=H[j]*(a-BigInt(j))+H[j-1]*BigInt(j);H[0]*=a;if(pairs.some(w=>w[2]===p))cuts.set(p,H.slice());}
const masks=W.map((w,g)=>{const N=max[g],T=w.reduce((a,b)=>a+b);return Array.from({length:1<<(N+1)},(_,s)=>{
 let k=0,sum=0n,lo=-1,hi=-1;const vals=[];
 for(let j=0;j<=N;j++)if(s>>j&1){k++;sum+=w[j];}else {if(lo<0)lo=j;hi=j;}
 const r=T-sum;
 for(const [p,F] of cuts){let u=0n;for(let j=0;j<=N;j++)if(s>>j&1)u+=w[j]*F[j];vals.push([p,u+(r?F[hi]*r:0n),u+(r?F[lo]*r:0n)]);}
 return {s,k,v:new Map(vals.map(([p,l,u])=>[p,[l,u]]))};
 });});

for(let g=0;g<4;g++)for(const row of masks[g]){
row.r=new Map;
for(const [p,ab] of row.v){let l=ab[0],u=ab[1];for(let j=0;j<=max[g];j++)if(row.s>>j&1){const x=masks[g][row.s^(1<<j)].v.get(p);if(x[0]<l)l=x[0];if(x[1]>u)u=x[1];}
row.r.set(p,[l,u]);}}
const ok=(a,b,p)=>a.r.get(p)[0]>b.v.get(p)[1]&&a.v.get(p)[0]>b.r.get(p)[1];
const valid=masks.map((A,g)=>A.filter(x=>pairs.every(([a,b,p])=>a===g?ok(x,masks[b].at(-1),p):b===g?ok(masks[a].at(-1),x,p):true)).sort((x,y)=>x.k-y.k));
let pairOut=[];
for(const [a,b,p] of pairs){let min=99,wit;
 const L=masks[a].filter(x=>ok(x,masks[b].at(-1),p)).sort((x,y)=>x.k-y.k),U=masks[b].filter(x=>ok(masks[a].at(-1),x,p)).sort((x,y)=>x.k-y.k);
 for(const x of L){if(x.k+U[0].k>=min)break;for(const y of U){if(x.k+y.k>=min)break;if(ok(x,y,p)){min=x.k+y.k;wit=[x.s,y.s];break;}}}
 pairOut.push([a,b,p,min,wit]);}
let best=43,win=[],stack=[];
function go(g,c){
 if(g===4){best=c;win=stack.slice();return;}
 const base=valid.slice(g+1).reduce((z,v)=>z+v[0].k,0);
 for(const w of valid[g]){
  if(c+w.k+base>=best)break;
  if(!pairs.every(([a,b,p])=>b!==g||ok(stack[a],w,p)))continue;
  stack[g]=w;go(g+1,c+w.k);
 }
}
go(0,0);
const transfer=[];
for(const [a,b,p] of pairs){
 const H=cuts.get(p), score=w=>w.reduce((s,n,j)=>s+n*H[j],0n), d=score(W[a])-score(W[b]);let bestMove;
 for(const g of [a,b])for(let j=0;j<=max[g];j++)for(let k=0;k<=max[g];k++){
  const per=g===a?H[j]-H[k]:H[k]-H[j];
  if(per<=0n)continue;const n=d/per+1n;
  if(n<=W[g][j]&&(!bestMove||n<bestMove.n))bestMove={g,j,k,n};
 }
 transfer.push([a,b,p,bestMove?.g,bestMove?.j,bestMove?.k,Boolean(bestMove)]);
}
console.log({pairOut,lower:valid.map(x=>[x[0].k,x.filter(t=>t.k===x[0].k).length]),best,win:win.map(z=>z.s),transfer});
```

These are fixed and arbitrary-error certification statements for the finite cohort summary, not primality estimates.
