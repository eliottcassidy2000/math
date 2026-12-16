# One wrong read is correctable by adding cumulative bins: exactly 75 reads

This combines the [named-bin wrong-value obstruction](https://github.com/eliottcassidy2000/math/blob/1aa88fd4c4a3b19f941123b4582509b7c782dfc8/research/heraclitus_gilbreath_frozen_histogram_one_erasure_and_wrong_bin.md) and [cumulative-read instrument](https://github.com/eliottcassidy2000/math/blob/9d6d13b0b630434aca7b7d87954c3ab278bb4121/research/gilbreath-frozen-cohorts-cumulative-and-hybrid-bin-budgets.md). Keep totals and support known. A fixed bank may read an exact named bin or a cumulative bin (how many have at most j sites left). Each read is available once in its named form; an endpoint cumulative and endpoint bin are separate readings even where they agree up to complement. An adversary can alter at most one report across all cohorts. The bank must certify the six leads at their actual first post-359 cutoffs on every report at Hamming distance at most one from the actual records. It must not certify if an opposite-ranking integer histogram could have produced that same report with at most one error. This is an actual-fiber certification problem, not a uniform ranking algorithm for every possible histogram.

**Exact minimum: 75 fixed readings.** Out of the 80 available, omit bin 0, bin 1, cumulative≤0 and cumulative≤1 from cohort 0, and omit either bin 8 or cumulative≤7 from cohort 3. Keep all readings of cohorts 1 and 2. These are the **only two** optimal banks. Without cumulative reads, one wrong bin cannot be tolerated even with every named bin.

## Feasibility = two shortest path computations

For one cohort write (U_j=\sum_{i=0}^j w_i), including known (U_{-1}=0) and (U_N=T). Regard the two endpoint changes (\Delta U_{-1}=\Delta U_N=0) as one anchor. An unchanged cumulative reading equates its potential change to the anchor. An unchanged bin equates the changes at its two adjacent prefix positions. To allow a proposed set B of up to two discrepancies, omit their equalities and contract all remaining read edges.

Unchanged total and nonnegativity are exactly the directed constraints `delta_{j-1} <= delta_j + w_j`, i.e. edges j→j−1 with length w_j, after contraction. The uncontracted directed cycle through the anchor guarantees finite paths both ways. The componentwise maximum feasible δ is the directed distance from the anchor; the componentwise minimum is minus the distance to the anchor. Triangle inequalities give feasible integral assignments, and every other assignment is bounded coordinatewise by summing along paths. If F(j) is the clean-tail clearance of j sites, summation by parts gives the score change `sum_{j=0}^{N−1} (F(j)−F(j+1)) delta_j`. Its coefficients are nonnegative, so the two distance vectors attain the sharp score extremes. No integer relaxation is involved.

For each pair, the actual score gap is positive. Take every split of two possible read discrepancies between the cohorts; the sum of the winner's largest downward change and the runner-up's largest upward change must be strictly smaller than that gap. This is equivalent to one-error certification: two read words have intersecting radius-one Hamming balls exactly when they differ in at most two places. The other cohorts may remain identical in the opposite witness, so their readings cannot hide a failure of the pair test.

## Exact floor before enumeration

Moving mass between adjacent bins changes precisely two bin values and the single intervening cumulative value. If moving all available mass could erase or reverse a lead, all three of those reports must be kept. On the actual data these constraints force 19,21,19,15 readings, respectively, leaving only six optional reads across the entire bank. The replay checks the 64 subsets of those reads. For each bank it enumerates at most two possible disagreeing coordinates per cohort and computes the two exact directed distances. The only valid banks of size 75 are the two above, and none has size 74.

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
 

const fullW=W.map((w,i)=>w.slice(0,max[i]+1));
const bits=x=>{let n=0;while(x){n++;x&=x-1;}return n;};
const must=Array(4).fill(0);
const guards=pairs.map(([i,j,p])=>{
const F=cuts.get(p),v=w=>w.reduce((s,x,j)=>s+x*F[j],0n),D=v(fullW[i])-v(fullW[j]), C=[];
for(const g of [i,j]){
 const N=max[g];
 for(let a=0;a<=N;a++)for(let b=0;b<=N;b++){
  const gain=(g===i?F[a]-F[b]:F[b]-F[a])*fullW[g][a];
  if(gain<D||a===b)continue;
  let mask=(1<<a)|(1<<b);
  for(let u=Math.min(a,b);u<Math.max(a,b);u++)mask|=1<<(N+1+u);
  C.push([g,mask]);if(bits(mask)===3)must[g]|=mask;
 }
}
return {i,j,p,D,C};
});

function edges(N){
 let a=[];for(let j=0;j<=N;j++)a.push([(j===0)?N:j-1,j===N?N:j]);
 for(let j=0;j<N;j++)a.push([N,j]);
 return a;
}
function erasures(w,N,O,rem){
 const e=edges(N),P=Array.from({length:N+1},(_,i)=>i);
 const find=u=>P[u]===u?u:(P[u]=find(P[u]));
 for(let j=0;j<e.length;j++)if((O&~rem)>>j&1){const [a,b]=e[j];P[find(a)]=find(b);}
 const id=P.map((_,i)=>find(i)),h=id[N];
 const go=(rev)=>{
  const v=Array(N+1).fill(null);v[h]=0n;
  for(let k=0;k<=N;k++){
   let change=false;
   for(let b=0;b<=N;b++){
    let [x,y]=e[b].map(j=>id[j]);if(!rev)[x,y]=[y,x];
    if(v[x]===null)continue;let a=v[x]+w[b];if(v[y]===null||a<v[y]){v[y]=a;change=true;}
   }
   if(!change)break;
  }
  if(id.some(i=>v[i]===null))throw Error('not reachable');
  return id.map(i=>v[i]);
 };
 return [go(true),go(false)];
}
function examine(g,O){
 const N=max[g],F=[...cuts].filter(([p])=>guards.some(x=>x.p===p&&(x.i===g||x.j===g)));
 const V=new Map(F.map(([p])=>[p,[[0n,0n,0n],[0n,0n,0n]]]));
 const os=Array.from({length:2*N+1},(_,i)=>i).filter(j=>O>>j&1);
 const run=(B,h)=>{
  const vv=erasures(fullW[g],N,O,B);
  for(const [p,f] of F){const ans=V.get(p);
   for(let side=0;side<2;side++){let tot=0n;for(let j=0;j<N;j++)tot+=(f[j]-f[j+1])*vv[side][j];
    for(let r=h;r<=2;r++)if(tot>ans[side][r])ans[side][r]=tot;
   }
  }
 };
 run(0,0);for(let i=0;i<os.length;i++){run(1<<os[i],1);for(let j=0;j<i;j++)run((1<<os[i])|(1<<os[j]),2);}
 return V;
}
const optional=max.map((N,g)=>((1<<(2*N+1))-1)^must[g]);
const stocks=optional.map((f,g)=>{
 const out=[];
 for(let s=f;;s=(s-1)&f){let mask=must[g]|s;out.push({mask,cost:bits(mask),v:examine(g,mask)});if(!s)break;}
 return out;
});
let best=Infinity, count=0, witness,little=[];
const ok=({p,D},A,B)=>{let L=A.v.get(p)[0],U=B.v.get(p)[1];return [0,1,2].every(k=>L[k]+U[2-k]<D);};
for(const A of stocks[0])for(const B of stocks[1])for(const C of stocks[2])for(const D of stocks[3]){
 const s=[A,B,C,D];if(!guards.every(x=>ok(x,s[x.i],s[x.j])))continue;
 const v=s.reduce((z,x)=>z+x.cost,0);
 if(v<best){best=v;count=0;witness=s.map(x=>x.mask);}
 if(v===best){count++;little.push(s.map(x=>[x.cost,x.mask]));}
}
console.log({best,count,witness,optima:little.filter(t=>t.reduce((a,[v])=>a+v,0)===best),force:must.map(bits),sizes:max.map(N=>2*N+1)});
```

The permitted histograms need only satisfy the same integer totals, supports and readings, not be individually realizable as new CRT cohorts. The statement concerns information required to certify divisor-wheel rankings, not the frequency of prime packets.
