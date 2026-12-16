# Cumulative reads and hybrid bin budgets on the frozen cohorts

Use a different exact integer read on the same four frozen cap-359 cohorts as the [named-bin comparison](https://github.com/eliottcassidy2000/math/blob/e0589c543fb74657068636d9651cccbdc8475054/research/heraclitus-gilbreath-frozen-cohorts-exact-named-bin-budgets.md): ask how many residual counts are **at most j**. Cohort totals and support bounds remain free. The six pairwise minima, in chronological-cohort order (0 over 1, 0 over 2, 0 over 3, 1 over 2, 1 over 3, 2 over 3), are **16, 17, 14, 16, 6, 3**, the same as named bins. Even allowing a mixture of named bins and cumulative reads cannot improve any of these individual budgets.

A single cumulative bank certifies all six at their first post-359 leads with exactly **35 reads**, allocated (9,10,9,7), but it is **unique**, unlike the 1,100 optimal named-bin banks. Its thresholds are 2 through 10 for cohort 0, 0 through 9 for cohort 1, 0 through 8 for cohort 2, and 0 through 6 for cohort 3. This uniqueness/minimum is for pure cumulative banks, not simultaneous hybrids. At 33,331, either local histogram instrument still needs 16 reads, versus 13 consecutive moments.

## Sharp envelopes and hybrid domination for one direction

Cumulative cuts partition the residual-count support into consecutive intervals, each with known integer mass. The clearance probability F(j) is nonincreasing in j. The sharp lower envelope puts each interval's mass at its right endpoint; the sharp upper envelope uses its left endpoint. These are actual nonnegative integer histograms.

For a hybrid bank, inside an interval [l,r] its individually read bins have known masses, and the remaining mass can move arbitrarily among the unread bins. To certify a lower bound, let j be the rightmost unread bin in that interval. Replace each individually read bin i<j by a cumulative cut at i. The individually read bins above j are precisely j+1,…,r; replace them by cuts j,…,r−1. Every previously read bin remains an exact right endpoint for its own mass, and any unread mass now goes to an endpoint at most j. Thus the pure cumulative bank costs no more and gives at least as strong a lower bound for every nonincreasing F on the actual data. If no bin is unread, cut at every internal separator instead. For an upper bound reflect the interval and use the same argument on −F. Thus any proposed hybrid for a single lead can be replaced by pure cumulative cuts, separately for winner and runner-up. The proof does not turn a hybrid that needs *both* directions into a common pure cumulative bank of the same cost.

## Replay

The source reconstruction uses the same frozen masks, multiplicities, and exact clean-wheel integers as the named-bin calculation. For the simultaneous lower bound, reject a bank that fails even against the opponent's known true histogram; the per-cohort floors already sum to 35 and each floor has just one choice. Check that those four choices pass jointly.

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
for(const p of P)if(p>223&&p<=359){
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
const masks=W.map((w,g)=>{const N=max[g];return Array.from({length:1<<N},(_,s)=>{
 const v=new Map();for(const [p,F] of cuts){let l=0n,u=0n,t=0n,b=0;for(let j=0;j<=N;j++){t+=w[j];if(j===N||(s>>j&1)){l+=t*F[j];u+=t*F[b];b=j+1;t=0n;}}v.set(p,[l,u]);}
 return {s,k:pc(s),v};});});
const ok=(x,y,p)=>x.v.get(p)[0]>y.v.get(p)[1];
const pairOut=[];
for(const [a,b,p] of pairs){
 const L=[],U=[];
 for(const z of masks[a])if(!L[z.k]||L[z.k].v.get(p)[0]<z.v.get(p)[0])L[z.k]=z;
 for(const z of masks[b])if(!U[z.k]||U[z.k].v.get(p)[1]>z.v.get(p)[1])U[z.k]=z;
 let best;
 for(const x of L)for(const y of U)if(ok(x,y,p)&&(!best||x.k+y.k<best[0]))best=[x.k+y.k,x.s,y.s,x.k,y.k];
 pairOut.push(best);
}
const valid=masks.map((A,g)=>A.filter(x=>pairs.every(([a,b,p])=>a===g?ok(x,masks[b].at(-1),p):b===g?ok(masks[a].at(-1),x,p):true)));
const mins=valid.map(v=>Math.min(...v.map(z=>z.k))),opts=valid.map((v,i)=>v.filter(z=>z.k===mins[i]));
let count=0,first;
for(const a of opts[0])for(const b of opts[1])for(const c of opts[2])for(const d of opts[3]){
 const v=[a,b,c,d];if(pairs.every(([i,j,p])=>ok(v[i],v[j],p))){count++;first??=v.map(z=>z.s);}
}

if(pairOut.map(x=>x[0]).join()!=="16,17,14,16,6,3"||
 mins.join()!=="9,10,9,7"||count!==1||first.join()!=="2044,1023,511,127")
 throw Error("CDF certificate mismatch");
console.log("verified");
```

These are CRT clearance-summary budgets, not endpoint primality tests.
