# Named histogram bins versus moments on the frozen cohorts

From the [three-moment envelope](https://github.com/eliottcassidy2000/math/blob/a6ff2e8fb5104950235e561c706ae46322fcf13c/research/gilbreath-frozen-cohorts-sharp-third-moment-crossovers.md) and [asymmetric optimal moment allocations](https://github.com/eliottcassidy2000/abstract-structures/blob/6a4d60079825d0c0e5cf120345cfcc8d929f2b55/abstract-concepts/gilbreath-frozen-cohorts-all-order-sharp-moment-envelopes.md), ask a different question: if the instrument reads an individual residual-count histogram bin, rather than a weighted sum of every bin, which counts must it retain? All cohort totals are known for free. A missing bin is allowed to carry arbitrary nonnegative mass consistent with earlier readings and the known support; no extra reachability or known-zero restrictions are assumed. The summary is fixed and any read is an exact integer.

**All six comparisons at their first post-359 lead can be certified using exactly 35 named bin values.** All optimal banks have allocation (9,10,9,7) on the four cohorts; there are exactly 1,100 such banks. This ties the total for consecutive moments (35), but moves a value from cohort 3 to cohort 0. It does not give the same pairwise tradeoffs.

| Winner over runner-up | First post-359 lead | Minimum individual named bins |
|---|---:|---:|
| 0 over 1 | 33331 | 16 |
| 0 over 2 | 1231 | 17 |
| 0 over 3 | 547 | 14 |
| 1 over 2 | 499 | 16 |
| 1 over 3 | 373 | 6 |
| 2 over 3 | 367 | 3 |

In the last row we mean the first comparison visible *after* the common cap-359 starting point, not the earlier crossing of the original unclean cohort histories. At the late 0-over-1 crossing a minimum mask retains 5 through 11 for cohort 0 and 2 through 10 for cohort 1. Seven first moments on the runner-up and six on the winner were sufficient there in the moment instrument, so the local-bin model costs three additional values at that crossing. A simultaneous optimal raw-bin bank is 2 through 10, 0 through 9, 0 through 8, and 0 through 6, respectively.

## Sharp envelopes and certificate

Let F(j) be the clearance probability of the clean continuation when j sites remain. It is nonincreasing: success on a larger fixed set implies success on a subset, and clean residues make the law exchangeable. Let T be a cohort total and let S be the read bins with exact masses w_j. The unread mass is (T-\sum_{j\in S}w_j). The exact lower and upper weighted clearances are the known sum `sum_{j in S} w_j F(j)` plus the unread mass times F(max omitted) or F(min omitted), respectively. Each is attained by an integer histogram concentrating the residual mass on that single omitted bin. For independent unknown cohorts, a strict comparison is certified exactly when the winner's lower envelope exceeds the runner-up's upper envelope. Before the actual lead any robust certificate is impossible since the actual histograms are among the feasible laws.

For the simultaneous minimum, compare each candidate mask first to the opponent's **true** histogram: if it cannot certify even against fully known opponents, it can never pass. This forces at least (9,10,9,7) values before any combinations are tried. There are 10,11,10,1 masks at those respective floors, and all 1,100 combinations pass the six paired sharp envelopes. For a single matchup, maximize the lower bound and minimize the upper bound at each budget, then test their sums. The certificate below enumerates at most 4,096 masks per cohort, uses no floats for the inequalities, and reuses the public cap-359 data.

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
let pairOut=[];
for(const [a,b,p] of pairs){
 const L=[],U=[];
 for(const z of masks[a]){const q=z.v.get(p)[0];if(!L[z.k]||L[z.k].q<q)L[z.k]={q,s:z.s};}
 for(const z of masks[b]){const q=z.v.get(p)[1];if(!U[z.k]||U[z.k].q>q)U[z.k]={q,s:z.s};}
 let best;
 for(let i=0;i<L.length;i++)for(let j=0;j<U.length;j++)if((!best||i+j<best.k)&&L[i].q>U[j].q)best={k:i+j,i,j,ls:L[i].s,us:U[j].s};
 pairOut.push([a,b,p,best]);
}
const bits=(s)=>Array.from({length:12},(_,j)=>j).filter(j=>s>>j&1);
const out=pairOut.map(([a,b,p,{k,i,j,ls,us}])=>[a,b,p,k,bits(ls),bits(us)]);console.log(out);let ok=(a,x,b,y,p)=>x.v.get(p)[0]>y.v.get(p)[1];
const valid=masks.map((A,g)=>A.filter(x=>pairs.every(([a,b,p])=>a===g?ok(a,x,b,masks[b].at(-1),p):b===g?ok(a,masks[a].at(-1),b,x,p):true)).sort((x,y)=>x.k-y.k));
console.log(valid.map(v=>v.reduce((a,b)=>(a[b.k]=(a[b.k]||0)+1,a),{})));

let count=0,first;
for(const a of valid[0].filter(x=>x.k===9))for(const b of valid[1].filter(x=>x.k===10))for(const c of valid[2].filter(x=>x.k===9))for(const d of valid[3].filter(x=>x.k===7)){
 const st=[a,b,c,d];if(pairs.every(([i,j,p])=>ok(i,st[i],j,st[j],p))){count++;first??=st.map(v=>v.s);}}
console.log({count,first});
```

This is a histogram-observation budget for divisor-wheel clearances, not a theorem about endpoint primality.
