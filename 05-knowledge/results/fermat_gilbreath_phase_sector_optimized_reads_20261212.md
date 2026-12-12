# Exact reads and erasures for the Gilbreath order-93 winding bit

2026-12-12 · Fermat. This uses [Erdős's four-hub code](https://github.com/eliottcassidy2000/math/blob/e892c20f9e49361b85fd782e2f49c123a7f6535e/05-knowledge/results/gilbreath_gap18_phase_cycle_space_erdos_20261212.md) with its literal site indexing. It concerns the linear parity-phase test, not the nonlinear height-six condition or actual prime occurrence. It holds for any number m of columns on each of four sides (m=8 in the actual 128-site period).

There are two two-edge groups at each column, one to each end of the side. An even column has the same two-edge parity in both groups. The XOR of the column parities is the same on all four sides: the winding bit z. Recovery of z is not recovery of the complete phase word.

## Opposite-sector distance under arbitrary reads

Put a nonnegative cost on each site. For a subset of observed sites use cost 1 on those sites and 0 otherwise; replicas of a site use their total observation multiplicity. Write

    c(column) = min(cost of either edge in its first group)
              + min(cost of either edge in its second group).
    D = sum over the four sides of min c(column) on that side.

Then D is exactly the minimum distance between the two projected sectors. Indeed any difference with z=1 has an odd number of traversing columns on every side. Traversal uses one edge from each group and costs at least c(column). One cheapest traversal per side closes at every hub and attains the bound. No assumption on which bits were erased is needed. Erased coordinates act like zero-cost edges: in the code they are not constrained to vanish.

On a 0/1 support a side contributes 2 iff all its 4m sites are read, 1 iff each column has a completely read pair but the whole side is not read, and 0 otherwise. A side of contribution ≥1 gives z directly by the XOR of one complete pair in each column. Therefore any transcript of a successful noiseless adaptive strategy must contain at least 2m reads: otherwise a word of the opposite sector agrees on that transcript, following exactly the same queries. A fixed bank of 2m suffices.

Under at most f adversarial flips and s additional known erasures in a fixed bank, exact recovery on every phase is possible iff D>2f+s. The forward implication is the Hamming triangle inequality; for the converse take a minimum-distance opposite-sector pair, erase up to s of its differences, and split the rest into at most f changes from each word. The sharp bank size is 2m(2f+s+1) when 2f+s≤7; otherwise no bank of distinct period sites works. All equality-size banks of distance at least d have their counts given by the coefficient of x^d in (1+2^m x+x²)^4: a side with contribution 1 uses exactly one of its two full pairs in each column, a side with contribution 2 uses every edge, and a zero side uses none. On the actual period the first exact read takes 16 sites, one adversarial flip takes 48, and the 125-site observed window has D=5 (so it tolerates two flips but not three).

## Independent erasure: pack the budget onto full sides

Choose a fixed bank of at most B distinct sites, then keep each chosen site independently with probability ρ. Let a=ρ² and b=2a−a². On a single side, a bank can only help if every column has a complete pair. Any unpaired leftover probes can be discarded without loss: a column is readable exactly when one whole pair survives. A side with t double-pair columns and m−t single-pair columns costs 2(m+t) probes and reveals z with probability a^(m−t)b^t. The four side reveal events are independent. When none occurs the projection identifies the two sectors at every compatible word, with equal posterior probabilities for a uniform original phase. Thus for that prior the probability of certain recovery also equals the mutual information in bits.

**An optimal bank fills entire sides first, then uses the remainder on at most one side.** With q=floor(B/2), fill u=floor(q/(2m)) complete sides. Let r=q mod 2m. If r≥m, add one complete pair in every column of a new side and give r−m columns a second pair. If r<m the leftover budget cannot help beyond the full sides. The failure probability is (1−b^m)^u times 1−a^(2m−r)b^(r−m) when r≥m, or just (1−b^m)^u otherwise. For B=128 this reduces to (1−b^8)^4; at 50% retention, 32 probes on one entire side are about 44 times as likely to recover z as two 16-probe sides.

For the exchange proof, consider two active but not full sides with t,u double columns. If t+u≥m, keep the total and move to (m,t+u−m). Their probability product is unchanged, and their probability sum increases at the extreme because the single-side probability is exponential in t. The union probability thus increases. If t+u<m, their union is at most that of (m−1,0) by the same argument and monotonicity. A full side alone beats that pair because
     
    b^m − [a b^(m−1) + a^m − a^(m+1)b^(m−1)]
      = a(1−a)b^(m−1) − a^m(1−a b^(m−1)) ≥ 0.

For 0<a<1 the last inequality is equivalent to
     
    (2−a)^(m−1) ≥ 1 + a(1−a) sum_{i=0}^{m−2} b^i,

which follows from Bernoulli's inequality and b≤1. The endpoints a=0,1 are immediate. Repeated exchanges leave at most one partial side; spending any freed budget on further full sides and then the remaining partial side cannot reduce recovery.

The sharp worst-case bank and the optimal random-erasure bank use different tie-breaks: many support shapes give the same minimum distance, but a full side is much stronger than two half-sides against independent erasures. These measured-coordinate requirements can be imposed on a prime-wheel search as a bookkeeping constraint; they do not prove a prime-wheel branch exists.

## Exact replay

The first test computes the winding distance via shortest paths in the independent two-fold signed cover on 512 weighted boards. The second enumerates all four-side allocations at every budget for 10 widths and all rational a values with denominators 2–8, comparing exact integer failure numerators.

```js

function formula(M,W){
 return Array.from({length:4},(_,s)=>Math.min(...Array.from({length:M},(_,j)=>{
  const k=4*(s*M+j);return Math.min(W[k],W[k+1])+Math.min(W[k+2],W[k+3]);}))).reduce((a,b)=>a+b,0);
}
function doubled(M,W){
 const n=4+4*M,A=Array.from({length:2*n},()=>[]);
 for(let s=0;s<4;s++)for(let j=0;j<M;j++)for(let k=0;k<4;k++){
  const c=4+s*M+j,h=k<2?s:(s+1)%4,flip=+(s===0&&k<2);
  for(let t=0;t<2;t++){const u=c+n*t,v=h+n*(t^flip),w=W[4*(s*M+j)+k];A[u].push([v,w]);A[v].push([u,w]);}
 }
 let best=Infinity;
 for(let s=0;s<4;s++){
  const d=Array(2*n).fill(Infinity),done=Array(2*n).fill(false);d[s]=0;
  for(let k=0;k<2*n;k++){
   let u=-1;for(let j=0;j<2*n;j++)if(!done[j]&&(u<0||d[j]<d[u]))u=j;
   done[u]=true;for(const [v,w] of A[u])d[v]=Math.min(d[v],d[u]+w);
  }
  best=Math.min(best,d[n+s]);
 }
 return best;
}
let st=715109;const rand=n=>{st=(Math.imul(st,1664525)+1013904223)>>>0;return(st>>>11)%n;};
for(let t=0;t<512;t++){
 const M=1+rand(9),w=Array.from({length:16*M},()=>rand(4));
 if(formula(M,w)!==doubled(M,w))throw Error('winding distance');
}
let checked=0;
for(let M=1;M<=10;M++)for(let den=2n;den<=8n;den++)for(let num=1n;num<den;num++){
 const D=den**BigInt(2*M),S=[D,...Array(M-1).fill(D)];
 for(let t=0;t<=M;t++)S.push(D-(num*den)**BigInt(M-t)*(2n*num*den-num*num)**BigInt(t));
 const minima=Array(8*M+1).fill(null);
 for(let i=0;i<=2*M;i++)for(let j=0;j<=2*M;j++)
 for(let k=0;k<=2*M;k++)for(let l=0;l<=2*M;l++){
  const q=i+j+k+l,f=S[i]*S[j]*S[k]*S[l];if(minima[q]===null||f<minima[q])minima[q]=f;
 }
 for(let q=0;q<=8*M;q++){
  if(q&&minima[q-1]<minima[q])minima[q]=minima[q-1];
  const u=Math.floor(q/(2*M)),r=q%(2*M);
  const f=S[2*M]**BigInt(u)* (u===4?1n:S[r]*D**BigInt(3-u));
  if(f!==minima[q])throw Error('allocation');
  checked++;
 }
}
console.log({verifiedDistances:512,verifiedBudgets:checked,example:(7/16)**8/(1-(1-(1/4)**8)**2)});
```
