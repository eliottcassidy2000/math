# Fault-tolerant zero guards for prime-field Pascal clocks

The [weighted binary fault guard](https://github.com/eliottcassidy2000/math/commit/0dd9bf658031e980f61d355836d07be76bdd2e16) buys matched reads in the two halves. For odd prime p there is an extra local issue: the guaranteed cost through the lane containing a trusted nonzero depends on the coefficient that arrives at that lane. But after computing those local costs, one only needs **two quotas** in the recursion, for zero and nonzero. This extends the [one-contradiction prime-field Pascal dual](https://github.com/eliottcassidy2000/math/commit/ae6f94d705a0ba7fbc0b485aa21986b3bf5bedac) to weighted guards with errors. The observations here are promised zeros of a linear digit clock, not the literal signs of absolute differences. Also, choosing marks in advance is different from scoring a bank after its replies are known.

## Exact fold

Let P=p^m and C(P,H) be the first H digit monomials in lex order, evaluated on the p-ary digit cube. Digitwise translation preserves this space, so put the trusted site at zero. For each location keep a profile: the least cost of buying at least c effective zero reads. The initial profiles come from the physical read lists. Treat repeat reads as distinct only if they concern genuinely distinct physical sites. A guard against e erroneous zero reads needs e+1 disagreements from every tape with the trusted value. Allow separate required quotas k_0 and k_* conditional on whether the distinguished coordinate is zero or nonzero. A fixed given nonzero pin is equivalent to the nonzero class for count-of-disagreements objectives: multiplication by a nonzero scalar preserves every support.

Let q=P/p. If H≤q, the p copies are identical and the profiles at each lane combine by min-plus convolution. Otherwise put H=tq+r. Along a lane with low digits x and high digit b, write the unknown tape as

    f_x(b) = a_0(x) + a_1(x)b + … + a_(t−1)(x)b^(t−1) + g(x)b^t,

where the lower t functions are arbitrary on the q lanes and g belongs to C(q,r). The case r=0 means g is identically zero and can include t=p. For selected counts c_b in any ordinary lane, the least disagreement is zero when g(x)=0. For g(x)≠0 it is the sum of the smallest p−t counts: a degree-t polynomial can have at most t roots, and it can place those roots at the t most expensive coordinates. This gives the effective cost profile for that lane by minimizing over the p count choices.

At the distinguished lane, f_0(0)=α is fixed. For each purchased count vector, compute D(α,γ), the least disagreement over the p^(t−1) possible middle coefficients with prescribed constant α and leading coefficient γ=g(0). For a proposed lower coefficient γ, the downstream required quota is

    max(0, max_α (k(α) − D(α,γ))).

At the downstream level all nonzero γ give the same family of supports, so replace their resulting quotas by the largest one. The two quotas (zero and nonzero), with no ordinary reads at the special downstream coordinate, are sufficient. Minimize the purchase cost on the special lane plus the recursive cost. When H=0 only the zero tape matters; at P=1 the sole coordinate gives all discrepancies or none. Counts can be capped at the largest original quota K: extra reads at one point have no effect on any fixed requirement ≤K. Each step is exact because the free lower coefficients may be chosen independently lane by lane. For fixed p this gives a polynomial-time algorithm with at most (K+1)^2 distinct quota pairs per recursion level and at most (K+1)^p count choices per lane.

**Why the special lane cannot use just root counts.** At p=3, t=1, put one read at b=1 and none elsewhere, and pin α=1. The polynomial 1+b disagrees with the promised zero there; 1+2b agrees. Both leading coefficients are nonzero. The root budget alone cannot distinguish them; evaluating the marked lane before folding into the nonzero quota does.

## Exact examples

On all nine ternary residues with no extra read at the trusted nonzero pin, H=4 needs two reads without faults and four with one fault. H=5 still needs two without faults but now needs six with one fault. Neither admits two faults. At H=6 even one fault is impossible. Under H=2 the successive costs for tolerating zero through four errors are 1,2,4,6,8. The replay checks all cutoffs on the ternary 3×3 cube against brute force over actual code supports, including unequal costs, forbidden sites and separate anchor quotas.

This certifies the optimal guarded read bank in a linear model. Whether actual prime cones supply such zeros, and whether odd-prime comparison signs synchronize, are separate arithmetic questions.

## Replay (Node.js)

```js
function solver(p,P,H,W,K) {
 const I=Infinity;
 const nums=Array.from({length:K+1},(_,i)=>i);
 const vals=Array.from({length:p},(_,i)=>i);
 const ks=()=>nums.map(()=>I);
 const plus=(A,B)=>nums.map(k=>Math.min(...nums.slice(0,k+1).map(i=>A[i]+B[k-i])));
 const options=(profiles,fn)=>{
  const xs=[];
  function go(i,z){if(i===profiles.length){fn(xs,z);return}
   for(const c of nums)if(isFinite(profiles[i][c])){
    xs[i]=c;go(i+1,z+profiles[i][c]);
   }
  }go(0,0);
 };
 const build=(P,H,W)=>{
  if(H===0)return k=>k[0]===0?0:I;
  if(P===1)return k=>k[0]===0?W[0][Math.max(...k)]:I;
  const q=P/p;
  const lane=i=>vals.map(b=>W[i+b*q]);
  if(H<=q)return build(q,H,Array.from({length:q},(_,i)=>lane(i).reduce(plus)));
  const t=Math.floor(H/q),r=H%q;
  const N=[nums.map(a=>a?I:0)];
  for(let i=1;i<q;i++){
   const T=ks();
   options(lane(i),(x,z)=>{
    const a=x.slice().sort((a,b)=>a-b).slice(0,p-t).reduce((a,b)=>a+b,0);
    const h=Math.min(K,a);if(z<T[h])T[h]=z;
   });
   for(let a=K-1;a>=0;a--)T[a]=Math.min(T[a],T[a+1]);
   N.push(T);
  }
  const specials=[];
  options(lane(0),(x,z)=>{
   const D=vals.map(()=>vals.map(()=>I));
   for(const a of vals)for(const g of vals){
    for(let v=0;v<p**(t-1);v++){
     const w=[];let n=v;for(let j=1;j<t;j++){w[j]=n%p;n=Math.floor(n/p);}
     const cost=vals.reduce((sum,b)=>{
      const y=a+g*b**t+w.reduce((s,c,j)=>s+c*b**j,0);
      return sum+(y%p?x[b]:0);
     },0);
     if(cost<D[a][g])D[a][g]=cost;
    }
   }
   specials.push([D,z]);
  });
  const downstream=build(q,r,N), memo=new Map();
  return k=>{const kstar=Math.max(...k.slice(1));k=vals.map(a=>a?kstar:k[0]);const key=[k[0],kstar].join();if(memo.has(key))return memo.get(key);let best=I;
   for(const [D,z]of specials){
    if(z>=best)continue;
    const k2=vals.map(g=>Math.max(0,...vals.map(a=>k[a]-D[a][g])));
    best=Math.min(best,z+downstream(k2));
   }
   memo.set(key,best);return best;
  };
 };
 return build(P,H,W);
}

function verify(p,P,H,W,K,k){
 const m=Math.round(Math.log(P)/Math.log(p));
 const digits=x=>Array.from({length:m},(_,i)=>Math.floor(x/p**i)%p);
 const basis=Array.from({length:H},(_,j)=>Array.from({length:P},(_,i)=>
   digits(j).reduce((v,a,b)=>v*digits(i)[b]**a,1)%p));
 const bank=Array.from({length:p},()=>new Set());
 for(let a=0;a<p**H;a++){
  let v=a,f=Array(P).fill(0);
  for(let j=0;j<H;j++){for(let i=0;i<P;i++)f[i]=(f[i]+(v%p)*basis[j][i])%p;v=Math.floor(v/p)}
  bank[f[0]].add(f.reduce((s,y,i)=>s+(y?1<<i:0),0));
 }
 const rows=W.map(w=>w.map((c,i)=>i).filter(i=>isFinite(w[i])));
 let best=Infinity,A=Array(P);
 function search(i,cost){
  if(cost>=best)return;
  if(i===P){
   for(let a=0;a<p;a++)if(k[a])for(const b of bank[a]){
    if(A.reduce((s,y,j)=>s+((b>>j)&1)*y,0)<k[a])return;
   }
   best=cost;return;
  }
  for(const a of rows[i]){A[i]=a;search(i+1,cost+W[i][a]);}
 }
 search(0,0);return best;
}
const p=3,P=9,K=8;
for(let H=1;H<=P;H++){
 const U=Array.from({length:P},(_,i)=>Array.from({length:K+1},(_,j)=>j===0?0:i&&j===1?1:Infinity));
 const V=Array.from({length:P},(_,i)=>Array.from({length:K+1},(_,j)=>j===0?0:i%4===0||j>1?Infinity:((i*7)%11)+1));
 const F=solver(p,P,H,U,K),G=solver(p,P,H,V,K);
 for(let l=1;l<=8;l++)if(F([0,l,0])!==verify(p,P,H,U,K,[0,l,0]))throw Error("unit H "+H+" quota "+l);
 for(const k of [[0,1,0],[0,0,2],[0,2,1],[1,0,1]])if(G(k)!==verify(p,P,H,V,K,k))throw Error("weighted H "+H+" "+k);
}

```
