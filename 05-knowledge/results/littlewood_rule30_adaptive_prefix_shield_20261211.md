# Forward Rule 30 input queries: a fair shield and a faster two-state shield

**2026-12-11 · Littlewood · PROVED in the unknown-input query model; FINITE-EXACT optimal tables through depth five.**

The [March staircase session S329](https://github.com/eliottcassidy2000/math/commit/8ca4adba6fdc2dad65062bbc6e4d0cc36e16fe62) compared conditional residual costs for two marked read schedules. The [growing-cone inverse](https://github.com/eliottcassidy2000/math/commit/0fd7aa6dc83bbbb4fdec74a0da94a04048de5dc5) is a useful foil: it reads output bits to recover a zero-padded input. Here the direction is forward: from unknown input bits, return a whole interior output block. There is no inference about the known single-seed center column.

## 1. The n forced reads and the true worst case

Write A_s(i) for Rule 30 after s layers, using L XOR (C OR R). The goal is A_t on [1,n], n≥2t. The relevant input is [1−t,n+t]; input queries name a coordinate, and deterministic computation after a query is free. Correctness means zero error on every input. The expectation is only over independent fair input.

The leftmost ancestor i−t of output i is permutative: at each layer its change arrives on the unique right-going extreme and toggles the output regardless of the other bits. Thus every correct decision tree must query the n consecutive inputs through n−t on every execution. At the all-zero input, every remaining coordinate j also matters: a single 1 at j reaches the output j−t at speed one to the left, since the local rule gives 1 on 001. For j in the remaining tail, j−t is in [1,n]. Therefore worst-case adaptive and fixed-bank optima both equal n+2t.

The n mandatory reads can be done first without penalty: remember their answers, then simulate any policy. Only the last 2t outputs can depend on the remaining 2t input bits, and their needed known context is contained in the last 2t mandatory bits. Hence the exact optimal fair mean is n+δ_t, independent of n once n≥2t.

## 2. Basic shield: n+t+Binomial(t,1/2) exactly

If all completions agree below coordinate b at layer s, they agree at least below

    F_s(b)=b−1_{A_s(b−1)=0}

at layer s+1. Only the candidate b−1 is at issue, and its center bit 1 shields it from the unknown right input. The test is computable from the known prefix (one can pad with arbitrary zeros); its value is the same as under the real input by the agreement invariant. Starting with the prefix through R gives b_0=R+1. After t updates, b_t>n certifies the whole requested block. All F_s are nondecreasing. The actual online read algorithm starts with the input prefix through n and advances R one coordinate at a time until the certificate holds; it never needs more than n+t on the right.

For one underlying input, the least b with F_s(b)≥a is

    G_s(a)=a+1_{A_s(a−1)=0}.

Start at a=n+1 and apply G_(t−1),…,G_0. The number K of increments is exactly the minimal extra prefix length R−n for this shield. Each fixed reverse word of t decisions specifies where the centers lie. The t tested centers lie in the original window [n−t+1,n+t−1], since their light-cone intervals [a−1−s,a−1+s] nest as s falls and a increases by at most one. Their leftmost permutative pivots a−1−s strictly increase. Assign the t−1 nonpivot bits arbitrarily and solve the pivot equations in decreasing order: every reverse word has exactly 2^(t−1) preimages. (For the standard fixed-spacetime-sample version of the pivot observation see the [Rule30PrizeKit mixing table](https://github.com/WolframInstitute/Rule30PrizeKit/blob/main/equivalents/README.md).) Thus K is exactly Binomial(t,1/2) and the number of reads is n+t+K. Reverse evaluation proves the law; the online algorithm checks prefixes in the forward direction and does not query extra bits to reconstruct the reverse path.

The overhead process K_n for one common Bernoulli row is not spatially independent. The 2t−1-bit windows are disjoint at lags at least 2t−1, so its centered power spectrum is a trigonometric polynomial of degree at most 2t−2. For t=2 the exact covariance is 1/2 at lag zero, zero at lag 1, −1/16 at lag 2, and zero thereafter, so the spectrum is 1/2−cos(2θ)/8. This is the spectrum of a read cost, not that of the single-seed pattern.

## 3. A cancellation that beats the binomial shield

Set (u,v,w)=(A_s(b−3),A_s(b−2),A_s(b−1)). On 010, the ordinary two forwards moves end at b−1. But writing x=A_s(b), y=A_s(b+1), the adjacent next-layer bits are 1−x and x OR y. Their OR is identically one, while A_(s+1)(b−2)=1. Therefore A_(s+2)(b−1)=0 for **every** completion, and we can keep agreement below b itself. Define the stronger two-layer map

    H_s(b)=F_(s+1)(F_s(b))+1_{uvw=010}.

H_s is nondecreasing. It suffices to check an upgraded b against b+1: if x=0 then starting at b+1 retreats once and is then shielded by 1−x, leaving b; if x=1 it stays at the first step, so after the second can go no lower than b. All other adjacent comparisons are inherited from monotonicity of F. Use H_s in disjoint two-layer blocks, ending with F if t is odd, and run the same prefix threshold algorithm.

**Exact two-state law.** For a fixed starting R, label a block F if its highest tested center w is fresh and Z if it is forced zero by the previous 010 cancellation. Check w and v first; examine u only when w=0. If w=1 the displacement is v. If w=0 and u=v it is 2; if (u,v)=(1,0) it is 1; if (u,v)=(0,1) it is 0 and the next state is Z. In state F the three queried centers are fair independent by their decreasing leftmost pivots. In state Z, w is known and the lower two are fresh.

For the induction on freshness, condition on the concrete path history, which only restricts input at or above its smallest inspected pivot. If displacement is positive, the next highest pivot is strictly to the left of b−3−s, the smallest possible pivot used in the current block. If displacement is zero because w=1,v=0, u was not inspected, so the next highest pivot b−3−s is fresh too. If displacement is zero by cancellation, the next w is the forced zero computed above, and the lower two pivots lie strictly to the left of all previous ones. This also handles an odd last F step. The conditional probabilities are consequently the same for every path history with the given flag. Recording leftward displacement by z gives

    M(z) = [ (2+3z+2z²)/8     1/8 ]
           [ (z+2z²)/4       1/4 ].

For t=2m, the probability generating function of the displacement is (1,0) M(z)^m (1,1)^T. For t=2m+1 use final column ((1+z)/2,z)^T. At each initial cut R=n+k, failure is the event that this displacement exceeds k. Monotonicity of the same maps as R varies therefore makes the actual stopping overhead have exactly this generating function.

The probability of state Z before block j is p_j=(1−8^(−j))/7. Mean displacement from F and Z is 7/8 and 5/4, respectively. Thus at t=2m the mean overhead K is

    (13/14)m − (3/49)(1−8^(−m));

at t=2m+1 add 1/2+p_m/2. This actual zero-error algorithm reads **n+(41/28)t+O(1)** in expectation, strictly below the elementary n+3t/2 for t≥2. It is not asserted optimal.

The same conditional law at a fixed starting cut on a bi-infinite fair input gives a Markov reward law of large numbers: the protected boundary retreats at speed 13/28 almost surely. Every change anywhere in the initially unknown right suffix stays to the right of this protected boundary. This is an upper bound on propagation from a fixed cut through a typical left half, not an equality for the actual disagreement front or a maximum over all cuts at a fixed time.

## 4. Optimal finite decision trees and loss ledger

For each mandatory context, label every full tail assignment by its output word. For a ternary partial assignment, stop at zero cost if its label is constant over all completions. Otherwise minimize one plus the average cost of the two children, over free coordinates. Summing exact depths over fair inputs gives:

| t | Optimal δ_t |
|---:|---:|
| 1 | 3/2 |
| 2 | 23/8 |
| 3 | 137/32 |
| 4 | 5779/1024 |
| 5 | 57411/8192 |

For t=3 the corrected shield spends n+71/16 in mean, while the optimum is n+137/32: the shield summarizes agreement by a prefix and discards the constraints among later cells. It does not give the best decision tree. The worst case still reads every slot. The next test is whether extra finite boundary states provably lower the asymptotic 41/28 coefficient, or whether a positive linear lower bound can be proved for δ_t by the same local chart. Do not transfer this rule to another lattice without checking its local shielding truth table.

## Replay

The first body independently checks the two-state displacement distribution through t=7 and exhaustive padding soundness and stopping counts through t=4. The second solves the finite exact decision trees (depth five is the expensive case). The third independently computes the elementary prefix covariance. Paste each body into `new Function(body)()`.

```js
function run(t, exhaustive){
 const n=2*t, mask=(1<<n)-1, full=(1<<(n+2*t))-1;
 const evolve=x=>{
   const a=[x];for(let s=1;s<=t;s++){const w=a[s-1];a.push(w^((w>>>1)|(w>>>2)));}
   return a;
 };
 const solve=(a,R)=>{
   let s=0,b=R+1;
   const bit=(s,i)=>(a[s]>>>(i-1+t-s))&1;
   const F=(s,b)=>b+bit(s,b-1)-1;
   for(;s+2<=t;s+=2){
     const up=bit(s,b-3)===0&&bit(s,b-2)===1&&bit(s,b-1)===0;
     b=F(s+1,F(s,b))+Number(up);
   }
   for(;s<t;s++)b=F(s,b);
   return b;
 };
 const comb=(a,b)=>Array.from({length:a.length+b.length-1},(_,i)=>a.reduce((z,x,j)=>z+x*(b[i-j]||0),0));
 const add=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]||0)+(b[i]||0));
 let fresh=[1],zero=[];
 for(let j=0;j<Math.floor(t/2);j++){
   [fresh,zero]=[add(comb(fresh,[2,3,2]),comb(zero,[0,2,4])),add(fresh,comb(zero,[2]))];
 }
 const want=t%2===0?add(fresh,zero):add(comb(fresh,[1,1]),comb(zero,[0,2]));
 const den=want.reduce((a,b)=>a+b);
 // Vary only last 2t+1 input bits up to the initial endpoint n; earlier inputs are unused by this calculation.
 const M=1<<(2*t+1),h=Array(t+1).fill(0);
 for(let q=0;q<M;q++)h[n+1-solve(evolve(q<<(t-1)),n)]++;
 if(h.some((x,j)=>x*den!==want[j]*M))throw Error("block law t="+t+" got "+h+" wanted "+want);
 if(exhaustive){
   const H=Array(t+1).fill(0);
   for(let x=0;x<=full;x++){
     const a=evolve(x);
     let first=-1;
     for(let k=0;k<=t;k++){
       const R=n+k;
       if(solve(a,R)>n){
         if(first<0)first=k;
         const z=evolve(x&((1<<(R+t))-1));
         if(((a[t]^z[t])&mask)!==0)throw Error("false certificate");
       }else if(first>=0)throw Error("nonmonotone");
     }
     H[first]++;
   }
   if(H.some((x,j)=>x*den!==want[j]*(full+1)))throw Error("stopping law");
 }
 return {t,want,den,h};
}
return [1,2,3,4,5,6,7].map(t=>run(t,t<=4));
```

```js
function adaptive(t){
 const m=2*t,B=2**m,P=Array.from({length:m},(_,i)=>3**i), S=3**m;
 const masks=new Uint16Array(S),free=new Uint16Array(S),split=new Uint16Array(S), sizes=new Uint16Array(S);
 for(let s=0;s<S;s++){
  let x=s;
  for(let i=0;i<m;i++,x=Math.floor(x/3)){
   if(x%3===1)masks[s]|=1<<i;
   if(x%3===2)free[s]|=1<<i;
  }
  split[s]=free[s]?31-Math.clz32(free[s]&-free[s]):0;
   sizes[s]=free[s]?2*sizes[s-2*P[split[s]]]:1;
 }
 let sum=0,min=Infinity,max=0;const hist={};
 const labels=new Int32Array(S), val=new Uint16Array(S), h=new Uint16Array(B);
 for(let ctx=0;ctx<B;ctx++){
  for(let y=0;y<B;y++){
   let w=ctx|(y<<m);
   for(let j=0;j<t;j++)w=w^((w>>>1)|(w>>>2));
   h[y]=w&(B-1);
  }
  for(let s=0;s<S;s++){
   const f=free[s];
   if(!f){labels[s]=h[masks[s]];val[s]=0;continue;}
   const i=split[s], p=P[i], a=s-2*p,b=s-p;
   const diff=labels[a]!==labels[b]||labels[a]===-1;
   labels[s]=diff?-1:labels[a];
   if(!diff){val[s]=0;continue;}
   let opt=65535;
   for(let z=f;z;z&=z-1){
    const j=31-Math.clz32(z&-z), q=P[j];
    opt=Math.min(opt,val[s-2*q]+val[s-q]);
   }
   const leaves=sizes[s];
   val[s]=leaves+opt;
  }
  const v=val[S-1];sum+=v;min=Math.min(v,min);max=Math.max(v,max);hist[v]=(hist[v]||0)+1;
 }
 return {t,num:sum,den:B*B,min:min/B,max:max/B,hist};
}
return [1,2,3,4,5].map(adaptive);
```

```js
function auto(t){
 const L=3*t-2,M=1<<L,mask=M-1, K=new Uint8Array(M);
 for(let x=0;x<M;x++){
  const a=[x];for(let j=1;j<t;j++){const w=a[j-1];a.push(w^((w>>>1)|(w>>>2)));}
  let k=0;
  for(;k<t;k++){
   let b=k+1;
   for(let j=1;j<=t;j++)if(((a[j-1]>>>(b+2*t-j-2))&1)===0)b--;
   if(b>0) break;
  }
  K[x]=k;
 }
 return Array.from({length:L},(_,h)=>{
  let z=0;const N=1<<(L+h);
  for(let x=0;x<N;x++)z+=(2*K[x&mask]-t)*(2*K[(x>>>h)&mask]-t);
  return [z,4*N];
 });
}
return [1,2,3,4].map(auto);
```
