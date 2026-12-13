# Price mixed-parity Rule 30 banks on their alternating fiber

Use the [exact registered-bank distance](rule30_multicolumn_optimal_registered_read_banks_20261213.md) for the two pure unknown-phase carriers. Use [Hardy's integral single-parity cycle cover](hardy_rule30_single_parity_cycle_cover_20261213.md) when only one physical sign is available. Here either parity can be available at any register, but at a given register a bank may **not** take both. Prices and per-sign availability are arbitrary, and a bank must use exactly N distinct cells. This is a solver for the marked eight-register observation model, not generic Rule 30 prediction.

Let d_i be the signed register count, D=Σd_i, e_i=d_i+d_(i+1) cyclically, h the required cross-distance, and B=N−2h≥0 the extra size above the information bound. By pair freedom N=Σ|d_i|. The marked test is precisely |2e_i−D|≤B for each i.

**Result.** At fixed N and h, after sorting prices, exact cheapest-bank selection requires O((B+1)^7 log(N+2)) arithmetic comparisons on cost prefixes, independent of the number of possible banks. It allows negative prices. It also gives an explicit fiber and its attainable cardinalities for each marked adjacent-sum pattern; each is the union of at most nine progressions when the cardinality is allowed to vary. Compare the [archived alternating kernel in a different signed cut problem](https://github.com/eliottcassidy2000/math/commit/49f8d28d1b500bbc4fe5dd2dac21e3884706ce79); the shared move is to isolate the one to be restored, not to identify the two observational models.

## The mask stage: seven bounded knobs

The even-indexed e_i sum to D, as do the odd-indexed e_i. Hence summing the four signed reads in either class gives −2D and |D|≤2B. Also D≡N mod 2. Enumerate those O(B+1) values of D. Each e_i lies in the integer interval [(D−B)/2,(D+B)/2] rounded inward. Choose three e_i in each index-parity class; in each class the fourth is forced by its sum D. This gives O((B+1)^7) patterns and no dynamic programming on total counts.

## The price stage: one integer and an eight-point absolute deviation

Fix a retained pattern. Set c_0=0 and c_(i+1)=e_i−c_i. Then every solution has
```
d_i = (−1)^i x+c_i = (−1)^i(x−r_i),   r_i=−(−1)^i c_i.
```
The parity sums imply c_8=0, so there is no extra cyclic constraint. Availability −A_i^-≤d_i≤A_i^+ is exactly an interval constraint on x. Also |x|≤N since d_0=x. On the intersection of these intervals the cardinality is M(x)=Σ|x−r_i|. Split the integer interval at the r_i into at most nine pieces, allowing shared endpoints. On each piece M is integral affine. Its image over the integer arguments is an arithmetic progression, and solving M=N gives either one integer, a plateau interval, or no point at all. In particular the fiber does not have to be searched across N possible signed counts. At a zero count, the parity side of that slot is unused and needs no tie-breaking convention.

A signed count d_i determines the cheapest physical choice: take the |d_i| least expensive available cells on its assigned side. On a piece each chosen side stays fixed wherever its count is positive, and |d_i| is integral affine with slope ±1. Prefix prices of sorted lists are discretely convex, even when initial prices are negative. Their composition with that affine count is discretely convex, so their sum is, too. On a plateau of M, binary search the first nonnegative consecutive cost difference, or take the endpoint if it never becomes nonnegative. Singletons are evaluated directly. The selected counts give the actual bank by taking the chosen prefixes. This proves the runtime including arbitrary capacities and signs. It can be used over a window of B values by repeating the solver, but does not claim an algorithm independent of the width of that window.

**What this buys:** the mixed palette loses Hardy's single-parity multicover, but near the size optimum the only unbounded coordinate is one alternating integer. The one-register-pair hidden kernel is not an obstruction to exact weighted pricing once this coordinate is retained. Keeping the signs mixed is necessary, for example for the optimal pair-free alternating-run families in the prior distance note.

## Replay (1600 price/size instances)

```js
const sum=a=>a.reduce((s,z)=>s+z,0);
function brute(C,N,h){
 let m=Infinity,d=[];
 function f(i,n,v){
  if(n>N)return;
  if(i===8){if(n===N&&d.every((z,j)=>Math.abs(2*(z+d[(j+1)%8])-sum(d))<=N-2*h))m=Math.min(m,v);return;}
  for(let z=0;z<C[i][0].length;z++){d[i]=z;f(i+1,n+z,v+C[i][0][z]);}
  for(let z=1;z<C[i][1].length;z++){d[i]=-z;f(i+1,n+z,v+C[i][1][z]);}
 }
 f(0,0,0);return m;
}
function fast(C,N,h){
 const B=N-2*h;if(B<0)return Infinity;
 let best=Infinity,e=Array(8).fill(0);
 function one(){
  const r=[];let c=0,L=-N,H=N;
  for(let i=0;i<8;i++){let s=i%2?-1:1,R=-s*c;r.push(R);c=e[i]-c;
    L=Math.max(L,R-(C[i][s===1?1:0].length-1));
    H=Math.min(H,R+(C[i][s===1?0:1].length-1));
  }
  if(c!==0)throw Error("cycle");
  if(L>H)return;
  const stops=[L,...r.filter(x=>L<x&&x<H).sort((a,b)=>a-b),H];
  const M=x=>sum(r.map(t=>Math.abs(x-t)));
  const cost=x=>sum(r.map((t,i)=>{const d=(i%2?-1:1)*(x-t);return C[i][+(d<0)][Math.abs(d)]}));
  for(let j=0;j+1<stops.length;j++){
    let a=stops[j],b=stops[j+1],v=M(a),w=M(b);
    if(a===b||v===w){if(v!==N)continue;
      while(a<b){const x=Math.floor((a+b)/2);if(cost(x+1)<cost(x))a=x+1;else b=x;}
      best=Math.min(best,cost(a));
    }else{
      const x=a+(N-v)*(b-a)/(w-v);
      if(Number.isInteger(x)&&a<=x&&x<=b)best=Math.min(best,cost(x));
    }
  }
 }
 for(let D=-2*B;D<=2*B;D++)if((D-N)%2===0){
   const lo=Math.ceil((D-B)/2),hi=Math.floor((D+B)/2);
   const visit=(j,t0,t1)=>{
     if(j===8){one();return;}
     if(j>=6){const x=D-(j%2?t1:t0);if(lo<=x&&x<=hi){e[j]=x;visit(j+1,t0,t1);}return;}
     for(let x=lo;x<=hi;x++){e[j]=x;visit(j+1,t0+(j%2?0:x),t1+(j%2?x:0));}
   };
   visit(0,0,0);
 }
 return best;
}
let seed=8141;const rand=()=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>18);
const pref=a=>a.sort((x,y)=>x-y).reduce((p,x)=>(p.push(p.at(-1)+x),p),[0]);
let checks=0;
for(let t=0;t<100;t++){
 const C=Array.from({length:8},()=>[0,1].map(()=>pref(Array.from({length:rand()%3},()=>rand()%23-11))));
 for(let h=1;h<=4;h++)for(let B=0;B<=3;B++){const N=2*h+B;if(brute(C,N,h)!==fast(C,N,h))throw Error([t,N,h]);checks++;}
}
console.log(checks);
```
