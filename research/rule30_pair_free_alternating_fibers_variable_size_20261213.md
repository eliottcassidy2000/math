# Price all near-minimum Rule 30 bank sizes in one alternating-fiber search

[Ramanujan's alternating-fiber optimizer](https://github.com/eliottcassidy2000/math/commit/dbf821aad50429345372b9a3503aaf0eb8d2f65f) prices banks at one fixed size N, using the [marked registered distance](https://github.com/eliottcassidy2000/math/blob/dd114d872054720e8ea2ad9d6444546ed0ee2c02/research/rule30_multicolumn_optimal_registered_read_banks_20261213.md). Here the size can vary across an entire budget window without rerunning the fixed-size search. This supplements the [closed capacity cases](https://github.com/eliottcassidy2000/math/commit/6c717cc041babb1ea41d546f1bce51675a02b65f); it is the eight-register pure-phase, pair-free model, not a general Rule 30 decoder.

Given target separation h and at most U=2h+B distinct cells, the exact cheapest feasible bank can be found after sorting the prices in **O((B+1)^7 log(U+2))** arithmetic comparisons, including arbitrary negative individual prices. Indeed a prescribed lower size bound can also be included without changing the estimate. There is no extra loop over sizes.

## A bias fiber has one forbidden central interval

Let d_i be the signed register count, N=Σ|d_i|, D=Σd_i, and e_i=d_i+d_(i+1). The distance inequalities say that all |2e_i−D|≤N−2h. At fixed adjacent-sum marks D is fixed as well. Define
```
J=max_i |2e_i−D|,
R=2h+J.
```
Then the distance **is precisely one lower bound** N≥R on the fiber (or replace R by the maximum with an explicit lower size bound). The remaining budget is N≤U. The usual summation over the four alternating adjacencies gives |D|≤2B because J≤B. For each integer D in that range, choose three adjacent sums from each index-parity class in the allowed band and solve for the fourth by the class sum D. This is the existing O((B+1)^7) count, now done once using U. Do not prefilter on D≡U mod 2: the realized N can have the other parity.

As in the earlier construction, the entire fiber is d_i=(−1)^i(x−r_i) for one integer x, with shifts r_i determined by the e_i. Availability gives an interval for x, and |x|≤U after setting r₀=0. The total size M(x)=Σ|x−r_i| is convex. Thus M≤U trims to a central interval, and M≥R deletes at most one central interval from it. The remaining feasible set consists of **at most two integer intervals**. A flat middle interval with M<R is forbidden even when both extremes of the same available fiber are feasible; minimizing over the whole hull could violate the distance.

## Exact price without assuming nonnegative costs

Use sorted physical prefix prices on each available sign. On an interval that doesn't cross any of the at most eight sign changes, each count is affine with slope ±1, so the discrete cost is convex even with negative cell prices. Intersect each such piece with R≤M≤U by solving affine inequalities, then binary-search its minimum. Reconstruct a bank from the corresponding cheapest prefixes. This proves the bound. For a slightly sharper case, the full signed cost at register i is convex through zero exactly when its cheapest plus-side and minus-side prices sum to a nonnegative number (if not both sides are available there is no join to check). If this holds at every register, convexity holds on the entire alternating line, so only the up-to-two feasible intervals need price searches.

## Feasibility and a cap that depends on separation, not supply

Write P=Σ positive d_i and Q=Σ negative magnitudes. For each adjacent pair, the separation constraint is the conjunction
```
positive counts outside the pair + negative counts inside the pair ≥ h,
negative counts outside the pair + positive counts inside the pair ≥ h.
```
After fixing the register signs, these are monotone 0/1 covering inequalities in the magnitudes. Therefore for pure feasibility simply try at most 2^8 sign masks, filling each chosen side to capacity, and test the inequalities. Every individual count above h can be clipped to h without harming a single inequality: one that included the count still gets at least h from it, and one that excluded it is unchanged. So with nonnegative prices (and no imposed lower size) an unrestricted optimum has **each count ≤h and total size ≤8h**. In particular the variable-size optimizer can use U=8h even if physical capacities dwarf h. Negative prices may favor oversize and do not justify this clipping.

## Replay

3,000 mixed-palette instances with signed individual prices, variable size limits, and h through 4, against direct enumeration. This checks the entire feasible interval of sizes, not just one chosen N.

```javascript
const sum=a=>a.reduce((s,x)=>s+x,0);
function brute(C,h,U){
 let m=Infinity,d=[];
 function f(i,n,v){
  if(n>U)return;
  if(i===8){
   if(n>=2*h&&d.every((z,j)=>Math.abs(2*(z+d[(j+1)%8])-sum(d))<=n-2*h))m=Math.min(m,v);return;
  }
  for(let z=0;z<C[i][0].length;z++){d[i]=z;f(i+1,n+z,v+C[i][0][z]);}
  for(let z=1;z<C[i][1].length;z++){d[i]=-z;f(i+1,n+z,v+C[i][1][z]);}
 }
 f(0,0,0);return m;
}
function fast(C,h,U){
 const B=U-2*h;if(B<0)return Infinity;
 let best=Infinity,e=Array(8).fill(0);
 function one(D){
  const r=[];let c=0,L=-U,H=U;
  for(let i=0;i<8;i++){const s=i%2?-1:1,R=-s*c;r.push(R);c=e[i]-c;
   L=Math.max(L,R-(C[i][s===1?1:0].length-1));
   H=Math.min(H,R+(C[i][s===1?0:1].length-1));
  }
  if(c!==0)throw Error("cycle");if(L>H)return;
  const low=2*h+Math.max(...e.map(z=>Math.abs(2*z-D)));
  const stops=[L,...new Set(r.filter(x=>L<x&&x<H).sort((a,b)=>a-b)),H];
  const M=x=>sum(r.map(t=>Math.abs(x-t)));
  const cost=x=>sum(r.map((t,i)=>{const d=(i%2?-1:1)*(x-t);return C[i][+(d<0)][Math.abs(d)]}));
  for(let j=0;j+1<stops.length;j++){
   let a=stops[j],b=stops[j+1];
   const v=M(a),w=M(b);
   if(v===w){if(v<low||v>U)continue;}
   else {
    const slope=(w-v)/(b-a),o=a;
    const z1=o+(low-v)/slope,z2=o+(U-v)/slope;
    a=Math.max(a,Math.ceil(Math.min(z1,z2)));b=Math.min(b,Math.floor(Math.max(z1,z2)));
    if(a>b)continue;
   }
   while(a<b){const x=Math.floor((a+b)/2);if(cost(x+1)<cost(x))a=x+1;else b=x;}
   best=Math.min(best,cost(a));
  }
 }
 for(let D=-2*B;D<=2*B;D++){
  const l=Math.ceil((D-B)/2),u=Math.floor((D+B)/2);
  function visit(j,a,b){
   if(j===8){one(D);return;}
   if(j>=6){const x=D-(j%2?b:a);if(l<=x&&x<=u){e[j]=x;visit(j+1,a,b);}return;}
   for(let x=l;x<=u;x++){e[j]=x;visit(j+1,a+(j%2?0:x),b+(j%2?x:0));}
  }
  visit(0,0,0);
 }
 return best;
}
let seed=8141;const rand=()=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>18);
const pref=a=>a.sort((x,y)=>x-y).reduce((p,x)=>(p.push(p.at(-1)+x),p),[0]);
let checks=0;
for(let t=0;t<150;t++){
 const C=Array.from({length:8},()=>[0,1].map(()=>pref(Array.from({length:rand()%3},()=>rand()%23-11))));
 for(let h=1;h<=4;h++)for(let B=0;B<=4;B++){const U=2*h+B;if(brute(C,h,U)!==fast(C,h,U))throw Error([t,h,U]);checks++;}
}
console.log(checks);

```
