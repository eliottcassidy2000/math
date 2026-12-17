# Sharp loss when lifting one Gilbreath parity cut

The [shifted-band decoder](https://github.com/eliottcassidy2000/math/blob/2aa55a8f71d58499f41f019a75d74c0ce55a0b97/research/gilbreath-shifted-dyadic-band-exact-weighted-decode.md) computes D_A, the minimum number of flips in the raw half-gap parity tape that make the right antidiagonal constant on depths [AP,QP). Allow either resulting color and put D_Q=0. Here P and Q are both powers of two. A single tape may have many different cut profiles. The following bound is pointwise, not a subtraction of two independently minimized distances.

**Sharp cut loss.** For each A with 1≤A<Q,
```
0 ≤ D_A−D_(A+1) ≤ P Q / 2^popcount(A) − 1.
```
For every P,Q,A the upper bound is attained by some binary tape, equivalently by some tape of increasing odd integers. For a prescribed color rather than either color, omit the −1 and the bound is again sharp. Neither statement asserts attainability on actual prime tapes.

## One new monomial, two cosets

Use the previous low Pascal inverse and fix a low lane. Write C_A for the evaluations on log₂Q binary digits of all Boolean polynomials whose monomial masks are less than A. The zero-band requirement is membership in C_A. Raising the cut adds just one monomial m_A, so C_(A+1) is the union of C_A and m_A+C_A. Let d be the minimum Hamming weight in this second coset. One can move from any point of the second coset to the first by adding a fixed word of weight d, so the drop in the input's distance to the allowed set is at most d by the triangle inequality. Any input in the second coset achieves the drop d. This also works in the metric that ignores one coordinate.

Compute d by splitting the largest address digit (write H=Q/2). For A<H every word in the coset repeats on the two halves, so d doubles the corresponding minimum at width H. For A≥H the two halves have the form (u,u XOR v), where u is arbitrary and v belongs to the corresponding monomial coset with mask A−H. For a fixed v the minimum weight is exactly wt(v): each nonzero coordinate of v costs one, and the others can cost zero. Width one starts at d=1. Counting the doubling steps gives d=Q/2^popcount(A).

In lane zero, either color is allowed exactly by ignoring the newest physical coordinate. The puncture reduces d by exactly one: digitwise translation b↦b XOR t preserves the highest monomial mask A, since expanding a translated monomial adds only proper submasks. Translate a minimum-weight word to put one of its nonzero coordinates at b=0. Deleting that coordinate costs one, and no puncture can save more. The other P−1 lanes are unpunctured. The decisions are independent once the common color is absorbed into the newest bit; summing gives the formula and its sharp witness. For a prescribed color, use the full metric; the affine shift for prescribed one does not change the maximum.

## All suffix cuts in one pass

The earlier weighted decoder picks one of the two folds per top bit of A. Retain both folds in the calculation tree to obtain D_0,…,D_(Q−1) simultaneously for a fixed cost table and lane, where D_0 in this auxiliary profile uses the same newest-bit convention. The first child uses equal values and the second optimizes over their XOR. At each level the sum of instance widths is Q, so the whole profile costs O(Q log Q) per lane and O(PQ log Q) overall. D_Q is set to zero. Unequal weights are allowed for the profile; the numerical sharp formula above is for unit weights. This is an amortized improvement over running the single-cut decoder separately Q times.

The key archive moves are [the invertible curried Pascal register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md), [retaining the first hidden mixed term](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md), and [charging a whole span rather than individual reads](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/adaptive-pivot-charging/README.md). The application of the [monomial-code chart](https://arxiv.org/abs/1601.06215) here uses the prefix order on masks, not a generic Reed–Muller degree cutoff.

## Maximum losses at actual endpoints through 1,000,000

P=256, Q=8. The observed column is the maximum of D_A−D_(A+1) evaluated on the **same** endpoint. For A=7 the next band is empty, so this is the maximum cost of the last block alone.

| A | Largest observed drop | First ending prime | Ties | Sharp all-tape bound |
|---:|---:|---:|---:|---:|
| 1 | 130 | 646,873 | 1 | 1,023 |
| 2 | 148 | 394,019 | 4 | 1,023 |
| 3 | 41 | 204,679 | 4 | 511 |
| 4 | 255 | 796,871 | 6 | 1,023 |
| 5 | 102 | 70,177 | 11 | 511 |
| 6 | 179 | 842,519 | 1 | 511 |
| 7 | 155 | 44,867 | 1 | 255 |

This tests differential edit cost on a finite prime prefix. A uniform estimate for long runs of parity or odd divisibility on the actual prime triangle still requires arithmetic information beyond the fold.

## JavaScript replay

```js
function profile(C0,C1,out,base=0){
 const H=C0.length/2;
 if(C0.length===1){out[base]=C0[0];return;}
 const E0=[],E1=[],X0=[],X1=[];
 for(let j=0;j<H;j++){
   const [a,b,c,d]=[C0[j],C1[j],C0[j+H],C1[j+H]];
   E0.push(a+c);E1.push(b+d);
   X0.push(Math.min(a+c,b+d));X1.push(Math.min(a+d,b+c));
 }
 profile(E0,E1,out,base);
 profile(X0,X1,out,base+H);
}
const pop=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
function bank(Q,free){
 return Array.from({length:1<<Q},(_,x)=>{
  const out=new Int32Array(Q+1);
  profile(Array.from({length:Q},(_,j)=>free&&!j?0:x>>j&1),
          Array.from({length:Q},(_,j)=>free&&!j?0:1-(x>>j&1)),out);
  return out;
 });
}
function verify(){
 let count=0;
 for(const Q of [2,4,8]){
  const N=1<<Q;
  const z=Array.from({length:N},(_,i)=>{let s=0;for(let t=0;t<Q;t++){let v=0;for(let j=0;j<=t;j++)if((j&t)===j)v^=i>>j&1;s|=v<<t;}return s;});
  for(const free of [false,true]){
   const C=bank(Q,free);
   for(let a=1;a<Q;a++){
    let M=0;
    for(let x=0;x<N;x++){
      let d=Q;
      for(let y=0;y<N;y++)if(z[y]>>a===0)d=Math.min(d,pop((x^y)&(free?N-2:N-1)));
      if(d!==C[x][a])throw Error([Q,a,x,free,d,C[x][a]]);
      M=Math.max(M,d-C[x][a+1]);count++;
    }
    if(M!==(Q>>pop(a))-Number(free))throw Error([Q,a,free,M]);
   }
  }
 }
 return count;
}
function census(B=1000000,P=256,Q=8){
 const c=new Uint8Array(B+1),g=[],end=[];let p=0;
 for(let i=2;i<=B;i++){if(c[i])continue;if(i*i<=B)for(let j=i*i;j<=B;j+=i)c[j]=1;
 if(i>2){if(p){g.push(((i-p)/2)&1);end.push(i);}p=i;}}
 const B0=bank(Q,true),B1=bank(Q,false);
 const out=Array.from({length:Q-1},(_,i)=>[i+1,-1,0,0]);
 for(let n=Q*P-1;n<g.length;n++){
  let D=new Int32Array(Q+1);
  for(let r=0;r<P;r++){let x=0;for(let b=0;b<Q;b++)x|=g[n-b*P-r]<<b;
   const h=(r?B1:B0)[x];for(let a=1;a<Q;a++)D[a]+=h[a];}
  for(let a=1;a<Q;a++){const row=out[a-1],d=D[a]-D[a+1];if(d>row[1]){row[1]=d;row[2]=end[n];row[3]=0;}if(d===row[1])row[3]++;}
 }
 return out;
}
if(verify()!==3688)throw Error("exhaustive tests");
const got=census();
if(String(got.map(row=>row[1]))!=="130,148,41,255,102,179,155")throw Error("prime census");
console.log(got); // A, maximum drop, first ending prime attaining it, count attaining it
```
