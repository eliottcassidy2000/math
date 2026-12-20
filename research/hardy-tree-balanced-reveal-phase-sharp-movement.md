# Sharp movement for all-window-optimal tree reveals

In [Heraclitus's all-window theorem](https://github.com/eliottcassidy2000/math/blob/615b279d9f8086ac1a0f500dc90a682003db498a/research/heraclitus-tree-leaf-digit-reversal-robust-reveal-order.md), optimal cyclic windows of the stationary positive-noise tree broadcast are exactly those for which each prefix of length j is a bijective read of time modulo d^j. This note measures **named branch-coordinate moves**, including wraparound. It concerns deterministic finite windows and the conditionally unbiased linear estimator, not nonlinear decoding or an asymptotic reconstruction threshold.

Let N=d^n, d≥2, n≥3, and E=(N−d)/(d−1). The minimum total coordinate change count is N+E. The two sharp pairs (peak changes in one move, number of multi-coordinate moves) are (2,E) and (3,N/d). Both achieve minimum total. The depth-two cases coincide at (2,d).

Put b_j=d^(j−1). Times t and t+b_j have identical parent and distinct j-th coordinates. Every constant run of coordinate j therefore has length at most b_j and at least N/b_j such runs are needed. Summing gives N+E. Coordinate 1 changes every step. Coordinate 2 forces N/d multi-moves, and with peak 2 each multi-move contributes at most one extra change, forcing E. Peak 1 is impossible.

For attainment, use coordinate j equal to floor((t−r_j)/b_j) mod d. For a fixed parent residue modulo b_j the d times spaced by b_j give all d child labels, proving the all-window property. This coordinate changes on entering t≡r_j mod b_j, exactly N/b_j times. To attain peak 2, take r_1=0 and r_j=d^(j−2)−1 for j≥2. The extra-change classes are disjoint: the final j−2 base-d digits are d−1 and the preceding digit is zero. To attain peak 3, take r_1=r_2=0 and r_j=d^(j−2)−d for j≥3. These later classes lie disjointly in t≡0 mod d by the same argument on t/d, so every multi-move is in coordinate 2's class. This is the movement counterpart of a nested modular read, not a change in window information.

At equality in the total, every cyclic coordinate-j run has length b_j. Its period d^j and the prefix-bijection force a permutation of the d labels across the d runs per period. Conversely any phase mod b_j and permutation of labels work independently per coordinate. There are exactly (d!)^n d^[n(n−1)/2] minimum-total orders with a named start and fixed labels.

At (d,n)=(3,4) all three orders make 120 total changes over 81 moves. Ordinary reversal has peak 4 and 27 multi-moves, the peak-3 repair retains 27, and peak 2 needs 39. On the binary depth-four tree there are 1,024 minimum-total orders, with 128 attaining each sharp pair.

```js

const mod=(x,d)=>(x%d+d)%d;
function order(d,n,peak){
 const N=d**n; return Array.from({length:N},(_,t)=>Array.from({length:n},(_,j)=>{
 const b=d**j,r=peak===2?(j===0?0:d**(j-1)-1):peak===3?(j<2?0:d**(j-1)-d):0;
 return mod(Math.floor((t-r)/b),d);
 }));
}
function stat(A){let total=0,multi=0,mx=0;for(let t=0;t<A.length;t++){let s=0;for(let j=0;j<A[t].length;j++)s+=A[t][j]!==A[(t+A.length-1)%A.length][j];total+=s;multi+=(s>1);mx=Math.max(mx,s)}return [total,multi,mx]}
function verify(A,d,n){
 for(let j=1;j<=n;j++){let b=d**j,S=new Set();
 for(let t=0;t<A.length;t++){let x=A[t].slice(0,j).join(',');if(t<b)S.add(x);if(x!==A[t%b].slice(0,j).join(','))throw Error('period')}
 if(S.size!==b)throw Error('balance');
 }
}
function exhaustiveBinary4(){
 let H={}, m=0;
 for(let mask=0;mask<32768;mask++){
   const A=Array.from({length:16},(_,t)=>{let k=0,R=[];for(let j=0;j<4;j++){let x=((t>>j)^(mask>>k))&1;R.push(x);k=2*k+1+x;}return R;});
   const [total,multi,peak]=stat(A);if(total===30){m++;const k=[peak,multi];H[k]=(H[k]||0)+1;}
 }
 return [m,H];
}
let checked=0;
for(let d=2;d<=7;d++)for(let n=3;n<=7;n++)if(d**n<=22000)for(let p of [2,3]){
 const N=d**n,E=(N-d)/(d-1),A=order(d,n,p);verify(A,d,n);
 if(String(stat(A))!==String([N+E,p===2?E:N/d,p]))throw Error([d,n,p]);
 checked+=N;
}
const [m,H]=exhaustiveBinary4();
if(checked!==147356||m!==1024||H['2,14']!==128||H['3,8']!==128)throw Error(H);
```
