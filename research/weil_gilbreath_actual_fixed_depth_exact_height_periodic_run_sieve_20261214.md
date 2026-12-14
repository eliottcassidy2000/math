# Arbitrary fixed height periods are sparse in actual Gilbreath rows

Fix d,k≥1 and ε>0. Row zero is the odd-prime half-gap row. In an interval (x,x+H] with X≤x≤2X, X^ε≤H≤X, count starts of k **adjacent** row-d entries whose entire generating prime window lies in the interval. No maximum-gap estimate is assumed.

* For each integer m≥2, the number of such k-blocks consisting entirely of positive multiples of m is O_(d,k,ε)((H/log X) m^(−k/(d+k+1))). Including zero cells gives the same bound with m replaced by min(m,log X).
* For 0≤P<k, prescribe all k heights when P=0. For P≥1 instead ask for a k-block periodic with period P, allowing the P height values to be arbitrary and even to vary by block. The count is O_(d,k,ε)((H/log X)(log X)^(−(k−P)/(d+P+1))). In particular at fixed positive depth and fixed height period P, a run wholly in such a window is O_(d,P,ε,A)(H/(log X)^A) for **every fixed A**. This is an exact integer-height period, not a modular color period.

The result concerns all height shapes at once, not translates of a fixed polynomial. [Shannon's independent joint divisibility note](https://github.com/eliottcassidy2000/math/blob/89125c95949668af60084c870aca7a1992f313dc/research/gilbreath_actual_prime_fixed_depth_joint_divisibility_sieve_20261214.md) derives the arbitrary per-coordinate divisibility version in parallel; the additional point here is that the repeated block can have *P unknown heights*, with every P-dimensional shape counted at once. Fixed small odd moduli do not give a vanishing bound from the first item, and the estimates are not uniform in growing d or k.

## The overlap of the k cones gives k triangular constraints

Cut away any block containing a gap above B=ceil(L log X). By total physical length this costs O_(d,k)(H/B) starts. The union of the remaining k cones uses d+k gap variables 1≤g_j≤B, not k(d+1). Freeze the comparison signs jointly, allowing arbitrary sign conventions at ties. The k affine-linear height forms are actually homogeneous. Form i uses g_i,...,g_(i+d), has coefficient sum zero, and has coefficient ±1 of g_(i+d) (the sole right boundary path). Thus after choosing g_0,...,g_(d−1), the k readouts determine the other k gaps successively even over Z/m, with no division beyond ±1.

Write g_j=u+v_j with v_0=0. Fix the first d−1 shape coordinates, in O_(d,k)(B^(d−1)) ways. The same triangular inverse with g_0=0 determines all later shape coordinates from the k exact output heights, since shifting u changes none of the reads. Every output is between 0 and B (each difference of nonnegative entries stays at most the previous maximum). So for positive multiples there are at most floor(B/m)^k possible exact vectors; including zero gives (1+floor(B/m))^k. For prescribed readings there is only one vector, and for arbitrary period P at most (B+1)^P.

## Sieve each joint shape along its common increment

There are d+k+1 prime positions. For a fixed shape the difference of any two named offsets is a positive affine function of u on its allowed interval, with nonzero slope, and remains O_(d,k)(B). Apply verbatim the [dimension-k prime-tuple sieve and common-increment averaging argument](https://github.com/eliottcassidy2000/math/blob/283effad212caf607bceb704153684786978caa8/research/weil_gilbreath_fixed_depth_uniform_large_modulus_divisibility_sieve_20261214.md), now with tuple dimension d+k+1. The power of the logarithm is for distinct prime forms of this dimension; all coincidences of offsets mod a small prime are in the averaged product. Explicitly the uniform sieve bound for one u is H/(log X)^(d+k+1) times a product over prime-offset pairs of F(|difference|), where F(n)=∏_(q|n)(1+C/q), C fixed for this dimension. Summing all u costs O_(d,k)(B) by Hölder and the bounded divisor moments of F on an interval of integers of length O(B). Small fixed primes can be omitted from the sieve by changing constants. A finite union over sign assignments gives the true folds, without assuming the sign choices independent or anything about their prime distribution.

For positive multiples this yields

    ≪ H/B + H B^(d+k)/(m^k (log X)^(d+k+1)).

Take L=m^(k/(d+k+1)). For all multiples use (1+B/m)^k in place of (B/m)^k and take L=min(m,log X)^(k/(d+k+1)); since B≥log X the rounded count is O_k((B/min(m,log X))^k). For the period-P count (including the designated vector at P=0) the bound is

    ≪ H/B + H B^(d+P)/(log X)^(d+k+1).

Take L=(log X)^((k−P)/(d+P+1)). For a consecutive periodic run of ℓ≥k, all ℓ−k+1 sub-blocks are counted; choosing k large but fixed in terms of d,P,A gives the arbitrary log power (absorbing the constant k since H≥X^ε). The same argument bounds a run of positive multiples by k−1 plus its count.

In particular, let the run start at an odd prime x∈[X,2X] (include the left endpoint, costing at most one additional starting window). Use [Guth–Maynard, Corollary 1.3](https://arxiv.org/html/2405.20552v2) to get ≫H/log X primes with H=X^(17/30+ε), for small fixed ε>0, adjusting its margin slightly when x exceeds X. If a periodic run extends through the whole window, there would be ≫H/log X matching k-blocks, contrary to the sieve estimate with A>1. So the run ends inside the window, and its length is O_(d,P,ε,A)(X^(17/30+ε)/log^A X) uniformly in the starting prime. With H=X^(2/15+ε), Corollary 1.4 gives the same argument outside O_ε(X exp(−(log X)^(1/4))) bad integer starts, hence also for almost all prime starts. These are power-scale upper bounds on exact periodic heights; they do not imply the polylogarithmic color-run goal.

## Relation to previous mechanisms

* [Odd-place curvature strata](https://github.com/eliottcassidy2000/math/blob/869fa612aa9e6e647e74b4078666081f40daea67/research/gilbreath_odd_prime_row_curvature_period_veto_20261214.md) show why one Pascal sign choice is insufficient. The triangular pivots are identical in size on every physical sign chamber.
* [Larger-sieve polynomial packet starts](https://github.com/eliottcassidy2000/math/blob/d8d5fb5981479f1df2021e646e9d41d9f70901b0/research/heraclitus_polynomial_prime_packet_larger_sieve_start_bound_20261214.md) retain a single shape. Here changing the common gap averages the arithmetic obstruction and the triangular system counts all shapes at once.
* [Hardy's period-two quadratic wheel](https://github.com/eliottcassidy2000/math/blob/1aee9a774f94d50b486275830ec65379fcb0097d/research/hardy_gilbreath_period_two_quadratic_wheel_proper_positive_runs_20261214.md) has arbitrarily long admissible templates and finite actual examples. A density bound across all real starts is compatible with either and does not assign a maximum polynomial-template length.

## Exact pivot checks and prime replay

```js
function apexForm(g,depth){
 let n=g.length, vals=g.slice(),forms=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j)));
 for(let r=0;r<depth;r++){
  let t=[],ff=[];
  for(let i=0;i+1<vals.length;i++){
   const e=vals[i+1]>=vals[i]?1:-1;t.push(e*(vals[i+1]-vals[i]));
   ff.push(forms[i+1].map((a,j)=>e*(a-forms[i][j])));
  } vals=t;forms=ff;
 }return {vals,forms};
}
function audit(){
 let seed=1123,ct=0;const rnd=()=>seed=(Math.imul(seed,1664525)+1013904223)>>>0;
 for(let d=1;d<=7;d++)for(let k=1;k<=9;k++)for(let a=0;a<160;a++){
   const g=Array.from({length:d+k},()=>1+rnd()%41), {vals,forms}=apexForm(g,d),h=g.slice(0,d);
   for(let i=0;i<k;i++){
    let f=forms[i];
    if(f.reduce((a,b)=>a+b,0)||Math.abs(f[i+d])!==1||f.some((v,j)=>v&&(j<i||j>i+d)))throw Error("pivot");
    h.push((vals[i]-h.reduce((z,x,j)=>z+x*f[j],0))*f[i+d]);
   }
   if(h.join()!==g.join())throw Error("inverse");ct++;
 }return ct;
}
function actual(x,H,d,k,m){
 const z=new Uint8Array(x+H+1),p=[];
 for(let a=2;a*a<z.length;a++)if(!z[a])for(let b=a*a;b<z.length;b+=a)z[b]=1;
 for(let a=x+1;a<z.length;a++)if(!z[a])p.push(a);
 let g=p.slice(1).map((p1,i)=>(p1-p[i])/2);for(let i=0;i<d;i++)g=g.slice(1).map((h,j)=>Math.abs(h-g[j]));
 let positive=0,div=0,fixed=0,constant=0;
 for(let i=0;i+k<=g.length;i++){let h=g.slice(i,i+k);
   if(h.every(x=>x%m===0)){div++;if(h.every(x=>x>0))positive++;}
   if(h.every(x=>x===0))fixed++;
   if(h.every(x=>x===h[0]))constant++;
 }return {d,k,m,positions:g.length-k+1,positive,div,fixed,constant};
}
console.log(audit()); // 10,080 overlapping windows
for(const d of [1,2,4])for(const k of [2,4])console.log(actual(1000000,32768,d,k,3));
```
