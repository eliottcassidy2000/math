# Periodic Gilbreath wall: the sharp large-height cooling rate

The [exact periodic wall clock census](https://github.com/eliottcassidy2000/math/commit/e114ab28ec5c4c70dddf5e03541a84cd2d6c84f3) determines the period after cooling, but cooling also needs the **minimum density of 1s** on a permitted binary driver. The [unit-wall rigidity](https://github.com/eliottcassidy2000/math/commit/5b170ee0cf7863d5eb301cf04ea44e3dbb92b305) distinguishes dyadic and nondyadic widths at the very last possible corner. The theorem here gives an exact large-cap slope, not just a one-tick saving, and works for every fixed nonzero periodic binary wall.

Number columns from the wall: x₀(t)=b(t), xⱼ(t+1)=|xⱼ(t)−xⱼ₋₁(t)|, 1≤j≤d. The initial heights are integers in [0,M], M≥2. Write T_d(M;b) for the worst time when the **entire** width-d interior has become binary, over all initial rows. Let δⱼ be the smallest density of ones of any admissible binary driver xⱼ₋₁ for column j, varying over all initial parities. Equivalently, minimize the period-normalized Hamming weight over tapes y solving Δ^(j−1)y=b, Δ=1+E the forward temporal difference over F₂. Let δ*=minⱼ δⱼ.

**Theorem (sharp slope).**
```text
T_d(M;b) = M/δ* + O_b,d(1).
```
For the constant unit wall, δ*=2^(−floor(log₂ d)), and in particular
```text
T_d(M;1) = 2^floor(log₂ d) · M + O(d²).
```
This gives slopes 2, 4, and 4 at widths 3, 6, and 7, rather than 3, 6, and 7. No such slope certifies a prime wall by itself.

## One marked route, and the true cost of following it

If b has period P and H=2^v₂(P), choose L=P·2^s with H·2^s≥H+d. This is a common period for every binary trajectory from its initial row: (E^P−1)Δ^j annihilates its j-th tape, and E^L−1=(E^P−1)^(2^s) is divisible by that annihilator in F₂[E]. Conversely the inner tapes of any solution to Δ^(j−1)y=b are its successive differences, thus can be launched from a binary inner row. No zero tape is an allowed driver because b is nonzero. Thus δ*>0. See [the primary-factor calculation](https://github.com/eliottcassidy2000/math/commit/e114ab28ec5c4c70dddf5e03541a84cd2d6c84f3) for a smaller possible clock in particular cases.

Suppose a cell is still orange at time t. Follow a larger **actual** parent backwards. Its height is at least the child's and the difference is exactly the sibling's height. The path never reaches the binary wall, and moving one column toward the wall can happen at most d−1 times. All other updates lie in at most d vertical segments. Along one such segment the lower bound on total sibling height is the number of ones in the sibling's parity tape, because an odd integer costs at least one. This is the same parity as the corresponding binary evolution even *before* actual cooling. A segment of length ℓ costs at least δ*(ℓ−(L−1)), by taking all its complete L-blocks. Thus an orange observation at t forces
```text
M−2 ≥ total paid ≥ δ* [t−(d−1)−d(L−1)].
```
This uses one path determined by the high parent and bounds every vertical segment, not a claim that arbitrary competing paths are independent. It is a geometry-specific refinement of the [parity toll certificate](https://github.com/eliottcassidy2000/math/commit/8dd8593a7355d954590f5319f6eb00bdfdf19125): the fixed-width wall permits only finitely many changes of direction.

For the matching lower bound launch a binary inner strip realizing δⱼ=δ*, set column j to M, and leave the other launches arbitrary. The tall cell cools on **exactly the (M−1)-st one** of its driver: until then its update is subtraction without reflection. Its retirement time is (M−1)/δ*+O(L), because that driver is periodic. This is why nonbinary inner excursions cannot improve the coefficient of M, despite changing finite-horizon schedules. For comparison, arbitrary nonperiodic walls with bounded zero runs still have the [exact pulse-budget criterion](https://github.com/eliottcassidy2000/math/commit/bb6f53306561dd2ea29529d715475401c6301139), which is a worst case over wall tapes, not a rate for a fixed tape.

## Unit wall: binary weight recursion

Write a(j) for the smallest density of a solution of Δ^(j−1)y=1. If j=q is a power of two, every solution is q-periodic and Δ^(q−1) is the sum of the q temporal shifts, so the word must have odd weight. One pulse gives a(q)=1/q.

Otherwise write j=q+s with q the largest power of two below j and 1≤s<q. All solutions have period dividing 2q since Δ^j y=0. Put z=Δ^q y=y+E^q y. It is q-periodic and satisfies Δ^(s−1)z=1. In a pair of opposite positions in the 2q-period, a 1 of z requires at least one 1 in y. Conversely split each required pair as (0,z), taking any minimizing z (its period divides q). This lifts to a minimizing y. Therefore a(j)=a(s)/2, i.e.
```text
a(j) = 2^(−(v₂(j)+popcount(j)−1)).
```
The exponent is at most floor(log₂ j), and the largest dyadic width q≤d attains floor(log₂ d), so min a(j)=1/q. Here L can be taken to be the least power of two at least d+1, giving the O(d²) remainder. A tall launch in column q has one binary tick per q steps and already realizes the slope. This explains why nondyadic widths cannot maintain the absolute geometric deadline for arbitrarily large height even though the small-cap extremizer can touch it.

## Numerical carriers and replay

At width 5 the walls 100 and 110 have very different period histograms in the source, but both give cooling slope **3**. In contrast 1000 and 1100 have the same wall period 4 and give cooling slopes **8** and **4**, respectively. The minimum per-driver weights over a common period 16 are (4,8,4,4,2) and (8,4,8,4,4). This is why a period observation is not sufficient even once the binary wall is certified.

The following code checks the unit-wall density formula through width 12 and the finite inequalities on 159,258 integer launches for walls of period at most 5. The finite runs illustrate the sharp slope; they are not its proof.

```js
function model(d,w){const p=w.length;let L=p,h=p&-p;while(h<(p&-p)+d){L*=2;h*=2;}const k=Array(d).fill(L), launch=Array(d).fill(null);
for(let s=0;s<1<<d;s++){
 let x=Array.from({length:d+1},(_,j)=>j?(s>>(j-1))&1:0),c=Array(d).fill(0), ini=x.slice(1).join("");
 for(let t=0;t<L;t++){x[0]=w[t%p];for(let j=0;j<d;j++)c[j]+=x[j];for(let j=d;j>0;j--)x[j]^=x[j-1];}
 if(x.slice(1).join("")!==ini)throw Error('period');
 for(let j=0;j<d;j++)if(c[j]<k[j]){k[j]=c[j];launch[j]=s;}
}
return {L,k,slopes:k.map(c=>L/c),launch};}
const check=()=>{
let n=0;for(let d=1;d<=12;d++){const z=model(d,[1]);for(let j=1;j<=d;j++){
 const low=j&-j;let pc=0;for(let x=j;x;x&=x-1)pc++;if(z.slopes[j-1]!==low*2**(pc-1))throw [j,z];
 }n+=1<<d;}
 const a=model(5,[1,0,0]),b=model(5,[1,1,0]);text({n,a,b});};

function retire(M,d,w,s){let a=s.slice(),t=0;while(a.some(v=>v>1)){const b=w[t%w.length];a=a.map((v,j)=>Math.abs(v-(j?a[j-1]:b)));t++;if(t>100000)throw Error("time");}return t;}
let cases=0;
for(let P=1;P<=5;P++)for(let w=1;w<2**P;w++){
 const b=Array.from({length:P},(_,j)=>w>>j&1);
 for(let d=1;d<=4;d++){const {L,k,launch}=model(d,b);const c=Math.min(...k),j=k.indexOf(c);
 for(let M=2;M<=5;M++){
 const bound=Math.floor((M-2)*L/c)+(d-1)+d*(L-1)+1;
 const y=Array.from({length:d},(_,i)=>i<j?launch[j]>>i&1:i===j?M:0), lower=Math.max(0,Math.floor((M-2)*L/c)-L);
 if(retire(M,d,b,y)<=lower)throw ["lower",P,w,d,M];
 for(let s=0;s<(M+1)**d;s++){let z=s;const a=Array.from({length:d},()=>{const v=z%(M+1);z=Math.floor(z/(M+1));return v;});
 if(retire(M,d,b,a)>bound)throw ["upper",P,w,d,M,s];cases++;}
 }}}
console.log({cases, clocks:["100","110","1000","1100"].map(w=>[w,model(5,[...w].map(Number))])});
```

## The slope is also sharp at the farthest column alone

The lower construction need not put the minimum-density driver at the very last column. A high cell in any column forces a neighboring far-column orange cell at almost the same time, by an unsigned backwards inequality. Since x_(j+1)(t+1)=|x_(j+1)(t)−x_j(t)|, the triangle inequality gives x_j(t)≤x_(j+1)(t)+x_(j+1)(t+1). Iterate to obtain
```text
x_j(t) ≤ Σ_(k=0)^(d−j) binom(d−j,k) x_d(t+k).
```
If x_j(t)>2^(d−j), some time t,…,t+d−j has x_d≥2. In the minimum-density launch, stop with height at least 2^(d−j)+1 instead of at height 2. That costs only O_b,d(1) time compared with the sharp whole-strip retirement rate. Hence the same M/δ*+O_b,d(1) holds for the worst retirement time of the single farthest column. The displayed whole-strip O(d²) remainder for the constant wall is not asserted for this new far-column lower bound uniformly in d; this argument uses an exponential height threshold as d varies.
