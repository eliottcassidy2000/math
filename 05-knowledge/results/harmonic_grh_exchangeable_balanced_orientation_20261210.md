# Parity first loses at nine interchangeable, singly balanced axes

December 10, 2026. [Shannon's Walsh second-moment theorem](grh_optimal_balanced_orientation_face_support_23_227_20261210.md) is exact when imposing balance through a specified degree, without requiring every axis to be interchangeable. [Our majority theorem](harmonic_grh_nearest_neighbor_majority_probe_20261210.md) handles interchangeable axes without marginal balance. Imposing *both* exchangeability and balanced single-axis marginals is an intermediate problem. In the sign-preserving nearest-neighbor class the exact optima at 3, 5, 7 axes are still parity. At 9, **a fractional layer rule beats parity, 19,394 versus 19,427 taps**. A related rule also beats full parity exponentially in the number of omitted sites at large odd dimensions.

## Exact exchangeable layer problem

Let k be odd. Write the bounded odd orientation function g on the Boolean cube by a_j for j negative signs, with a_(k−j)=−a_j. The independent box coordinates are j=0,…,(k−1)/2. Positivity is retained by the even Fourier tensor as before. A lattice site with p negative, q positive and k−p−q missing signs disappears iff every a_j on [p,k−q] is −1. The number of such sites with fixed (p,q) is binom(k,p)binom(k−p,q).

The vanishing first-order Walsh coefficient on every axis is the single equation
    sum_(j≤(k−1)/2) (k−2j) binom(k,j) a_j = 0.
This follows by summing against the sum of the k signs and using antipodal symmetry. Every maximal hole pattern is attained at a vertex of this hyperplane intersected with the box: the equalities defining a hole fix a set of box coordinates at ±1, which define a face, and taking a vertex of that face retains every original hole. At an intersection vertex all but at most one box coordinate are ±1. Hence this is a finite certificate with only ((k+1)/2)·2^((k−1)/2) cases.

For k=3,5,7,9,11,13,15,17 the optimum numbers of missing sites are respectively
    4, 16, 64, 289, 2025, 17187, 82416, 480353.
At k=9 the optimizer is (1,1,1,−1/2,−1) on the five independent layers, up to reversal of all signs. The balance weights are proportional to (1,7,20,28,14), giving 1+7+20−14−14=0. The two blocks of −1 layers are {4} and {7,8,9}. Their holes are 126 for the singleton plus 163 for at least seven fixed negative signs. Full parity omits just 256.

```js
function solve(k){
 const C=[[1]];
 for(let n=1;n<=k;n++)C.push(Array.from({length:n+1},(_,j)=>(C[n-1][j]||0)+(C[n-1][j-1]||0)));
 const m=(k+1)/2,w=C[k].slice(0,m).map((v,j)=>v*(k-2*j));
 let holes=-1,opt=new Map();
 for(let z=0;z<m;z++)for(let mask=0;mask<2**(m-1);mask++){
   let a=[],i=0,sum=0;
   for(let j=0;j<m;j++)if(j!==z){a[j]=((mask>>i++)&1)?1:-1;sum+=w[j]*a[j];}
   if(Math.abs(sum)>w[z])continue;
   a[z]=-sum/w[z];
   const h=[...a,...a.slice().reverse().map(x=>-x)];
   let total=0;
   for(let p=0;p<=k;p++)for(let t=p;t<=k&&h[t]===-1;t++)
     total+=C[k][p]*C[k-p][t-p];
   if(total>holes){holes=total;opt.clear();}
   if(total===holes)opt.set(a.join(),a);
 }
 return {k,holes,support:3**k-holes,opt:[...opt.values()]};
}
const expected=[23,227,2123,19394,175122,1577136,14266491,128659810];
for(let i=0;i<expected.length;i++)if(solve(2*i+3).support!==expected[i])throw Error('support mismatch');
console.log(solve(9));
```

## First-marginal balance is asymptotically cheap at exponential scale

Put n=k−1 and h=n/2. The balance weights telescope:
    (k−2j) binom(k,j) = k (binom(n,j)−binom(n,j−1)).
Let J be the first j with binom(n,j) at least half of binom(n,h). Assign a_j=1 for j<J and a_j=−1 for j>J, on the independent half of the layers. Choose a_J in [−1,1] by the balance equation, possible because the cumulative weight crosses half at J. Extend antisymmetrically. The outer negative layers j≥k−J+1 give at least binom(k,p)2^(k−p) omissions, p=k−J+1. The elementary central binomial ratio gives J=h−O(√k): for s=C√n, the logarithm of binom(n,h−s)/binom(n,h) tends to −2C² by taking the logarithm of the factorial product. Thus p=k/2+O(√k) and the number of these forced holes is at least (2√2)^k exp(−O(√k))/√k, using Stirling's formula. Conversely the symmetric majority bound even without balance is at most (2√2)^k. The k-th-root growth rate of the optimum number of holes is therefore **2√2**, despite exact balance of every axis. Full parity has rate 2. This does not contradict the higher-moment theorem: the layer rule is guaranteed to balance the first marginals, not every lower odd degree.
