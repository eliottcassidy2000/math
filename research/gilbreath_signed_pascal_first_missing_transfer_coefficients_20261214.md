# The signed Pascal coefficient has a sharp gap just below its binomial maximum

The [odd-place diamond invariant](https://github.com/eliottcassidy2000/math/blob/dacede5493ca5f1d342cbc0c5b9e8e464fa8e373/research/fermat_gilbreath_odd_prime_lift_and_signed_diamond_curvature_20261214.md) distinguishes cancellation from reinforcement for one source-to-target read. Its first nontrivial metric effect is a **missing interval of coefficients**, even over the integers before reducing at an odd prime.

Consider the monotone path rectangle from (0,0) to (a,b), a,b≥3. Set N=binom(a+b,a), m=min(a,b), and let C be the integer signed path sum of the linearized fold transfer. Remove the fixed direction-stencil sign (all paths use the same numbers of the two directions). Then:
- If |C|>N−2m, the only possible values are **N, N−2, N−4**.
- All three occur, and **N−2m** itself occurs. In particular for a,b≥4 the deficits corresponding to 3,4,…,m−1 negative paths do not occur.
- Under uniform independent symbolic cell signs, the probability of |C|>N−2m is exactly **2^−(ab−2)**, and the conditional masses at N, N−2, N−4 are 1/4, 1/2, 1/4.

For example the 4-by-5 source rectangle has 126 paths and cannot give absolute coefficient 120, even though 126,124,122 and 118 all occur. These are signed transfer possibilities, not a model of how consecutive primes select their comparison signs.

## Proof: charge a negative diamond for a disjoint family of pairs

Choose the global sign so that the smaller path-sign class is the negative one, with k=(N−|C|)/2. In a negative diamond with southwest corner (i,j), the two local routes give opposite signs. Pair every prefix into its bottom with every suffix out of its top and expand each through the two routes. For this one diamond the resulting pairs are vertex-path-disjoint as elements of the path set, since the chosen prefix and suffix are recovered from either path. Thus the negative paths number at least
`K_(i,j)=binom(i+j,i) binom(a+b−i−j−2,a−i−1).`

Exactly two diamonds have K=1: those bridging the extreme corner paths at (a,0) and (0,b). Every other diamond has K≥m. If either binomial has parameter on its boundary, the other either has both parameters positive and is at least a or b, or one is at the already listed extreme. If both are internal, their factors are at least i+j and a+b−i−j−2; these numbers are at least 2 with sum a+b−2, so the product is at least 2(a+b−4)≥m.

Hence for k<m every noncorner diamond is flat. Flip just the vertex sign at (a,0) or (0,b) to realize a single negative corner diamond: each such vertex lies on one path and changes no other diamond. Any two assignments with the same diamond pattern have the same path signs up to a common global sign, because adjacent path swaps generate all monotone paths. Consequently when the noncorner diamonds are flat the only potential minority paths are the two extreme paths; all three counts 0,1,2 occur. Conversely any noncorner negative diamond forces k≥m. To attain k=m, assume a=m (otherwise reflect) and flip the vertices (0,b−1) and (0,b). The first lies on a+1 paths and the second on one of those paths, so exactly a paths change sign. This proves sharpness of the first gap.

Under uniform independent node signs, each diamond ratio is the product of two adjacent signs on one fixed time slice. On a slice the off-axis comparisons form a path and the map from vertex signs to adjacent products is surjective with uniform fibers. Different slices use independent signs. Thus all ab diamond signs are independent uniform, and the high-coefficient event is precisely that the ab−2 noncorner ones are positive. This proves the stated probability and the conditional binomial law for the two corner signs.

A consequence for noisy transfer inference is a one-sided rigidity test: an integer coefficient within 2m of its flat value in absolute magnitude determines every noncorner diamond of its causal rectangle. It does not determine the remaining two signs from magnitude alone, or the rest of the cone outside the rectangle.

## Exact small replay

```js
function values(a,b){
 let m=new Set(['1']);
 for(let t=1;t<=a+b;t++){
  const lo=Math.max(0,t-b),hi=Math.min(a,t),pl=Math.max(0,t-1-b),ph=Math.min(a,t-1),w=hi-lo+1,next=new Set();
  for(const s of m){const v=s.split(',').map(Number);for(let k=0;k<1<<v.length;k++){
   const z=v.map((u,i)=>k>>i&1?-u:u),x=[];
   for(let i=lo;i<=hi;i++)x.push(Math.abs((i>pl&&i-1<=ph?z[i-1-pl]:0)+(i>=pl&&i<=ph?z[i-pl]:0)));
   next.add(x.join());
  }}
  m=next;
 }
 return [...m].map(Number).sort((a,b)=>a-b);
}
for(let a=3;a<=5;a++)for(let b=a;b<=5;b++){
 const N=Array.from({length:a},(_,i)=>b+i+1).reduce((z,v,i)=>z*v/(i+1),1);
 const v=values(a,b);
 if(v.filter(x=>x>N-2*a).join()!==[N-4,N-2,N].join()||!v.includes(N-2*a))throw Error(JSON.stringify({a,b,v}));
}
```
