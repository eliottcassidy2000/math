# Many short gaps: a circle-arc sieve gives coefficient 0.349

The [three-short orthogonal lower sieve](https://github.com/eliottcassidy2000/math/blob/81dc08534a2c9cd6674c37eeaf27894c13b756c1/research/lagrange-gilbreath-three-short-orthogonal-sieve-log-three-halves.md) gives coefficient log(3/2) for dyadic-depth wheel feasibility. Generalizing its actual forbidden measure to k equal short gaps, we obtain **limsup log B_min(t,16)/t ≤ 349/1000** along powers of two. This is an admissible hot palette, not a theorem on prime-run occurrences or an optimality claim for the choice 16.

## Circle law and the short last run

Let t be dyadic, (M=\lceil(t+1-k)/k\rceil), (D=kM-(t+1-k)). Use (k-1) long runs of exactly M gaps and finish the word with a run of M−D, with A at its first endpoint and before each run. For fixed k and large t the last run is nonempty, so the Pascal apex sees exactly one short endpoint. At primes dividing B the offsets occupy at most k+1 classes; impose A divisible by the fixed product of primes ≤k+1 so those wheels are safe too. At an unforced prime p, write c=A/B and d=c+M. The run starts normalized by B are (c+i d\), (0\le i<k). The additional origin is a single point. Enlarging all runs to arcs of M+1 residues and ignoring the extra origin can only miss a false negative if the maximum cyclic start gap is M+2. Consequently one may guard against the **larger bad set** defined by max starting gap ≤M+2, which covers both possibilities. At aligned primes, impose c=−M, so every start agrees and the origin already belongs to the first arc. This is the [Ferrers nesting fixture](https://github.com/eliottcassidy2000/math/blob/70f1ac6c7559408da23d98b0493a8d888c7de80c/research/euclid-gilbreath-three-to-five-short-gaps-run-allocation.md).

For real (x=p/M) put
```
 r_k(x) = measure{u∈[0,1): maximum circular gap in {0,u,…,(k−1)u} ≤ 1/x}.
```
This function is nonincreasing. For fixed k the order of the starts is constant on cells with endpoints fractions of denominator at most k−1; all gaps on a cell are affine rational functions of u. Thus r_k is continuous except for possible equalities at cell-constant gaps and is Riemann integrable. The grid count for the enlarged bad set has the same limiting density at its continuity points, uniformly on compact subintervals away from the finitely many boundary values. This follows by clipping finitely many affine intervals and an O_k(1) grid rounding error, with the threshold M+2/p instead of M/p. For x in a fixed tail band bounded away from 1, the forbidden fraction is uniformly below one, since a fixed small u-neighborhood of zero never fills the wheel.

## Orthogonal sieve with this loss profile

Fix α between 1 and k and choose B to be the primorial through bM, with b<α. Align the intervening primes up to αM. The interval 0<A<B then contains (exp((2b-α+o(1))M)) candidate indices. The mean under independent bad flags on the tail is
```
 μ=(I_k(α)+o(1)) M/log M,       I_k(α)=∫[α,k] r_k(x) dx ,
```
by the prime number theorem and the finite-cell loss profile. As in Lagrange's argument, square the degree-d orthogonal projection of the clean indicator, normalize at the zero flag vector, and multiply by one minus the number of bad flags. This polynomial minorizes the clean indicator pointwise, has positive independent mean of size exp(−O(M/log M)) for (d>(I_k(α)+ε)M/\log M), and has degree at most 2d+1 with coefficient norm exp(O(M/log M)). CRT transfers it to the short progression with counting error at most (exp((2I_k(α)+2ε+o(1))M)). Therefore
```
 limsup log B_min(t,k)/t ≤ (α/2 + I_k(α))/k
```
whenever this threshold for b lies below α. The prime cutoff t+2 exceeds kM by only bounded size, which has no effect on these limits.

For k=16 take α=17/2. An exact left sum with 512 panels gives (I_{16}(17/2)≤27259797/20480000), hence α+2I < 1396/125. Since t/M→16, this yields 349/1000. The bound is rational: define the cell order at its rational midpoint, clip by all its gap inequalities, take the reflected half-circle, and round each left-endpoint fraction upward to a millionth. The [shift loss profile](https://github.com/eliottcassidy2000/abstract-structures/blob/cc9ca60229d5daa27c43a61ce4bb559941472660/abstract-concepts/gilbreath-one-short-shift-density-endpoint-and-wheel-mean.md) and [weighted three-short comparison](https://github.com/eliottcassidy2000/math/blob/1cdcafd1a6da5c86142e1c69b88c96e54c121e23/research/weil-gilbreath-three-short-gap-weighted-wheel-32-over-25.md) motivate keeping individual loss sets rather than using a constant bound. Here the new object is the full circular starting-gap profile.

## Rational certificate
```js
const certify=function certificate(k,N,alphaNum,alphaDen){
const gcd=(a,b)=>{a=a<0n?-a:a;while(b)[a,b]=[b,a%b];return a;};const Q=(a,b=1)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b;}const g=gcd(a,b);return[a/g,b/g];};
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]), div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),cmp=(a,b)=>{const z=a[0]*b[1]-b[0]*a[1];return z<0n?-1:z>0n?1:0;},min=(a,b)=>cmp(a,b)<0?a:b,max=(a,b)=>cmp(a,b)>0?a:b;
const seq=[Q(0),Q(1,2)];for(let q=1;q<k;q++)for(let i=1;2*i<q;i++)seq.push(Q(i,q));const X=[...new Map(seq.map(z=>[String(z),z])).values()].sort(cmp);
const blocks=X.slice(1).map((r,lidx)=>{const l=X[lidx],m=div(add(l,r),Q(2));const Z=Array.from({length:k},(_,i)=>{const x=mul(Q(i),m),b=-Number(x[0]/x[1]);return [i,b,add(x,Q(b))];}).sort((a,b)=>cmp(a[2],b[2]));Z.push([0,1]);return [l,r,Z.slice(1).map((z,i)=>[z[0]-Z[i][0],z[1]-Z[i][1]])];});
const a=Q(alphaNum,alphaDen),step=div(sub(Q(k),a),Q(N)),den=1000000n;let sum=0n;
for(let i=0;i<N;i++){const x=add(a,mul(step,Q(i))),y=div(Q(1),x);let r=Q(0);for(const [l,u,g] of blocks){let lo=l,hi=u;for(const [A,B] of g){if(A>0)hi=min(hi,div(sub(y,Q(B)),Q(A)));else if(A<0)lo=max(lo,div(sub(y,Q(B)),Q(A)));else if(cmp(Q(B),y)>0){hi=lo;break;}}
if(cmp(hi,lo)>0)r=add(r,sub(hi,lo));}r=mul(r,Q(2));sum+=(den*r[0]+r[1]-1n)/r[1];}
const I=mul(step,Q(sum,den));return {sum:String(sum),bound:I.map(String),passes:cmp(add(a,mul(Q(2),I)),Q(1396,125))<0};
};
const x=certify(16,512,17,2);
if(x.sum!=="90865990"||String(x.bound)!=="27259797,20480000"||!x.passes)
 throw Error("circle integral certificate");
```
