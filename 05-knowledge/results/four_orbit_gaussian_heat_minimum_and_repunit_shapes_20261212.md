# Four-orbit heat imbalance has a closed Gaussian minimum

Euler's [four-orbit parity gluing](https://github.com/eliottcassidy2000/abstract-structures/commit/12fa87c2653a5c5641e1839d3bad7b0e57f0a5c6) gives three finite searches; they can all be evaluated by generators. This also extends the [three-orbit repunit shape law](https://github.com/eliottcassidy2000/math/commit/66244eadee8ce8b88a4d36cb7f26f266af04409a) to a different pattern: in four orbits the first rail does not rotate, the second does, and the third is fixed again.

Let p be a prime with [F_p^×:<−1,2>]=4, h=(p−1)/4. Let e_j be the exact physical moment exponent for character jh, j=1,2,3. Put Q=p^e₂ and let g=A+iB generate the Gaussian ideal π^e₁ π̄^e₃ over p. For a=|A| and b=|B|, the smallest nonzero normalized folded positive imbalance is exactly

    min( 2Q, a+b, ( max(Q,a+b)+max(Q,|a−b|) )/2 ).

It is a folded imbalance, not the visible site cost of a least physical lift.

## Why only the generators matter

Use Euler's coordinates s=v₀+v₂, x=v₀−v₂, y=v₁−v₃. They satisfy s≡x≡y mod 2, s∈QZ, z=x+iy∈gZ[i], and the cost is (max(|s|,|x|)+max(|s|,|y|))/2. For z=0 choose s=2Q. If x,y are even and z≠0, choose s=0 and z=2g times a Gaussian unit. The cost is a+b. No nonunit can improve it: its complex norm radius is at least √2 times |g|, while a+b≤√2|g|.

For odd x,y set s=Q. Then z=(1+i)g u with u not divisible by 1+i, because g has odd norm. Gaussian units give coordinate magnitudes a+b and |a−b|. If Q≥a+b, this already attains the immediate bound Q. Otherwise its cost is at most a+b≤√2|g|. Any nonunit u allowed in this parity sector has odd norm at least 5, so its cost is at least |z|/2≥√10|g|/2>√2|g|. Thus this branch is also evaluated by a generator.

## The three repunit rails

The [repunit jump law](https://github.com/eliottcassidy2000/abstract-structures/commit/6a2d7431bedbb7b40405e18a111c32e488fd86b8) writes e_j as the sum of 1+v_p(n) over positive n≤R−1 in class jh modulo p−1. On R=a₀ h p^r+1, a₀=1,2,3, put t=e₃ if a₀<3 and t=e₁ if a₀=3. Dividing out p^k for k≤r preserves each class and leaves an upper endpoint congruent a₀h. The first a₀ classes each have one more representative than the remaining classes for each k≤r; for k>r all counts are zero. Thus the three tuples are

    first:  (t+r+1, t,     t)
    second: (t+r+1, t+r+1, t)
    third:  (t,     t,     t).

On the first rail Q=p^t and |g|/Q=p^((r+1)/2). The pure real rail wins (p>16 here): a+b≥|g|>4Q and the odd branch is at least (a+b+Q)/2>2Q. The price is 2Q with shape (1,−1,1,−1) up to scaling. On the second rail Q=p^(t+r+1), g=p^t π^(r+1), and Q>a+b; the Gaussian rail alone wins, with price |Re g|+|Im g| and shape proportional to (Re g,Im g,−Re g,−Im g). The ratio of this price to |g| tends in distribution to |cos θ|+|sin θ| for uniform θ: π/π̄ cannot be a root of unity because the two prime ideals are different. The CDF on [1,√2] is 1−(4/π) arccos(x/√2). On the third rail g and Q have the same rational magnitude and the price is Q; both Gaussian-even and coupled-odd branches attain it. This is a fixed family of shapes (up to units and scaling), not a rotating one.

## When the coupled rail wins, and how often

Euler independently identified [the first strict coupled win](https://github.com/eliottcassidy2000/abstract-structures/commit/9387f2e17e4cb55b6f801ca10af180d9eb2b5f35). In fact every moment cutoff is classified by a single comparison of exponents. Put u=e₁−e₂ and v=e₂−e₃. These are nonnegative by the congruence counts above. Then:

- u<v: the even Gaussian rail wins, since |g|/Q≤1/√p and a+b<Q.
- u>v: the real rail wins, since |g|/Q≥√p>4.
- u=v=0: the even Gaussian and coupled rails tie.
- u=v>0: the coupled rail wins strictly. Here |g|=Q and g is not on an axis, since the conjugate prime ideals have different exponents. Hence |a−b|<Q<a+b≤√2Q, so the coupled price (Q+a+b)/2 is below both a+b and 2Q.

There is an exact leading frequency for the strict coupled wins. Take equally likely N=R−1 in 0,…,p^L−1. Then

    fraction of strict coupled wins ~ sqrt((p−1)/(π(p+1)L))

as L→∞, where π in this last expression is the circle constant, not the Gaussian prime. Here is why the digit address yields this law. At each k≥0, put r_k=floor(N/p^k) mod p−1. Then u counts r_k∈[h,2h−1] and v counts r_k∈[2h,3h−1]. Read the L digits of N from most to least significant. Their running sum mod p−1 produces these r_k in reverse order (and the identical zero contribution from padded prefixes). Since p≡1 mod p−1, adding a uniform digit gives one atom in each residue and one extra atom at zero. The residue chain starting at 0 therefore has transition P=(1−1/p)U+I/p, with U the uniform averaging matrix.

Let f be +1 on the first indicated block of h residues, −1 on the second, and zero elsewhere. Its stationary mean is zero, variance 1/2, and its lag-k covariance is (1/2)p^(-k) since Pf=f/p. Thus its asymptotic variance is σ²=(p+1)/(2(p−1)). For completeness, Fourier inversion gives the local limit: use the tilted finite matrix P diag(exp(itf)). For t not a multiple of 2π its spectral radius is strictly less than one: equality in the triangle inequality of a maximal eigenvector entry, using positivity of P, forces the rotated entries to agree, then forces exp(itf) constant. Near zero the simple leading eigenvalue is 1−σ²t²/2+O(t³); differentiating the finite matrix at zero gives the covariance sum above (on mean-zero vectors the inverse of I−P is multiplication by (1−1/p)^(-1)). The other eigenvalues stay uniformly smaller. Fourier integration on a shrinking neighborhood of zero gives probability (2πσ²L)^(-1/2) of u−v=0. Removing the no-visit paths u=v=0 costs only exponentially small probability, since from each state the next digit has a fixed positive chance of a ±1 hit. The result describes prevalence over moment cutoffs, not density over primes. At p=73, direct digit-chain counts of strict wins for L=2,4,6,8 are 648; 5,844,960; 31,265,528,904; and 153,228,623,400,000 respectively. These follow from the integer recursion C₀(0,0)=1 and C_(j+1)(r+d,s+f(r+d)) += C_j(r,s) for d=0,…,p−1 with r reduced modulo p−1, subtracting the same recursion restricted to f=0.

The smallest qualifying prime is 73, with π=8+3i. The first three changes occur at R=19,37,55 and the corresponding folded minima are 2,11,73. The exact checks below use small exhaustive Gaussian banks to catch parity or normalization errors in the closed formula.

```js
const abs=x=>x<0n?-x:x, max=(a,b)=>a>b?a:b, min=(a,b)=>a<b?a:b;
function price(x,y,Q){
 const a=abs(x),b=abs(y);
 return min(min(2n*Q,a+b),(max(Q,a+b)+max(Q,abs(a-b)))/2n);
}
function brute(x,y,Q){
 let best=2n*Q;
 for(let u=-12n;u<=12n;u++)for(let v=-12n;v<=12n;v++){
  if(u===0n&&v===0n)continue;
  const re=x*u-y*v,im=x*v+y*u;
  if((re-im)%2n!==0n)continue;
  const s=re%2n===0n?0n:Q;
  best=min(best,(max(s,abs(re))+max(s,abs(im)))/2n);
 }
 return best;
}
let tested=0;
for(let x=-8n;x<=8n;x++)for(let y=-8n;y<=8n;y++)if((x+y)%2n!==0n)
 for(let Q=1n;Q<=21n;Q+=2n){if(price(x,y,Q)!==brute(x,y,Q))throw Error("brute mismatch");tested++;}
const prime=n=>{for(let d=2;d*d<=n;d++)if(n%d===0)return false;return n>1};
const idx4=[];
for(let p=3;p<=73;p+=2)if(prime(p)){let T=new Set(),u=1;while(!T.has(u)){T.add(u);T.add(p-u);u=2*u%p}if((p-1)/T.size===4)idx4.push(p);}
if(String(idx4)!=="73")throw Error("first conductor");
const sample=[price(1n,0n,1n),price(8n,3n,1n),price(8n,3n,73n),price(73n,0n,73n)];
if(String(sample)!=="1,2,11,73")throw Error("first steps");
console.log(tested,idx4,sample.map(String));
```
