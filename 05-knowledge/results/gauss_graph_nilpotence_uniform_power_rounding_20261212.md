# Graph nilpotence with a growing power: the rounded exponent

Let A be a uniform labeled simple-graph adjacency over F₂, equivalently the reversal mask between a fixed tournament and a uniform labeled tournament. [Euler's fixed-power law](euler_random_graph_arbitrary_nilpotent_power_20261212.md) leaves open how its multiplicative constant behaves if the power grows. Rounding the optimal chain shape resolves this for **all powers**, with constants independent of both n and L.

Write n=2m+ε, m=La+ρ, 0≤ρ<L. For the event A^L=0 put j=ceil(L/2)−ε. Define

    E = 2m² − binom(n,2) − (1−ε)2m
        − 2(La²+2aρ+ρ) + 2(ja+min(j,ρ)).

Then, for every n≥1 and L≥1,

    (1/2) 2^E  ≤  Pr(A^L=0)  ≤  88·2^E.

The same formula applies when we also require A^t 1=0, for 1≤t≤ceil(L/2), by using j=t−ε. This is uniform in **both** the power and the chosen step of [Littlewood's filtration](https://github.com/eliottcassidy2000/math/commit/c3289f1ad2b36b0d074dcfe17e3d1a269ab38b28).

For unfiltered even n and 8|L, take m≡L/4 mod L. Then E=−n²/(2L)−L/8. Thus along growing powers the unrounded fixed-power scale misses an exponentially large factor. The effect comes from integral balance of the columns, not a new spectral term.

## Proof

Use Euler's symplectic orbit formula with half-column lengths s_1≥…≥s_L≥0 summing to m. With P_k=prod_(i=1)^k(1−4^(−i)), the probability summand is

    2^[2m²−binom(n,2)−(1−ε)2m − 2 sum s_i² + 2 sum_(i<=j)s_i]
      × P_m / prod_(i=1)^L P_(s_i−s_(i+1)) × R,

where s_(L+1)=0. Here R=1 for odd n, and R=(1−2^(−2 sum_(i<=j)s_i))/(1−2^(−2m)) for even n. Indeed the extra filtration restriction turns the prescribed or free physical vector into a kernel condition at depth j, hence the same prefix mark formula. In even dimension j≥1 and m≥1, so 3/4≤R≤1.

Set x_i=s_i−a, so sum x_i=ρ. After subtracting common terms, maximizing the exponent is minimizing sum 2(x_i²−1_(i<=j)x_i). It helps to subtract λ sum x_i, constant across all shapes. If ρ≤j, take λ=0: the coordinate minima are {0,1} in the first block and {0} in the second. If ρ>j, take λ=2: they are {1} in the first and {0,1} in the second. Empty blocks are allowed. In either case the weakly decreasing vector of ρ ones and L−ρ zeroes achieves every minimum. This proves the optimum exponent is E. Since P_m≥P_infinity≥2/3 and R≥3/4, this one summand gives the lower bound.

To bound *all other shapes with one constant*, let d_i be the integer distance from x_i to its coordinate's minimum set and D=sum d_i. Each deviation costs at least 2d_i in the exponent. In each block record the positive overflows and the absolute underflows separately. In the appropriate order these are two integer partitions: the entries beyond the upper or lower endpoint occur at the corresponding end of that block. The four partitions have total size D and determine the entire shape: the only block with a choice of 0 or 1 is filled in weakly decreasing order, and its number of ones is forced by the total sum. Thus bounded energy has no hidden combinatorial factor growing with L.

There are at most x_1−x_L nonzero internal gaps, and at most one final gap; x_1−x_L≤1+D. The product of inverse P factors is consequently at most P_infinity^(−2−D). Summing the bound over the partition encoding gives

    Pr(A^L=0)/2^E ≤ P_infinity^(-2) prod_(k>=1)(1−z^k)^(-4),
    z=1/(4P_infinity)≤3/8.

Using prod(1−z^k)≥1−sum z^k≥2/5 yields an upper bound 9/4·(5/2)^4<88. This includes growing L above n as well. No appeal to a fixed-dimensional Gaussian approximation is needed.

## Finite replay

The sum checks 149,262 chain profiles across all n≤40 and L≤n+3 (floating evaluation of the finite products). In these ranges the normalized ratio lies between 1 up to roundoff and 1.984679. The uniform constants above are analytic, not inferred from the tests.

```js

function* shapes(m,L,cap=m){
 if(!L){if(!m)yield [];return;}
 for(let u=Math.min(m,cap);u>=Math.ceil(m/L);u--)
  for(const tail of shapes(m-u,L-1,u))yield [u,...tail];
}
const P=[1];for(let i=1;i<=24;i++)P.push(P[i-1]*(1-4**(-i)));
const sum=a=>a.reduce((s,x)=>s+x,0);
let lo=Infinity,hi=0,checks=0;
for(let n=1;n<=40;n++)for(let L=1;L<=n+3;L++){
 const m=n>>1,odd=n%2,j=Math.ceil(L/2)-odd,a=Math.floor(m/L),r=m%L;
 const base=-2*(L*a*a+2*a*r+r)+2*(j*a+Math.min(j,r));
 let z=0;
 for(const s of shapes(m,L)){
  const b=2*sum(s.slice(0,j)),delta=-2*sum(s.map(x=>x*x))+b-base;
  if(delta>0)throw Error('unbalanced maximum');
  const mark=odd?1:(1-2**(-b))/(1-2**(-2*m));
  z+=2**delta*P[m]*mark/s.reduce((t,x,i)=>t*P[x-(s[i+1]||0)],1);
  checks++;
 }
 if(z<.5-1e-12||z>88)throw Error([n,L,z]);
 lo=Math.min(lo,z);hi=Math.max(hi,z);
}
console.log({lo,hi,checks});

```
