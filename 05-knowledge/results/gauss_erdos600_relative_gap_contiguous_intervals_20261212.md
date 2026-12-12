# Erdős #600: relative cap-gap peaks on long consecutive intervals

Let M_b(n) be the maximum edge count of an n-vertex graph every edge of which has between one and b pages. Write Δ_b(n)=M_(b+1)(n)−M_b(n), the adjacent threshold gap in [Erdős #600](https://www.erdosproblems.com/600). Logs are natural. 

**Theorem.** Fix b≥1, ε>0, and a residue class of orders. Infinitely many orders n in the class satisfy
```
Δ_b(n)/M_b(n) ≥ 1/[log² n (log log n)^(2+ε)].
```
For each such sufficiently large n, this lower bound, with a fixed constant factor, persists on Ω(n/[log² n (log log n)^(2+ε)]) consecutive orders. For cap one, both denominators improve to log n (log log n)^(1+ε). This last result extends to M_(qb)−M_b for fixed integer q≥2; its peak orders can be taken on any ray n=n₀ q^j. These are relative to the actual extremal count, not just to its Behrend lower bound. They do not settle the additive or ratio limit.

## Multiplicative variable-stride balance

Extend [Riemann's growing-clone estimate](https://github.com/eliottcassidy2000/math/commit/efb8d947a64ca4b0e9c916f1e748eed370893bf6). Write f_b(n)=M_b(n)/n², g_b(n)=Δ_b(n)/M_b(n), and t=d/n. Cloning d distinct random vertices once each gives expected raw count at least (1+2t)M_b(n). Each overfull lifted edge comes from an old book with two selected pages, of probability at most binom(b,2)d(d−1)/(n(n−1))≤binom(b,2)t². There are at most four lifted edges per original edge and at most 2b pages per lifted edge. Keep the union of triangles not containing any overfull edge, losing at most 1+4b edges per overfull edge. Dividing by (n+d)² gives
```
(1+g_b(n+d))f_b(n+d) ≥ (1−K_b t²) f_b(n),
K_b = 1+4(1+4b)binom(b,2).
```
The extra t² pays for the difference between 1+2t and (1+t)². Fixed-cap triangle removal implies f_b tends to zero: with m edges and ≤b pages, the triangle count is ≤bm/3, and hitting all triangles takes at least m/(3b) deletions, since there are at least m/3 triangles and a deletion hits at most b. Thus along *every* increasing trajectory with squared relative strides summable, the relative gaps on that trajectory are not summable. Otherwise the product of (1−K_b t²)/(1+g_b) over a late tail is positive, bounding f_b away from zero.

For the stated pointwise peaks, write u=log n and take d to be the nearest positive multiple of the progression modulus to n/[u(log u)^(1+ε/2)]. Along this trajectory, u advances by asymptotically t∼1/[u(log u)^(1+ε/2)]. Its squared relative strides sum as an integral of 1/[u(log u)^(1+ε/2)], which converges; rigorously the integrand on each interval [u_i,u_(i+1)] is (1+o(1))t_i. If the displayed relative gaps are eventually smaller than the proposed threshold (even a fixed constant times it), they are O(t_i²), also summable. This contradicts the product argument.

For the stronger cap-multiple result, clone *every* vertex to q independent copies. Triangle support is preserved, books multiply by exactly q, and edge count by exactly q². Then
```
(1+(M_(qb)(qn)−M_b(qn))/M_b(qn)) f_b(qn) ≥ f_b(n).
```
Therefore the relative gaps along any q-adic ray are not summable. The proposed improved envelope is summable there since log n is linear in j and Σ1/[j(log j)^(1+ε)] converges. Cap one with q=2 is an adjacent pair, not just a wide cap jump.

## Carrying a peak across consecutive orders

For 3≤n≤N, choose n random vertices of a cap-b extremizer at N, and keep only the union of triangles entirely inside the sample. Charge each old edge to one of its triangles, chosen before sampling. It survives whenever those three specified vertices survive. This proves simultaneously
```
M_b(N) ≤ M_b(n) (N)_3/(n)_3,    M_(b+1)(N) ≥ M_(b+1)(n),
```
the latter by padding with isolated vertices. The expectation estimate is exact for cap-one inputs because each edge has only its designated witness. If a peak has relative height ≥η with 0<η≤1, then for 0≤N−n≤η(n−2)/10 the ratio (N)_3/(n)_3 is at most (1+η/10)^3≤1+η/2. Hence Δ_b(N)≥η M_b(n)/2≥η M_b(N)/3. The same argument applies to cap multiples. This is what fills in all intermediate orders rather than just extracting a lacunary sequence. Combining with Behrend gives near-quadratic absolute gaps on the resulting full intervals, with any constant strictly worse than the underlying progression-free exponent.

## A wider relative block by letting the bad orders choose the clock

[Hadamard's bad-order selection](https://github.com/eliottcassidy2000/math/commit/9882d24796ac37415384c506020902d0a4a3bc52) improves the interval length at the first relative floor. Put h(x)=x/[log x (log log x)^(1+ε/2)]. If every sufficiently late block [N,N+floor(h(N))] contained an order where g_b is below the first displayed threshold, choose a bad starting order n, then choose the next bad order in the block starting at n+ceil(h(n)). The strides now lie between h(n) and (2+o(1))h(n); the squared relative strides still sum, and g_b at every selected order is O(t²). This contradicts the multiplicative product. Thus there are infinitely many blocks of length Ω(h(N)) at the first relative floor. The same selection works with bad orders restricted to any fixed progression if the conclusion sought is a whole block of good orders *in that progression*. In the unrestricted case every integer in each block is good. Unlike the persistence inequality, this argument does not anchor the long block to an already selected peak.

## Exact replay

The script checks the two finite transfers on all supported graphs through five vertices. It gives 3,032 restrictions, 6,136 lifts, and 84 exact cap-one restriction expectation identities. The limiting argument is analytic, not an inference from this census.

```js
const assert=(x,s)=>{if(!x)throw Error(s)};
const pairs=n=>Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,j)=>[i,i+j+1])).flat();
const matrix=(n,E)=>{const A=Array.from({length:n},()=>Array(n).fill(false));for(const [i,j] of E) A[i][j]=A[j][i]=true;return A};
const book=(A,i,j)=>A[i].reduce((s,b,h)=>s+(b&&A[j][h]?1:0),0);
const subset=(n,m)=>Array.from({length:n},(_,i)=>i).filter(i=>m>>i&1);
let restrictions=0,lifts=0,sharp=0;
for(let n=3;n<=5;n++){
 const P=pairs(n);
 for(let mask=1;mask<1<<P.length;mask++){
  const E=P.filter((_,i)=>mask>>i&1),A=matrix(n,E),bs=E.map(([i,j])=>book(A,i,j));
  if(bs.includes(0))continue;
  const b=Math.max(...bs), K=1+2*(1+4*b)*b*(b-1);
  for(let k=3;k<=n;k++){
   let sum=0,count=0;
   for(let z=1;z<1<<n;z++){
    const S=subset(n,z); if(S.length!==k)continue;
    sum+=E.filter(([i,j])=>S.includes(i)&&S.includes(j)&&S.some(h=>A[i][h]&&A[j][h])).length;
    restrictions++; count++;
   }
   const lhs=sum*n*(n-1)*(n-2),rhs=count*E.length*k*(k-1)*(k-2);
   assert(lhs>=rhs,"witness restriction");
   if(b===1){assert(lhs===rhs,"one page equality");sharp++}
  }
  for(let d=0;d<=n;d++){
   let sum=0,count=0;
   for(let z=0;z<1<<n;z++){
    const S=subset(n,z); if(S.length!==d)continue;
    const parent=[...subset(n,(1<<n)-1),...S];
    const F=pairs(n+d).filter(([i,j])=>A[parent[i]][parent[j]]);
    const L=matrix(n+d,F);
    const valid=(i,j)=>L[i][j]&&book(L,i,j)<=b+1;
    const H=F.filter(([i,j])=>valid(i,j)&&L[i].some((v,h)=>v&&valid(i,h)&&valid(j,h)));
    const B=matrix(n+d,H);
    for(const [i,j] of H)assert(book(B,i,j)>=1&&book(B,i,j)<=b+1,"lift cap");
    if(d===n&&b===1)assert(H.length===4*E.length,"exact double");
    sum+=H.length;count++;lifts++;
   }
   assert(sum*n*n>=count*E.length*((n+d)**2-K*d*d),"fractional clone");
  }
 }
}
console.log({restrictions,lifts,sharp});
```
