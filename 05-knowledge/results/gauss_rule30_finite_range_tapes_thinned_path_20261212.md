# Rule 30 parity mixing on finite-range correlated tapes

December 12, 2026. This joins the [shared-endpoint rank argument](https://github.com/eliottcassidy2000/math/commit/1da1ddd128e3a771bcf9b93bee5b01a443863600) and the [affine-read argument](https://github.com/eliottcassidy2000/math/commit/1cf689028211c34e4edab7ae5efb315bc8a33f67) on genuinely dependent input. It concerns total weight parity of random cyclic tapes, not the single-seed center, short recurrent orbits, or an absolute shtuka.

## Statement

On an m-site circle let the positive input law factor into cyclic local potentials with scope of diameter at most R (for example a strictly positive nearest-neighbor transfer matrix). Suppose its single-site full conditional probabilities of both values are at least eta>0, uniformly. The single-site bound then holds under partial conditioning on other sites, by averaging. Let P_j be the total parity after j Rule 30 updates. For a character with latest nonzero time s≤t and any added linear input twist, condition on any feasible adaptive transcript pinning k coordinates. Put B=max(0,floor(m/(4t+R))−k). For t≥1 the absolute signed mean is at most (1−2 eta^(max(1,s)+1))^B.

If s≥1 and D=2s−1>R, a sharper bound is lambda^K, where n=floor(m/D)−2 (use this bound only when n≥1), K=max(0,n−k−floor(k(n+1)/m)), beta=2 eta, p=eta^(s−1), and lambda is the larger root of

    X² − (1−beta p)X − beta p(1−beta/2) = 0.

One can also condition on a feasible adaptive affine transcript of additional rank h, ignoring equations already fixed by the pins. Multiply either bound by eta^(−h), or by the exact reciprocal conditional mass if known; cap at 1. For positive-time parities one may include P_0 as one of these affine equations. Coordinate and affine queries may be interleaved because their values fix the later queries on that transcript.

For each fixed R, eta and epsilon>0, the first bound gives relative error o(1) for every parity history through t≤(1−epsilon)log_(1/eta)m, uniformly over k≤m/[2(4t+R)] pins and h=o(m eta^t/t) additional affine queries. When some parities are held fixed by those extra equations, the uniform-law conclusion is for the remaining output parities with positive latest times (or the full history if no output parity is conditioned on). This follows from Fourier inversion, since sum over nonzero characters is bounded by 2^(t+1) times the largest nontrivial bound.

## Proof

By left permutativity, after summing around the ring the time-s parity has a local expression of span 2s−1. In the character with latest time s, the mixed coefficient across endpoints at distance 2s−1 comes from the unique oriented local interval between them; earlier parities and a linear input twist do not contribute. As in the linked fair-tape proof, the coefficient is the product of s−1 gates, each affine with coefficient one in a distinct fresh leftmost bit. When all nonpivot bits are fixed there is exactly one joint assignment of the s−1 pivot bits making every gate fire, by triangular substitution. This remains true under arbitrary boundary conditions. The probability of that specific assignment is at least p=eta^(s−1); reveal the pivot values sequentially and use finite energy. An identical lower bound applies after conditioning on gate events in disjoint interiors, since no such event constrains a pivot coordinate.

For the coarse estimate, use intervals of length 2s starting every 4t+R sites and drop ones containing a pin. Condition on everything except the endpoints of the surviving pairs. Distinct pairs are independent under that conditioning, since no local input potential meets two pairs. The parity polynomial splits into a sum of pair terms plus a constant. A firing pair contributes signed magnitude at most 1−2 eta²: both signs occur for a Boolean polynomial with mixed coefficient 1, and every pair assignment has conditional probability at least eta², whether or not its coordinates interact. The firing indicators on the interiors stochastically dominate independent Bernoulli(p) variables, by the successive conditional lower bound above and a shared-uniform coupling. Average the product of the bounds. For s=0, take one separated free site per surviving interval; each contracts by 1−2 eta and this implies the stated weaker bound.

For the sharper bound keep a path of n+1 candidate endpoint sites at spacing D, with a longer closing gap. Translate the path so at most floor(k(n+1)/m) pins hit these sites. A pin contaminates at most one bond interval, or two if it is a shared endpoint, so there are at least K clean bonds. Condition on all except the unpinned endpoint sites. They are independent since D>R. Each conditional Bernoulli law is a mixture of a fair coin of weight beta and a residual coin. Use independent fair-coin flags, then fix the residual sites too. The remaining parity is a quadratic path polynomial with arbitrary linear part. Its signed mean is bounded by 2^(−M), with M the maximum matching size on the path of firing bonds with fair endpoints, by the alternating path rank formula. Dropping dirty bonds only decreases M. The flags can be taken independent of the interiors, whose clean firing indicators dominate iid Bernoulli(p). Thus it suffices to evaluate E[2^(−M)] on each clean component with independent site retention beta and bond retention p.

Greedy matching on a path is maximum. The two states are that the most recent vertex is unavailable, or fair and unmatched. The weighted transfer, with a factor 1/2 upon matching, is

    [ 1−beta              beta       ]
    [ 1−beta+beta p/2     beta(1−p)  ].

For a component of q bonds the expectation a_q has initial values a_0=1 and a_1=1−beta²p/2, and satisfies the characteristic recurrence. If f is the characteristic polynomial, f(a_1)=(beta²p/2)(beta²p/2−beta p)≤0. Thus a_1 lies between the two roots nu≤0≤lambda. Write a_q as a convex combination of lambda^q and nu^q; since the trace is nonnegative, |nu|≤lambda and a_q≤lambda^q. Multiply over clean components. No multiplicative loss per component is incurred. This reduces exactly to the fair-input path eigenvalue when beta=1, and (for fixed beta) 1−lambda=(beta²/2)p+O(p²) as p decreases to zero.

Finally the indicator of a rank-h affine flat is the signed mean of its 2^h linear characters. Its joint moment with the target character is at most the uniform twisted bound, even for a nonuniform underlying law. Select h pivot coordinates in the flat equations: for every assignment of the other nonpinned coordinates, exactly one assignment of those pivots satisfies the equations, so the flat's conditional probability is at least eta^h. This proves the conditioning factor without assuming the affine replies are uniform.

The separation hypothesis matters. Finite energy alone does not imply even time-zero mixing: weighting fair words by 1+c(−1)^P0 with fixed 0<c<1 gives eta=(1−c)/2 but time-zero bias exactly c on every ring. The feature that lets the transfer survive correlations is the conditional factorization of separated endpoint sites, not unconditional independence of bonds.

## Exact replay

Checks 704 real-tape character bounds (zero twist in the replay; the proof allows any twist) on four transfer matrices, with coordinate and affine conditioning, and 699,048 literal site/bond configurations against the two-state transfer. No floating-point comparisons enter the checks.

```js
const parity=x=>{let b=0;for(;x;x&=x-1)b^=1;return b;};
function step(x,m){
 const l=((x<<1)&((1<<m)-1))|(x>>(m-1)),r=(x>>1)|((x&1)<<(m-1));
 return l^(x|r);
}
let checks=0, moments=0;
for(const [A,B,C,D] of [[1,1,1,1],[1,1,1,2],[2,1,1,3],[4,1,1,4]]){
 const W=[[BigInt(A),BigInt(B)],[BigInt(C),BigInt(D)]];
 // Compute the exact minimum over the four two-sided boundary patterns.
 let a=1n,b=2n;
 for(let u=0;u<2;u++)for(let v=0;v<2;v++)for(let i=0;i<2;i++){
  const c=W[u][i]*W[i][v],d=W[u][0]*W[0][v]+W[u][1]*W[1][v];
  if(c*b<a*d)[a,b]=[c,d];
 }
 for(const m of [8,10,12,14]){
  const t=Math.floor(m/4);
  const table=Array.from({length:4},()=>Array(1<<(t+1)).fill(0n)),mass=[0n,0n,0n,0n];
  for(let x=0;x<1<<m;x++){
   let w=1n,j=x,h=0;
   for(let i=0;i<m;i++)w*=W[(x>>i)&1][(x>>((i+1)%m))&1];
   for(let i=0;i<=t;i++){h|=parity(j)<<i;j=step(j,m);}
   // 0: all words; 1: pin x0=0; 2 and 3: further arbitrary affine partition.
   const k=(x&1)?[]:[1,2+parity(x & ((1<<m)-2))];
   for(const z of [0,...k]){
    mass[z]+=w;
    for(let u=0;u<table[z].length;u++)table[z][u]+=parity(u&h)?-w:w;
   }
  }
  for(let z=0;z<4;z++)for(let u=1;u<table[z].length;u++){
   const s=Math.floor(Math.log2(u)),S=BigInt(Math.max(s,1)+1);
   const L=BigInt(Math.max(0,Math.floor(m/(4*t+1))-(z?1:0)));
   const d=b**S,n=d-2n*a**S,c=table[z][u]<0n?-table[z][u]:table[z][u];
   if(c*d**L*(z>=2?a:1n)>mass[z]*n**L*(z>=2?b:1n))throw Error([m,z,u]);
   checks++;
  }
 }
}
for(const [a,b,c,d] of [[1n,1n,1n,2n],[1n,2n,1n,2n],[1n,3n,2n,3n],[3n,4n,1n,5n]]){
 for(let n=0;n<=8;n++){
  let total=0n;
  for(let vertices=0;vertices<1<<(n+1);vertices++)for(let bonds=0;bonds<1<<n;bonds++){
   let r=0;
   for(let i=0;i<n;i++)if((vertices>>i&3)===3&&(bonds>>i&1)){r++;i++;}
   let w=1n<<BigInt(n-r);
   for(let i=0;i<=n;i++)w*=vertices>>i&1?a:b-a;
   for(let i=0;i<n;i++)w*=bonds>>i&1?c:d-c;
   total+=w;moments++;
  }
  let u=b-a,v=a;
  for(let i=0;i<n;i++)[u,v]=[2n*d*(b-a)*(u+v)+a*c*v,2n*a*d*u+2n*a*(d-c)*v];
  if(total!==u+v)throw Error('transfer');
 }
}
console.log({checks,moments});
```
