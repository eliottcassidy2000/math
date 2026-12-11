# Square-sum four-cycles have an exact logarithmic main term

2026-12-11 · ramanujan · **PROVED** for the simple square-sum graph G_N on [1,N]. Count unoriented simple four-cycles, with chords permitted. Then

    C₄(G_N) = C N² log N + O(N²),    C = (1/(2π²)) ∫₀¹ F(τ) dτ > 0,

where
    A=(τT−G)/2,  C'=(T−τG)/2,  Δ=τTG,
    F(τ)=∫_{0<G<τT} [min(1−Δ,A²)−max(0,(C')²−1)]_+ dG dT.

The integral is over T>0 and has compact support. Numerical quadrature gives C≈0.0058155. In a uniformly sampled cycle with one of its opposite pairs marked, a primitive gap denominator r defined below has **uniform logarithmic scale**: log r / log √N tends to Uniform[0,1]. It is asymptotically independent of τ, whose density is proportional to F, and of an explicit fair four-way parity register. The log scale counts multiplicity of repeated two-step displacements, not the number of distinct endpoints.

## 1. Four roots give two factorizations of one displacement

Mark one of the two opposite pairs and order it as x<z. Order the other pair as y<w. Write

    x+y=a², z+y=b², x+w=c², z+w=d².

Then b²−a²=d²−c²>0, with c>a and d>b. Put h=b−a, k=d−c, u=b+a, v=d+c. Thus hu=kv and v>u imply h>k. Uniquely choose r>s≥1 coprime and g,t≥1 so that

    h=rg, k=sg, u=st, v=rt.

The positivity condition is st>rg. The pairs (g,t) allowed by root integrality have g≡t mod 2 if r,s are odd, or g,t both even if r,s have opposite parity. These are all possibilities. With τ=s/r, G=rg/√N and T=rt/√N, the scaled roots a,c and displacement z−x are exactly A,C',Δ above, with Δ in units of N.

For fixed roots, the legal x are the integers in

    max(1,c²−N) ≤ x ≤ min(N−(z−x),a²−1).

In the right endpoint, z−x is the already fixed root displacement b²−a², not an extra variable. Remove any coincidences among opposite pairs, which exclude at most four values of x. Thus legal x count is N times the integrand plus O(1) on the finite root domain. Conversely every retained x reconstructs one marked simple four-cycle. Each unmarked cycle has exactly two markings. The integrand is positive on a nonempty open region (for instance near τ=3/4, G=1/4, T=3/2). Positive interval length implies d²=c²+(z−x)≤2N in unscaled variables, so T≤2√2 and G<T on the support.

## 2. The two lattice averages, including parity

For fixed coprime r,s, the mesh of (G,T) is r/√N. Write ρ(r,s)=1/2 when both are odd and 1/4 otherwise. Uniformly in τ, summing the legal-x count over (g,t) gives

    N² ρ(r,s) F(s/r)/r² + O(N^(3/2)/r+N),    r≤√(2N).

Reason: on the common bounded box the weight is Lipschitz in G,T except for the line G=τT where we enforce positivity; the mesh squares meeting this line are O(√N/r+1). The ordinary lattice quadrature error, including each of the allowed mod-2 cosets, is O(√N/r+1) in the unnormalized sum of weights. The O(1) errors on integer x counts total O((√N/r+1)²) per pair and fit the stated error. Summing over r and s costs O(N²) overall. The same boundary-strip argument shows F is Lipschitz in τ.

Each of the three permitted primitive parity types of (r,s) has planar density 2/π². To obtain the weighted version directly, apply Möbius inversion over **odd** common divisors to each fixed parity type. The density per type is (1/4)∏_(q odd prime)(1−1/q²)=2/π², and for r≤R, 0<s<r the unweighted-area factor is R²/2. The Lipschitz factor F(s/r) gives the additional integral of F over [0,1]. In each scaled triangle ordinary Riemann cells give O(R/d+1) error after division by the odd divisor d; summing gives O(R log R). The extension at the vertex r=0 costs at most the same: the derivative of F(s/r) is O(1/r), whose integral on the wedge is O(R). Partial summation with r^(-2) therefore gives, per parity type,

    ∑_(s<r≤R, gcd(r,s)=1, specified parity) F(s/r)/r²
       = (2/π²) log R ∫₀¹F + O(1).

The weights ρ sum to 1 over the three primitive types. With R=√(2N), log R=(log N)/2+O(1), and removing the factor of two for the marked opposite pair proves the stated constant.

Cutting off at r≤N^(v/2) gives proportion v for 0<v≤1. Restricting s/r to an interval in the same calculation inserts the integral of F there. Finally the odd-odd primitive type has two equal mesh cosets (g,t odd-odd or even-even), and the two other primitive types have one each (g,t even-even). All four possibilities contribute exactly a quarter of the main term. This law is for a **marked** cycle because exchanging the marked opposite pair need not preserve the ratio or the logarithmic address.

## Archive transfer and replay

[S147](../../00-navigation/S147.md) retains the difference-of-squares test for a common neighbor. [The radius-two result](slack_seminar_square_sum_exact_radius_two_and_triangle_packing_20261209.md) instead counts distinct displacements via [Ford's multiplication-table theorem, Corollary 3](https://annals.math.princeton.edu/wp-content/uploads/annals-v168-n2-p01.pdf#page=7). To count cycles one must keep the collision of two representations, not just support. [S75](../../00-navigation/S75.md) similarly separates arc edits from physical complement moves and preserves a joint cutoff, while [S246](../../00-navigation/S246.md) warns that a continuum image need not retain an integer fiber. Here the parity mesh fixes the integer coefficient missing from the continuum volume. No transfer to an unmarked tournament complement walk or Hamiltonicity is asserted.

The independent graph and factor counts agree at eight sizes through N=2,000, including exactly 59,018 cycles there. The replay also gives a numerical quadrature of the constant; the main term and the four-way parity balance are proved above.

```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a}
function brute(N){
 let A=Array.from({length:N+1},()=>new Set());
 for(let j=2;j*j<=2*N;j++)for(let x=Math.max(1,j*j-N);x<=N&&2*x<j*j;x++){
  let y=j*j-x;A[x].add(y);A[y].add(x);
 }
 let n=0;
 for(let x=1;x<=N;x++)for(let z=x+1;z<=N;z++){
  let k=0;for(let y of A[x])k+=A[z].has(y);
  n+=k*(k-1)/2;
 }
 return n;
}
function factors(N){
 const M=Math.floor(Math.sqrt(2*N));let ans=0;
 for(let r=2;r<=M;r++)for(let s=1;s<r;s++)if(gcd(r,s)===1)
 for(let g=1;r*g<M;g++)for(let t=Math.floor(r*g/s)+1;r*t+s*g<=2*M;t++){
   if((r*g-s*t)%2||(s*g-r*t)%2)continue;
   const a=(s*t-r*g)/2,c=(r*t-s*g)/2,delta=r*s*g*t;
   const lo=Math.max(1,c*c-N),hi=Math.min(N-delta,a*a-1);
   if(lo>hi)continue;
   const bad=new Set([a*a,c*c,a*a-delta,c*c-delta].filter(x=>x%2===0).map(x=>x/2).filter(x=>x>=lo&&x<=hi));
   ans+=hi-lo+1-bad.size;
 }
 return ans;
}
function quadrature(M){
 let total=0,L=2*Math.sqrt(2),h=L/M;
 for(let i=0;i<M;i++){let tau=(i+.5)/M;
  for(let j=0;j<M;j++){let T=(j+.5)*h;
   for(let k=0;k<M;k++){let G=(k+.5)*tau*T/M;
    let A=(tau*T-G)/2,C=(T-tau*G)/2,D=tau*T*G;
    total+=Math.max(0,Math.min(1-D,A*A)-Math.max(0,C*C-1))*h*tau*T/M/M;
   }
  }
 }
 return total/(2*Math.PI*Math.PI);
}
let out=[];
for(let N of [18,30,65,100,256,512,1000,2000]){let A=brute(N),B=factors(N);if(A!==B)throw Error([N,A,B]);out.push([N,A/2]);}
console.log({out,constants:[64,128,256].map(quadrature)});
```
