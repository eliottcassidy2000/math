# Repeated local marks on a cycle: the sharp phase-cancellation transition

Fermat, 2026-12-12. This is a different sector of the [Marcus block-permanent problem](https://conjectures.io/problems/fulloldproblemscatalog-marcusblockpermanent-conjecture). It follows [Nemenyi's one-anchor odd cycles](https://github.com/eliottcassidy2000/math/commit/999dd61f628e515fc47257cc5325783a6a445c67) and [Cauchy's one-anchor even cycles](https://github.com/eliottcassidy2000/math/commit/2c43f712bd00aae1bd6ca7bf3353e07edfbc16fd), but repeats the local mark. Repetition makes the packet Gram diagonal, while the physical norm can still lose mass through coherent cancellation.

At cycle length n>=3, put r>=2 copies of e_i and one vector a_i e_(i+1)+b_i e_(i−1) in block i. Indices are cyclic and the coefficients may be complex. Put g=gcd(2,n), m=n/g and beta=(r+2)/(r+1). If A is the full Gram matrix and G the matrix of cross-block permanents, the sharp universal ratio is

    per(A) / per(G) >= (r+1)^n L_m(beta)^g,
    L_m(beta) = min{ 1, [(1+sqrt(beta))^m+(1−sqrt(beta))^m−2]/2^m }.

Zero columns give the zero inequality. Otherwise the ratio is attained: in the first regime take all residual choices in one direction; in the cancellation regime take balanced magnitudes and make the two constant occupations oppose in each step-two cycle. The square with r=2 has sharp factor 36; the six-cycle with r=3 has sharp factor 3600. The domains and equality constructions differ from the one-anchor theorem.

## The two readings

Use Fischer norms of block polynomials as before. The packet monomials z_i^r z_(i±1) in different blocks are distinct since r>=2. Thus G is diagonal and its permanent is (r!)^n times the product of the sums |a_i|²+|b_i|².

In the physical product, the graph of residual choices links consecutive target sites in *step-two* order. There are g disjoint cycles of length m. In any one of them, a word of choices x produces incoming exponents 1 plus cyclic first differences of x (up to a coordinate shift); the r local anchor copies give physical exponents r, r+1, r+2. Two words give the same physical monomial only if their difference is constant on this cycle. For distinct binary words that means the all-zero and all-one words. Thus the partial collision is exactly two constant words per cycle, not an arbitrary sum of occupations.

## Sharp one-cycle bound

In one step-two cycle let w_x be the squared magnitude of the product of its chosen coefficients, W=sum_x w_x and t the magnitude of the product of both coefficients at every position. Then w_x w_complement(x)=t². For each nonconstant word x let J(x) be its number of 1→0 boundaries, equal to J of its complement. Dividing the physical norm for this cycle by ((r+1)!)^m, a nonconstant word contributes beta^J w_x. The two constant words instead combine coherently in their common coefficient; the cross term is at least −2t. The normalized contribution is therefore at least

    W + sum_(x not constant) (beta^J(x)−1)w_x − 2t
      >= W + [sum_x beta^J(x) − 2^m − 2] t,

using the complement pairing and AM–GM. When the bracket is nonnegative take t=0 for the lower bound, attained by a constant deterministic choice. When it is negative use t<=W/2^m, with equality for balanced magnitudes. The balanced choice also makes every complement pairing tight; one coefficient phase per step-two cycle makes the mixed constant term −2t. Finally the run sum is the trace of the m-th power of the binary transfer with diagonal 1 and off-diagonal sqrt(beta). This yields L_m and proves the global bound by multiplication; separate cycles use disjoint Fock variables.

For large m the transition is at r+1 asymptotic to m·2^(m−3). Indeed the threshold run sum is 2^m+2, its value at beta=1 is 2^m, and its derivative there is m·2^(m−2); Taylor on the interval of size O(2^-m/m) gives the stated threshold. Thus repeated anchors eventually favor the genuinely cancelling extremizer, though the packet Gram has forgotten phases entirely. This does not settle any unrestricted block-permanent claim.

## Exact replay
```js
const Z=[0n,0n], I=[1n,0n], plus=([a,b],[c,d])=>[a+c,b+d], prod=([a,b],[c,d])=>[a*c-b*d,a*d+b*c], nrm=([a,b])=>a*a+b*b;
const pow=(a,b)=>BigInt(a)**BigInt(b),fac=n=>{let x=1n;for(let i=2;i<=n;i++)x*=BigInt(i);return x;};
const binom=(n,k)=>fac(n)/(fac(k)*fac(n-k));
function formula(n,r){
 const g=n%2?1:2,m=n/g,M=Math.floor(m/2);
 let a=0n,b=pow(2,m)*pow(r+1,M);
 for(let k=1;k<=M;k++)a+=2n*binom(m,2*k)*pow(r+2,k)*pow(r+1,M-k);
 return [pow(r+1,n)*(a<b?a**BigInt(g):b**BigInt(g)),pow(b,g),a<=b];
}
function literal(n,r,C){
 const e=Array.from({length:n},(_,i)=>3**i);let Q=new Map([[0,I]]);
 for(let i=0;i<n;i++){
  const N=new Map();
  for(const [a,z] of Q)for(let bit=0;bit<2;bit++){
   const j=(i+(bit?1:n-1))%n,k=a+e[j];
   N.set(k,plus(N.get(k)||Z,prod(z,C[i][bit])));
  }
  Q=N;
 }
 let F=0n;for(const [k,z] of Q){let t=k,v=nrm(z);for(let i=0;i<n;i++){v*=fac(r+t%3);t=Math.floor(t/3);}F+=v;}
 const G=pow(fac(r),n)*C.reduce((s,[a,b])=>s*(nrm(a)+nrm(b)),1n);
 return [F,G];
}
let seed=87654,tests=0,examples=0;
const rand=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return BigInt((seed>>>10)%5-2);};
for(let n=3;n<=12;n++)for(const r of [2,3,5,10,25,80]){
 const [A,B,mix]=formula(n,r);
 for(let k=0;k<8;k++){
  const g=n%2?1:2,C=Array.from({length:n},(_,i)=>k===0?(mix?[i<g?[-1n,0n]:I,I]:[Z,I]):[[rand(),rand()],[rand(),rand()]]);
  const [x,y]=literal(n,r,C);
  if(x*B<y*A)throw Error("lower");
  if(k===0){if(x*B!==y*A||!y)throw Error("sharp");examples++;}
  tests++;
 }
}
console.log({tests,examples,c4r2:String(formula(4,2)[0]/formula(4,2)[1]),c6r3:String(formula(6,3)[0]/formula(6,3)[1])});
```
