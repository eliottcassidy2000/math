# The minimum cutoff for a universal one-parameter read of two mixed marks

In [Fermat's universal-probe problem](https://github.com/eliottcassidy2000/math/commit/f4beeb32d23fff8ab4b442b62a057220c06aa260), source variables have p-power nilpotence and the probe may substitute arbitrary polynomials into one target variable with cutoff B. For two inputs with cutoffs P≤Q, the **exact minimum B** retaining all the directions individually visible to one parameter at once is
```
B = P Q .
```
This is an optimal target cutoff even among nonlinear probes, and it preserves the whole visible quotient, not just one marked monomial.

## Boundary-fiber lower bound, allowing every polynomial

Let D_i=p^e_i, D=max D_i and k_i=D/D_i. For one parameter, the digit-packing criterion is simply weighted degree W(a)=sum_i k_i a_i < D. Necessity is the sum of all bin pieces. Sufficiency is automatic in one bin when that sum is below capacity. In fact any one-variable output with u^B=0 has valuation v_i≥ceil(B/D_i) on the image of t_i (or that image is zero); the leading term of a p-power cannot cancel. For all the independent basis monomials with W=D−1, image valuation is at least ceil(B(D−1)/D)=B−floor(B/D). These images lie in a suffix of dimension at most floor(B/D). Thus if M is the number of monomials on that weighted boundary, every faithful read needs B≥DM.

For two variables of cutoffs P and Q the boundary has P monomials: for each 0≤a<P set b=Q−1−(Q/P)a. Therefore B≥PQ.

## Sharp physical map and a general compressed construction

At B=PQ choose
```
x -> u^(Q+1),       y -> u^P .
```
The image exponent is P W(a,b)+a, so quotient and remainder modulo P recover W and a, and hence b. All visible words land below B; all other words vanish. Both defining nilpotences are respected. The arithmetic here is exactly a weighted-height register and one remainder register.

More generally choose an index j with k_j=1, put N=product_(i≠j) D_i, and tag the other exponents in mixed radix with weights ω_i so that Σ_(i≠j) ω_i a_i < N is injective. Put ω_j=0. The map
```
t_i -> u^(N k_i + ω_i),   B=DN=product_i D_i
```
reads W and the other exponents by quotient and remainder, then recovers the omitted exponent a_j. This bounds the one-parameter cutoff by the dimension of the *original* box, independently of failure of higher affine probes. The weighted boundary lower bound explains when this is already optimal.

## Nonlinear probes improve the cutoff for three or more equal marks

For equal cutoffs D write M=binom(D+d−2,d−1). The lower bound DM is attained as soon as there are d−1 polynomials f_i whose monomials of total degree at most D−1 are independent modulo u^M. Set t_0=u^M and t_i=u^M f_i. The homogeneous degree slices land in successive disjoint leading blocks of width M. While higher terms can spill into later blocks, injectivity follows by considering the **first nonzero degree** of a linear combination and reading its leading block. The same formula with the independence condition is valid even if f_i has a nonzero constant term.

For example at p=2,D=4,d=3 one has M=10 and the strict optimum is B=40, not the mixed-radix upper bound 64. Take f_1=u and f_2=u²+u³+u⁴+u⁹. At p=3,D=3,d=3 take f_1=u,f_2=u²+u³; the strict optimum is B=18. Every square-zero binary box has exact B=2d (take distinct tags). The rank replay also attains the boundary lower bound for several larger cases below. These finite finds are not a claim that the boundary bound is always attained.

```js
function search(p,D,d,trials){
function pol(m){const V=[];const z=Array(d-1).fill(0);
function f(i,r){if(i===z.length){V.push(z.slice());return;}for(let k=0;k<=r;k++){z[i]=k;f(i+1,r-k);}}f(0,m);return V;}
const V=pol(D-1),N=V.length,one=Array(N).fill(0);one[0]=1;
function rank(xs){const A=xs.map(x=>x.slice());let r=0;for(let i=0;i<N;i++){
 let j=r;while(j<A.length&&!A[j][i])j++;if(j===A.length)continue;
 [A[r],A[j]]=[A[j],A[r]];const t=A[r][i],inv=Array.from({length:p},(_,i)=>i).find(x=>x*t%p===1);
 for(let h=r+1;h<A.length;h++){const a=(A[h][i]*inv)%p;if(a)for(let z=i;z<N;z++)A[h][z]=(A[h][z]+p*p-a*A[r][z])%p;}r++;
}return r;}
function mul(a,b){const z=one.map(()=>0);for(let i=0;i<N;i++)if(a[i])for(let j=0;i+j<N;j++)z[i+j]=(z[i+j]+a[i]*b[j])%p;return z;}
let seed=42023, best=0;
for(let z=0;z<trials;z++){
 const F=Array.from({length:d-1},(_,j)=>one.map((_,i)=>{
  if(!j)return + (i===1);
  if(i<j+1)return 0;
  seed=(Math.imul(seed,1664525)+1013904223)>>>0;return Math.floor(seed/2**32*p);
 }));
 const P=F.map(f=>{const L=[one];for(let h=1;h<D;h++)L.push(mul(L[h-1],f));return L;});
 const r=rank(V.map(v=>v.reduce((b,k,j)=>mul(b,P[j][k]),one)));best=Math.max(best,r);
 if(r===N)return {p,D,d,N,trial:z,F};
}
return {p,D,d,N,best};
}
for(const args of [[2,4,3,500],[2,8,3,500],[3,9,3,500],[3,3,4,500],[2,4,4,500],[5,5,3,500]])console.log(search(...args));
```
