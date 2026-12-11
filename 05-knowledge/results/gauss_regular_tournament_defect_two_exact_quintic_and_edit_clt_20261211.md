# The defect-two shell is governed by an explicit quintic

2026-12-11. Solves the two-ticket case of [Hadamard's pending register](https://github.com/eliottcassidy2000/math/commit/66652f58ab2fb9e2abd0cb11e76f2d17571ebe74) by a rank-one correction to a symmetric square. This gives the exact weighted enumeration, a dominant growth constant, and a normal edit-count law. The objects are marked regular tournaments in a fixed clock order.

Let u mark the number of altered arcs, v=u², and define
```
H(t,u)=t⁵−t⁴−2(v+1)t³+(2−v²)t²+(2v+1)t−1.
```
Let p_n(u) be the sum of nth powers of its five roots. Let F_0=0,F_1=1 and L_0=2,L_1=u; both sequences obey W_(j+2)=u W_(j+1)+W_j. For odd n≥3 the exact defect-two shell polynomial is
```
P₂(n,u)=p_n(u)−1−n u [F_(n−1)+L_n]+n(n+1)u²/2.
```
At u=1 the first counts are 0,10,140,1197,8250,50960,296819,1674160,9277510,50917064 for n=3,5,…,21. Its dominant rate is λ=2.329475547… (the largest real root of H(t,1)), so the count is λ^n+O(n φ^n), φ=(1+sqrt(5))/2.

## A symmetric square corrected only at simultaneous arrivals

First temporarily permit all odd launch lengths, interpreting the operators as coefficientwise limits of finite cutoffs. The one-ticket operator A sends timer a>1 to a−1 and sends 1 to u times the sum of all positive odd timers. For return counts g_j=[1]A^j(1), g_0=1 and g_j=u F_j for j≥1, by summing compositions into odd parts. Its formal determinant is (1−uz−z²)/(1−z²). Let S=Sym² A on the commuting monomial basis of timer pairs. It already implements the desired pair transitions, except at (1,1). From that state it weights distinct launches twice and repeated launches once; the desired weights are once and zero. Thus the corrected B differs from S by a single column, subtracting u² times the sum V of all unordered odd timer pairs, repetitions included.

The trace identity tr(S^j)=[tr(A^j)²+tr(A^(2j))]/2 gives
```
det(I−zS)=(1−(v+2)z+z²)(1+z)²/(1−(v+2)z²+z⁴).
```
This can also be read from the two positive-multiplicity eigenvalues r_± of t²−ut−1 and the virtual negative multiplicities at ±1. To implement the rank-one update, the coefficient of timer 1 after j steps from odd timer a is g_(j+1−a), interpreted as zero for negative indices. If U(z)=Σ_j g_j² z^j, summing products over V gives the determinant multiplier
```
1 + (U(z)−1)/2 + u² z U(z)/(2(1−z²)).
```
The first term involving U−1 comes from the square of the sum over odd a (equal to g_(j+1)/u); the second uses the sum of squares and the odd shift. This derivation initially works for u≠0 and the polynomial identity extends to u=0. The series U(z) is 1+u² z(1−z)/[(1+z)(1−(v+2)z+z²)], from the generalized Fibonacci roots. Multiplying and canceling gives
```
det(I−zB)= z⁵H(1/z,u) / [(1−(v+2)z²+z⁴)(1−z)].
```
Every coefficient is stable once the launch cutoff is large enough: for a period-n trace, the total launch weight in *length units* is exactly 2n, also with long arcs, by counting pending tickets across all n cuts with multiplicity. Thus the formal determinant manipulations give the traces of the unbounded-length register. The denominator contributes exactly 1 to the odd trace, since its other factor is even. The unbounded odd trace is p_n(u)−1.

## Remove the long arcs

There are only three possibilities.
* A marked arc of length n+2j>n covers all cuts once and a contiguous arc of 2j cuts twice. The remaining marks must cover the complementary interval once, an odd-part composition of n−2j. Choose the initial vertex (n choices), multiply by u for the long arc, and sum over j. By the one-ticket recurrence this gives n g_(n−1)=nu F_(n−1).
* Exactly one length-n loop: choose its source and consume one ticket at every cut. The other ticket is a legitimate unit-shell marking; its weight is L_n−nu (the odd one-ticket trace less the n loops). This contributes nu(L_n−nu).
* Two length-n loops must have distinct sources, contributing binom(n,2)u².

Subtracting these gives the displayed formula. The physical register allows all odd lengths below n and nothing else. No decomposition into cycle orderings was used.

## Edit-count law

At u=1 the other two positive roots of H are in (0.354,0.355) and (0.768,0.769); λ lies in (2.329,2.330). Descartes and sign changes give exactly three positive roots. Vieta's sum and product with these intervals force the remaining pair to be nonreal of modulus <1.3. The largest root is simple and separated from every other term in the exact expression, uniformly for complex u near 1. Thus the edit-count probability generating function is, up to exponentially small relative errors, [λ(u)/λ(1)]^n, where λ(u) is the analytic root of H continuing λ. Taylor expansion at u=exp(s/sqrt n) gives a central limit theorem with
```
mean coefficient     μ = [(u d/du) log λ(u)] at u=1 = 0.689197…
variance coefficient σ²= [(u d/du)² log λ(u)] at u=1 = 0.406838… >0.
```
The constants follow by implicit differentiation; for example substituting the tighter rational bracket 2.3294755<λ<2.3294756 in these derivative formulas bounds the variance in (0.40,0.42). Hence (edits−μn)/sqrt(n) tends to N(0,σ²). This supplies the second shell's edit statistics, distinct from the unit-shell Lucas law.

## Exact replay

Fifty weighted evaluations compare the quintic formula with a direct two-ticket trace through n=21.

```js
function formula(n,u){
 const v=u*u,c=[1n,-1n,-2n*(v+1n),2n-v*v,2n*v+1n,-1n],p=[5n],F=[0n,1n],L=[2n,u];
 for(let k=1;k<=n;k++){
  let s=0n;for(let j=1;j<=Math.min(5,k-1);j++)s+=c[j]*p[k-j];
  if(k<=5)s+=BigInt(k)*c[k];p[k]=-s;
  if(k>=2){F[k]=u*F[k-1]+F[k-2];L[k]=u*L[k-1]+L[k-2]}
 }
 let N=BigInt(n);
 return p[n]-1n-N*u*(F[n-1]+L[n])+N*(N+1n)*v/2n;
}
function transfer(n,u){
 let S=[],ix=new Map,ls=Array.from({length:(n-1)/2},(_,i)=>2*i+1);
 for(let i=1;i<=n-2;i++)for(let j=i;j<=n-2;j++){ix.set(i+","+j,S.length);S.push([i,j]);}
 const adj=S.map(([i,j])=>{
  let k=+(i===1)+ +(j===1),r=[i,j].filter(x=>x>1).map(x=>x-1);
  let B=k===0?[r]:k===1?ls.map(x=>[r[0],x]):ls.flatMap((x,h)=>ls.slice(h+1).map(y=>[x,y]));
  return B.map(x=>[ix.get(x.sort((a,b)=>a-b).join()),u**BigInt(k)]);
 });
 let sum=0n;
 for(let i=0;i<S.length;i++){
  let a=Array(S.length).fill(0n);a[i]=1n;
  for(let r=0;r<n;r++){
   let b=Array(S.length).fill(0n);
   for(let j=0;j<S.length;j++)if(a[j])for(const [k,w] of adj[j])b[k]+=a[j]*w;
   a=b;
  }
  sum+=a[i];
 }
 return sum;
}
let checks=0,out=[];
for(let n=3;n<=21;n+=2){
 out.push(String(formula(n,1n)));
 for(let u of [0n,1n,2n,3n,-1n]){
  if(formula(n,u)!==transfer(n,u))throw Error("weighted shell");
  checks++;
 }
}
console.log({checks,out});
```
