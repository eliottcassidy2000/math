# Pass207 — Weil barrier and the missing third-largest critical rank
Roots: finite Artin cutoff, cyclic simplex shell, common-grid peak balance. Pure math.

Let P be nonconstant difference-defect polynomial of even degree d=p-1-m (passes205–206), complement so k<=floor(p/2). Then -P(a) has integer representative c(a)∈[0,k-1]⊂[0,p/2) at all a≠0. Write θ_a=2π c(a)/p. On this semicircle, sin θ>=0 and 2 sinθ+cos2θ>=1. Weil's additive-character bound for polynomial degree d<p (https://doi.org/10.1073/pnas.34.5.204, standard bound (d-1)sqrt(p)) at frequencies 1,2 gives
p-1 <= 2 Σ_(a≠0) sinθ_a + Σ_(a≠0) cos2θ_a <=3(d-1)sqrt(p)+3.
Thus p-4 <= 3(d-1)sqrt(p), a square-root gap from maximal p-primary rank for all non-difference-set offsets. It uses finite-field RH rather than assuming anything about primes in Z.

Apply to d=4: p<=88 (largest eligible prime83). Then finite exhaustive polynomial scan suffices, rather than enumerating all subsets through p83. Parameterize P(a)=A a⁴+B a²+C, A≠0, C=k(k-1) modp (value at zero). Require c(a)=-P(a) modp integer <k on all a≠0 and Σ c=k(k-1). Exact replay:
```js
for(let p=7;p<=83;p+=2){
 if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0))continue;
 let sol=[];
 for(let k=2;k<=(p-1)/2;k++)for(let A=1;A<p;A++)for(let B=0;B<p;B++){
  let C=k*(k-1)%p,s=0,ok=true;
  for(let x=1;x<=(p-1)/2;x++){
   let y=x*x%p,c=(p-(A*y*y+B*y+C)%p)%p;
   if(c>=k){ok=false;break}s+=2*c;
  }
  if(ok&&s===k*(k-1))sol.push([k,A,B,C]);
 }
 if(sol.length)console.log(p,sol)
}
```
Only p7 (9 candidates at k2,3), p13 (3 candidates at k5, all B0), p17 (4 candidates at k8, all B0) survive. p13 k5 rank p-6=7 impossible by pass204. At p17, check all k8 subsets containing zero (translation loses nothing), compute pair difference counts and compare to candidates A=6,7,10,11, C=5, B0. Zero matches (11440 translates-containing-zero tested, namely binom(16,7)).
Thus **rank p-6 never occurs at any prime p>=11**. Together with pass206, nonmaximal rank is <=p-8 for p>=11, and the asymptotic square-root gap holds generally. p7 does allow rank1=p-6. Exact finite verification uses only coefficient scans and one small subset test; no novelty priority asserted.
