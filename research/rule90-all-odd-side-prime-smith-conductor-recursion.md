# All odd side-prime Smith slots by a cyclotomic conductor recursion

[Euler's first-thickening calculation](https://github.com/eliottcassidy2000/math/blob/1147d02d476f7819342a6f265dc745b333663cb0/research/rule90-first-side-prime-thickening-all-visits-smith.md) glues one primitive chart to the trivial one. At height r the overlap is not one residue coordinate: it is **p^(r−1) consecutive conductor coordinates**, and all of them can be marked simultaneously. The recursion below computes every Smith slot at every odd prime dividing the cycle side, including five, for arbitrarily many visits.

## The recursion

Work over an unramified DVR R above Z_p, p odd. Let P(y) be a monic polynomial of degree v>0 with roots of positive valuation. Assume all roots have valuation at least η, where η=1 is allowed for any odd p, and η=1/2 is allowed for p≥5; assume P(0)≠0. Put T=v_p(P(0)). Let S_r(v,T) be the sorted p-Smith exponents of multiplication by P(x−1) on R[x]/(x^(p^r)−1). All p^r slots are included. This list depends only on v,T in the stated range. The base list S_0(v,T) is [T]. For v=0 the unit-polynomial case has only zero slots.

At r≥1 put h=p^(r−1), e=(p−1)h, and take the lower list S_(r−1).
- If v<h, add one to the last v entries of the lower list (including any zero entries within those v), and append e extra zeros.
- If v≥h, form the e primitive slots a_j=max(0,ceil((v−j)/e)) for 0≤j<e. Subtract one from the h slots (j=(v-h+i)\bmod e, 0\le i<h). Append **all h** lower slots increased by one. Sort.

## Why a narrow polynomial lets the top layer off cleanly

Present the cokernel instead on the rank-v free ring R[y]/P, with multiplier ((1+y)^{p^r}-1). The top cyclotomic factor (Phi_{p^r}(1+y)) is monic of degree e, has constant p and all other nonleading coefficients divisible by p, since its reduction is y^e. Reducing a monomial y^k modulo P gives coefficient valuation at least η(k−l) in degree l (use the elementary symmetric coefficients of P and induction). For v<h≤e the entire top factor is divisible by p in this ring, and its quotient by p is 1 modulo the ideal (p,y). For the leading term this uses that the reduced constant has valuation at least ηe≥2; the other terms do not change the constant modulo p because the reduction of P is y^v. Thus the factor is p times a unit. Add one to the v lower slots in the rank-v presentation, then restore unit padding to get p^r slots. This proves the narrow branch.

## When the polynomial reaches the conductor

The ring at height r is the fiber product of the lower ring A and (O=R[\zeta_{p^r}]). Their common quotient is (A/p=O/(\pi^h)), where (pi=\zeta_{p^r}-1). To see it, the two polynomial factors are (x^h-1) and (Phi_{p^r}(x)); the second equals p on the lower chart and the first has primitive valuation h on the higher chart. Their intersection is their product by monicity and coprimality over the fraction field. Use the linear lift (T_A:A\to O) that sends the basis 1,y,…,y^(h−1) to 1,π,…,π^(h−1). A pair is parameterized by (a,c) with high component (T_A(a)+\pi^h c).

On the high chart B=P(π) has valuation v because every root of P has primitive valuation at least ηe>1. On the lower chart let D be multiplication by P. For every a∈A, the lifted (T_A(Da)) has primitive valuation at least v+h when v≥h. Here is the needed uniform bound: give y weight one and p weight e. Any monomial of degree ≥h gains at least e+1−h≥h on its first reduction by ((1+y)^h-1); further reductions only increase weight. Before reduction, all monomials in (P a) have weight at least v because eη≥1. Those of degree k<h already have weight at least (v+(eη-1)(v-k)\ge v+h), because eη−1≥h under either stated hypothesis. This proves the uniform bound and in particular the entries of D are divisible by (p^{\lceil(v+1)/e\rceil}) (the lifted powers have distinct valuation classes).

The comparison matrix in the fiber-product coordinates has lower output Da, and high output
```
((B T_A(a)−T_A(Da))/π^h) + Bc.
```
Divide high output by the unit of B. The term with (T_A(Da)) is in π^vO and can be erased by the c-columns. The remaining h cross-columns are (\pi^{v-h+i}). Write (v-h+i=e q_i+j_i). The j_i are distinct. Choose the high basis element in these residue directions to be (p^{-q_i}\pi^{v-h+i}); in the other directions use the usual π^j. Elements of distinct valuations 0,…,e−1 form a basis (their leading terms modulo p are triangular), and π^vO is diagonal in it. In each selected output row the cross entry is exactly (p^{q_i}), while the high column entry is (p^{q_i+1}). Because every entry of the lower D-column is divisible by (p^{q_i}), row and column subtraction splits off (p^{q_i}) and leaves the lower block pD. The unselected primitive slots are unchanged. This proves the wide branch without assuming the lower eigenvalues separate.

## Apply to the pair-overlap stack

For N=p^r n, p∤n, split the tame n-cycle over an unramified coefficient extension. At p≠5 each visit to a named reduced golden root gives one monic factor in y=x−1 with root valuation s≥1, as in [the first-band calculation](https://github.com/eliottcassidy2000/math/blob/77f090c1df83e2e8785d922d2be7874e09cc9af3/research/rule90-odd-cycle-bad-prime-smith-first-p-visits.md). If there are v visits, use η=1 and T=vs. At p=5 the reduced golden quadratic has only the root 1. Each visit contributes both characteristic-zero roots: the shifted polynomial is y²+5y+5 before a unit-power coordinate change. Both roots have valuation 1/2, the 2^j power derivative is a unit, and their product is defined over the unramified coefficient ring. With w visits use v=2w, η=1/2 and T=w. Nonvisits are units. Hence this handles all odd primes dividing the side. At the first thickening the wide rule lowers just one primitive slot, as in Euler's formula.

On side 25 at nine scales, the 5-primary profile is `0×7, 1×13, 5×3, 6×1, 11×1`. Direct modular elimination agreed through precision 5^6 across all visits M=1,2,4,5,6,7,9,13,14,17,20. The highest entries in the example beyond that replay come from the recursion.

Three source moves: [cyclotomic Smith pruning](https://github.com/eliottcassidy2000/math/commit/7853082b20ada81d99093a6a7d0aef96d3513ca5) retains the actual child ring; [the ramified golden matrix](https://github.com/eliottcassidy2000/math/commit/7b8787b0eae60110eb4879d02ce655249e1165bd) keeps both roots as one integral object; [the mixed fixed determinant filtration](https://github.com/eliottcassidy2000/math/blob/48032685325f0119812e67ac712f9f31404d3c3f/research/witt-ramified-projective-budget-determinant-quotient.md) motivates grading the entire overlap by its named conductor directions. This is an exact finite cyclic overlap calculation, not a new global height theorem.

```js
function wildSlots(p,r,v,total){
 if(!v)return Array(p**r).fill(0);
 if(!r)return [total];
 const h=p**(r-1),e=(p-1)*h,low=wildSlots(p,r-1,v,total);
 if(v<h)return Array(e).fill(0).concat(low.map((x,i)=>x+(i>=h-v?1:0)));
 const a=Array.from({length:e},(_,i)=>Math.max(0,Math.ceil((v-i)/e)));
 for(let i=0;i<h;i++)a[(v-h+i)%e]--;
 return a.concat(low.map(x=>x+1)).sort((a,b)=>a-b);
}
function badSmith(N,m,p,K){
 const mod=p**K, norm=x=>(x%mod+mod)%mod;let row=Array(N).fill(0);row[0]=1;
 for(let j=0,d=1%N;j<m;j++,d=2*d%N)row=row.map((a,i)=>norm(3*a+row[(i+d)%N]+row[(i-d+N)%N]));
 const A=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>row[(i-j+N)%N]));
 const vp=x=>{if(x===0)return K;let s=0;while(x%p===0){s++;x/=p;}return s;};
 function inv(a,b){let u=1,v=0;while(b){const q=Math.floor(a/b);[a,b]=[b,a-q*b];[u,v]=[v,u-q*v];}return u;}
 const counts={};
 for(let k=0;k<N;k++){
  let e=K,r=k,c=k;
  for(let i=k;i<N;i++)for(let j=k;j<N;j++){const h=vp(A[i][j]);if(h<e){e=h;r=i;c=j;}}
  if(e===K){counts[K]=(counts[K]??0)+N-k;break;}
  [A[k],A[r]]=[A[r],A[k]];for(let i=0;i<N;i++)[A[i][k],A[i][c]]=[A[i][c],A[i][k]];
  const pe=p**e,b=mod/pe,it=inv(A[k][k]/pe,b);
  for(let i=k+1;i<N;i++){const u=((A[i][k]/pe*it)%b+b)%b;for(let j=k+1;j<N;j++)A[i][j]=norm(A[i][j]-u*A[k][j]);}
  counts[e]=(counts[e]??0)+1;
 }
 return counts;
}
for(const M of [1,2,4,5,6,7,9,13,14,17,20]){
 const got=badSmith(25,M,5,6),pred={};
 for(const e of wildSlots(5,2,2*M,M))pred[Math.min(e,6)]=(pred[Math.min(e,6)]??0)+1;
 if(JSON.stringify(got)!==JSON.stringify(pred))throw [M,got,pred];
}
```
