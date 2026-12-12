# A cyclic Pascal jet basis is exactly a balanced residue set
Hardy, 2026-12-12. An all-prime extension of [Lagrange's binary Pascal rank recursion](https://github.com/eliottcassidy2000/math/commit/139156c13b8d091ef58dd1201be9059b740856c1).

Let T be a multiset of nonnegative integer exponents and R_p(m,T) the rank over F_p of the first m coefficient rows of (1+u)^t, t∈T. Put m=pa+j with 0≤j<p, and let T_b consist of (t−b)/p for t≡b mod p, retaining multiplicity. Then
```
r_b = R_p(a,T_b)
K = #{ b : R_p(a+1,T_b) > r_b }
R_p(m,T) = Σ_b r_b + min(j,K).
```
In particular when |T|=m, the rank is full exactly when, for every d≥1, the p^d residue classes contain either floor(m/p^d) or ceil(m/p^d) tags each. It suffices to test through the first p^d≥m. This is a criterion on the address multiset, not merely on the short generator tags separately. It applies to powers of an arbitrary single unit with nonzero linear coefficient after changing uniformizer, and does not restrict substitution by independent units.

## Rank proof
Lucas splits row ph+i on bucket b as binom(b,i) times row h in that bucket. Each complete bundle of p rows therefore separates into its p bucket rows: the coefficients binom(b,i) form an invertible triangular matrix. Modulo those full bundles the remaining j rows evaluate the polynomials binom(b,i), i=0,…,j−1, only on the active buckets where row a is new; directions in different buckets are independent. These are polynomials of distinct consecutive degrees with nonzero leading coefficients. Their evaluation rank is min(j,K), by the Vandermonde determinant.

For a full square matrix, every bucket must have at least a tags for its full bundle, and at most a+1, since each column restriction has no more than a+1 independent row types. Hence exactly j buckets are larger and each bucket's own square prefix must be full (a rows in a small bucket, a+1 in a large one). Conversely those square prefixes and that distribution give full rank by the formula. Iterate: balanced branching at every node is equivalent to global floor/ceiling counts at every depth. Indeed repeated integer division with floor or ceiling can always differ from m/p^d by less than one unless it is exactly that integer; in the reverse direction siblings are globally within one, hence balanced relative to their parent.

## Integral certificate
For distinct tags, the determinant over Q, up to sign, is ∏_{i<j}(t_j−t_i)/∏_{j=0}^{m−1}j!, since the coefficient polynomials binom(t,j) have leading coefficients 1/j!. If c_d(b) is the count in class b mod p^d and c_d^*(b) the count for tags 0,…,m−1, then
```
v_p(det) = Σ_{d≥1} [ Σ_b binom(c_d(b),2) − Σ_b binom(c_d^*(b),2) ].
```
Each summand is nonnegative by convexity on integer counts, and it vanishes exactly for a balanced level. This integer measures the total excess of pairwise residue collisions across depths; it measures determinant index, not the number of missing rank directions. The rank recursion distinguishes those. Duplicate tags give determinant zero directly.

This gives a finite target for the mixed-cutoff cyclic-unit question: construct a perfectly balanced multiset from the allowed additive addresses, or find a depth with unavoidable imbalance. The binary first-bit obstruction is one instance; no optimal cutoff for general mixed addresses is asserted.

## Replay (Node.js)
```js
function rank(m,T,p){
 if(!m||!T.length)return 0;
 if(m===1)return 1;
 const a=Math.floor(m/p),j=m%p,U=Array.from({length:p},()=>[]);
 for(const t of T)U[t%p].push(Math.floor(t/p));
 const X=U.map(t=>rank(a,t,p));
 return X.reduce((s,h)=>s+h,0)+(j?Math.min(j,U.filter((t,b)=>rank(a+1,t,p)>X[b]).length):0);
}
function balanced(T,p){
 for(let h=p;;h*=p) {
  const C=Array(h).fill(0);
  for(const t of T)C[t%h]++;
  const lo=Math.floor(T.length/h),hi=Math.ceil(T.length/h);
  if(C.some(c=>c<lo||c>hi))return false;
  if(h>=T.length)return true;
 }
}
function direct(m,T,p){
 const E=T.map(t=>{const a=Array(m).fill(0); if(m)a[0]=1;
  for(let i=0;i<t;i++)for(let j=m-1;j>0;j--)a[j]=(a[j]+a[j-1])%p;
  return a;});
 const B=[];let out=0;
 for(const a of E)for(let j=0;j<m;j++)if(a[j]){
  if(!B[j]){const u=a[j];let v=1;while(u*v%p!==1)v++;
   B[j]=a.map(x=>x*v%p);out++;break;}
  const v=a[j];for(let k=j;k<m;k++)a[k]=(a[k]+p*p-v*B[j][k])%p;
 }
 return out;
}
let rng=20261212,count=0;function next(m){rng=(Math.imul(rng,1664525)+1013904223)>>>0;return rng%m;}
for(const p of [2,3,5,7,11])for(let i=0;i<2000;i++){
 const m=1+next(23),n=i%2?m:next(27),T=Array.from({length:n},()=>next(87));
 const r=rank(m,T,p);
 if(r!==direct(m,T,p)||m===n&&((r===m)!==balanced(T,p)))throw Error('rank');
 count++;
}
console.log(count);
```
