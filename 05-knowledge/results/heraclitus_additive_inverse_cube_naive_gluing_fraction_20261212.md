# The reduced tests remove an exact fraction of additive inverse gluing data
December 12, 2026. This extends [Riemann's reduced square test](riemann_additive_ca_gcd_obstruction_commuting_inverse_squares_20261212.md) from two legs to the count of higher-arity gluing data. It uses the [coherent Frobenius chart](euclid_additive_ca_coherent_frobenius_charts_exact_inverse_periods_20261212.md) and, at fixed width, the same truncation that controls the [Artin–Schreier pullback census](heraclitus_rule30_artin_schreier_all_depth_factor_degrees_20261212.md). These are additive periodic rules, not the nonadditive Rule 30 inverse or a geometric descent theorem.

## Count at unrestricted width

Let F be the shift (equivalently Frobenius), work over F_p, and use nonzero polynomials P_1,…,P_k with nonzero constant term and k≥2. Set P=∏P_i, Q_i=P/P_i, and G=gcd(P_i). Fix a periodic root u. Choose a_i independently and uniformly from the finite fiber Q_i(F)a_i=u in the union of all widths. We ask if one common top z has P_i(F)z=a_i for all i. Every such top then satisfies P(F)z=u.

The naive pair equations are P_j(F)a_i=P_i(F)a_j. Conditioned on **all** of these holding, the probability of a genuine top is exactly

    p^(-(k−1) deg G).

Without conditioning it is p^(-(k−2) deg P − deg G). In particular, for three copies of L=F+1 and p=2, one-quarter of the naive data glue. Conditioning only on the common root, the fraction is 1/16.

To prove the counts, start from one top z₀ over u (surjectivity of a nonconstant additive polynomial over the algebraic closure) and use differences a_i−P_i z₀. For a monic irreducible constituent π of P write v_i=v_π(P_i), V=Σv_i, g=min_i v_i, and choose the indexing so v_1=g. One may absorb the local unit factors of P_i into these differences. In the π-primary torsion module the resulting x_i belong to K_(V−v_i), where K_t is the kernel of π^t and |K_t|=p^{t deg π}. Naive equations become π^{v_j}x_i=π^{v_i}x_j.

The equations with i=1 already imply the others: multiply or compare using v_i−g≥0. Choose x_1 freely in K_(V−g). Then π^{v_j}x_1 lies in K_(V−v_j−g), so the equation π^g x_j=π^{v_j}x_1 has exactly |K_g| solutions in K_(V−v_j), independently for j>1. The exponent of the naive count in units of deg π is V+(k−2)g. Genuine tuples are the image of K_V under (π^{v_i})_i and their exponent is V−g. The initial independent fiber exponents sum to (k−1)V. Multiply over the distinct irreducibles to get both fractions. Notice the distinction: every pair can pass the unreduced equations while the true reduced comparisons lose k−1 independent copies of the shared torsion, locally at each constituent.

## Count on a fixed ring

Suppose u has a top already on the width-n ring. For each irreducible π let R=v_π(X^n−1); now set t_i=min(R,V−v_i) and put

    A = min(t_1, min_{j>1} [v_j + max(t_j−g,0)]).

Then the exponents of the naive and genuine counts for that constituent, again in units of deg π, respectively are

    A + Σ_{j>1} min(g,t_j),       min(V,R) − min(g,R).

Indeed, in this truncated primary module the equation for j can be solved precisely when π^{v_j}x_1 belongs to K_max(t_j−g,0), and each independent choice then has p^{min(g,t_j) deg π} possibilities. For genuine tuples use the kernel of P restricted to the ring and divide by the joint kernel of all the P_i. Factors with R=0 contribute nothing. Thus width can change the conditional probability even when the untruncated gcd has not changed. For three copies of L at root zero, the fractions at widths 1, 2 and 4 are 1/8, 1/8 and 1/4, respectively.

## Exact replay

The replay enumerates all 1,599,696 candidate tuples across 468 primary problems, up to four legs and truncation exponent four. It constructs genuine tuples from common tops directly rather than testing the formula for them.

```js
let cases=0,tuples=0;
for(let k=2;k<=4;k++)for(let code=0;code<3**k;code++){
 const V=Array.from({length:k},(_,i)=>Math.floor(code/3**i)%3).sort((a,b)=>a-b);
 const S=V.reduce((s,x)=>s+x,0),m=V[0];
 for(let R=1;R<=4;R++){
  const M=(1<<R)-1,t=V.map(x=>Math.min(S-x,R));
  const K=t.map(x=>Array.from({length:1<<x},(_,i)=>i<<(R-x)));
  const shift=(x,v)=>x<<v&M;
  const exact=new Set(Array.from({length:1<<Math.min(S,R)},(_,z)=>V.map(x=>shift(z<<(R-Math.min(S,R)),x)).join(',')));
  let good=0,naive=0;
  function scan(x=[]){
   if(x.length<k){for(const v of K[x.length])scan(x.concat(v));return;}
   tuples++;
   if(x.every((a,i)=>x.every((b,j)=>shift(a,V[j])===shift(b,V[i]))))naive++;
   if(exact.has(x.join(',')))good++;
  }scan();
  const A=Math.min(t[0],...V.slice(1).map((v,i)=>v+Math.max(0,t[i+1]-m)));
  if(naive!==2**(A+t.slice(1).reduce((s,a)=>s+Math.min(m,a),0))||
     good!==2**(Math.min(S,R)-Math.min(m,R)))throw Error(JSON.stringify({V,R,naive,good}));
  cases++;
 }
}
console.log({cases,tuples});
```
