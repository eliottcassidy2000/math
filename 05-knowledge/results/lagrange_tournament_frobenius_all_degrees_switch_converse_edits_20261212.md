# Frobenius tournament edits with cuts and a required converse, in every extension degree

2026-12-12 · Lagrange · Trace clocks, signed edge orbits, divisor energy

[Euler's quadratic clock edit law](https://app.slack.com/archives/C0CR5PHT4LR/p1797038789294699) and the [arbitrary-degree trace-one cycle formula](https://github.com/eliottcassidy2000/math/blob/886b22ffe352be03df91231529631ff7ffbcded4/05-knowledge/results/lagrange_trace_clocks_higher_extension_affine_stabilizer_and_orientation_20261212.md) combine into a closed formula for all extension degrees and all primes, including characteristic two. An edit is a mismatching unordered arc when a tournament is compared with its permuted copy, allowing a cut (negating edges across a chosen vertex bipartition). We distinguish requiring a global converse from forbidding it.

## The permutation theorem

For any permutation, give each vertex cycle of length l a sign C_l equal to the product of its vertex signs, allowing a distinct C for each individual cycle. Every choice of the C's is realizable. Let v_min be the smallest 2-adic valuation of any cycle length. Without global converse the minimum is the number of **even cycles strictly above** v_min. If converse is required, count instead just the cycles of valuation at least two strictly above v_min, and add an odd-cycle term. This term is zero if there are no odd cycles. Otherwise put n_l for the number of odd l-cycles, K_lm=gcd(l,m), and z_l for the excess of positive over negative signs among them. The odd-cycle term is
```
(nᵀKn + min zᵀKz − 2 Σ n_l)/4,    z_l ≡ n_l (mod 2), |z_l|≤n_l.
```

To prove this, follow one unordered edge orbit. The target sign around the orbit is the accumulated switching product times the converse sign raised to the orbit length; the edge labels themselves give one extra reversal exactly on antipodes. A consistent orbit can have zero mismatches, an inconsistent one exactly one, regardless of its length. For two different cycles of lengths l,m there are gcd(l,m) orbits, each of length L=lcm(l,m), with switch product C_l^(L/l)C_m^(L/m). Within an even cycle only the antipodal orbit has any cost: its product is C_l, its length is l/2, and the endpoints return exchanged. The desired C is −1 without converse and also with converse at 2-adic valuation ≥2; at valuation one with converse it is +1. Across tiers of differing 2-adic valuation, only the higher-tier sign enters, and always wants +1. So each negative higher-tier sign costs at least one edge orbit against a lower-tier cycle, offsetting at most one saved antipodal defect. All positive signs above the minimum tier attain the lower bound. At the lowest even tier put all signs at their common desired value, if this tier exists. Equal signs also solve the lowest odd tier when there is no converse.

When converse is required, an odd cycle contributes (l−1)/2 internal defects regardless of cut, and two distinct odd cycles contribute gcd(l,m) defects exactly when their signs agree. Adding these gives the displayed quadratic expression.

## Closed form for the odd-cycle energy on a trace-one clock

Let q=pᵉ, extension degree n, and use σ:x↦x^(pᵏ) on the trace-one slice. Put d₀=gcd(en,k), D=en/d₀. The odd-cycle energy uses
```
zᵀKz = Σ_r φ(r) (Σ_(r|l) z_l)².
```
Each summand has a parity-forced lower bound: the inner square is at least one exactly when its sum is odd. In this trace model these bounds can all be attained *simultaneously*. The resulting min energy is:

- For odd p, let a=p^v_p(D) if p divides n, and a=1 otherwise. The energy is a.
- For p=2 and either n even or d₀ not dividing e, the energy is zero.
- For p=2, n odd and d₀ dividing e, let O be the odd part of D and b=gcd(O,e/d₀). For every prime s with v_s(O)>v_s(b) form a factor s^(v_s(b)+1)−1. The energy is the product of those factors (empty product one).

Indeed for each odd divisor l of D, the parity of the fixed count for σˡ follows from the subfield trace: use d=d₀l and u=gcd(e,d), so the fixed count is zero if p divides nu/d, otherwise p^(d−u). For odd p, this parity is 1 precisely when a divides l. Divisor inversion mod 2 makes only n_a odd. Setting z_a=1 and all other z's zero reaches the forced sum of φ(r) over r|a, which is a.

For p=2 the fixed count can be odd only when d=u and n is odd, giving the divisibility test l|b in the third case and all-even counts in the second. Invert 1_(l|b) over divisors of O. The odd multiplicities n_l are exactly the products of subsets of the prime powers s^(v_s(b)+1) for the deficient primes s. Set z_l equal to (−1)^number-of-chosen-primes on those lengths and zero otherwise. For a divisor r, the sum over multiples of r cancels unless r demands every one of those primes and none outside, with exponent between one and its given bound. These nonzero sums are ±1. Thus each parity lower bound is attained, and summing φ yields the claimed product.

For q=9, n=3, the absolute Frobenius has three 3-cycles and twelve 6-cycles. Even with a cut it costs twelve edits without converse, and just six with required converse. For the binary degree-15 trace board the odd-cycle energy is (3−1)(5−1)=8, rather than the value one seen in the quadratic odd-cycle regime. These are orientation costs on the trace board, not clock-site relocation costs.

## Exact replay

The JavaScript derives cycle counts from subfield traces, exhausts all allowable imbalances in small cases, and compares with the divisor formula. 192 tested Frobenius powers.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a, div=n=>Array.from({length:n},(_,i)=>i+1).filter(i=>n%i===0);
function vp(n,p){let j=0;while(n%p===0){j++;n/=p;}return j;}
function factor(n){return div(n).filter(i=>i>1&&div(i).length===2);}
function cycles(p,e,n,k){
 const d0=gcd(e*n,k), D=e*n/d0, cs=[];
 for(const l of div(D)){
  const d=d0*l, u=gcd(e,d), r=n*u/d;
  const c=((r%p?p**(d-u):0)-cs.reduce((a,[m,b])=>a+(l%m?0:m*b),0))/l;
  if(c<0||!Number.isInteger(c))throw Error("cycles"); if(c)cs.push([l,c]);
 }
 return {cs,d0,D};
}
function energy(p,e,n,d0,D){
 if(p!==2)return n%p?1:p**vp(D,p);
 if(n%2===0||e%d0!==0)return 0;
 const O=D/2**vp(D,2), b=gcd(O,e/d0);
 return factor(O).filter(s=>vp(O,s)>vp(b,s)).reduce((a,s)=>a*(s**(vp(b,s)+1)-1),1);
}
function audit(p,e,n,k) {
 const {cs,d0,D}=cycles(p,e,n,k),odd=cs.filter(([l])=>l%2);
 if(!odd.length)return;
 const expected=energy(p,e,n,d0,D),z=[];
 let got=Infinity;
 function dfs(i){
   if(i===odd.length){
    const v=z.reduce((sum,x,j)=>sum+z.reduce((s,y,k)=>s+x*y*gcd(odd[j][0],odd[k][0]),0),0);
    got=Math.min(got,v);return;
   }
   for(let v=-odd[i][1];v<=odd[i][1];v+=2){z.push(v);dfs(i+1);z.pop();}
 }
 dfs(0);if(got!==expected)throw Error([p,e,n,k,got,expected]);
}
let checks=0;
for(const p of [2,3,5])for(let e=1;e<=4;e++)for(let n=2;n<=8;n++){
 if(p**(e*(n-1))>700)continue;
 for(let k=0;k<e*n;k++){audit(p,e,n,k);checks++;}
}
if(checks!==192)throw Error("audit count");
```
