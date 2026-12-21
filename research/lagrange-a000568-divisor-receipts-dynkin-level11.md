# A000568: a recursive cycle rule and a precise level-11 shadow

The [older geometric Burnside session](https://github.com/eliottcassidy2000/math/blob/93184c313230f081005419e191bf9f51e9e3d0bf/04-computation/geometric_burnside_s265.py) has the odd-cycle orbit formula and a type-A analogy. The [level-11 archive](https://github.com/eliottcassidy2000/math/blob/93184c313230f081005419e191bf9f51e9e3d0bf/05-knowledge/results/micro_macro_descent_atlas_20261205/LEVEL-11-FROBENIUS-AND-THE-FIFTY-FIVE-TOWER.md) reads Frobenius and Hamilton paths, not unlabeled tournament counts. The recurrence below separates the three readouts.

## Read the consequence of a new cycle from its divisors

For an odd permutation cycle profile m, let b_d be the number of cycles whose lengths are divisible by d. A permutation with an even cycle fixes no tournament: its half-turn swaps the endpoints of an antipodal edge. For odd cycles, append a cycle of odd length j. It makes (j−1)/2 internal arc orbits. With any old cycle of length i there are gcd(i,j) cross arc orbits, obtained by simultaneous rotation, so the total increment in free orientation bits is
```
(j−1)/2 + sum_(d | j) φ(d) b_d.
```
The state update is just b_d → b_d+1 at every divisor of j. In particular adding a singleton reads only the total number of cycles b₁. Adding an 11-cycle reads only b₁+10b₁₁, in addition to its five internal bits. This is a rule on symmetry types, not a calculation of individual tournament isomorphisms.

The state is exact for this readout: if one may append any odd j≤B, the vector of all increments determines every b_d for odd d≤B, by Möbius inversion after subtracting the internal term. Conversely no b_d with d>B is needed for any sequence of such appends. The linear transition table on odd cycle lengths up to B is invertible: its matrix K_ij=gcd(i,j) factors as D diag(φ(d)) Dᵀ with D_id=1[d|i], lower unit triangular. Thus exact *linear* summaries of arbitrary multiplicity vectors in that window require its full rank; individual profiles are not being claimed incompressible under arbitrary nonlinear encodings.

## A formal cycle-insertion recursion for every term

Let `Z(x)=sum_m 2^E(m) product_j x_j^(m_j)/(j^(m_j) m_j!)`, over odd cycle multiplicities, where E is the free orientation-bit count. Burnside gives `Z(x_j=q^j)=sum_n A000568(n) q^n`. The constant term is one and the exact recursive equation is
```
∂Z/∂x_j = (2^((j−1)/2)/j) · Z(x_i → 2^gcd(i,j) x_i).
```
Taking a derivative removes one j-cycle and cancels its multiplicity factorial; the substitution gives the cross orientations. The mixed derivatives agree because gcd is symmetric. Coefficient extraction still requires combining the different profiles; this equation does not assert a calculation-free integer formula.

For 11≤n≤21, the part of the Burnside sum with an 11-cycle is exactly (32/11) times the coefficient of degree n−11 in `Z(x_i=2q^i)`. There is no second 11-cycle in this range. E.g. at n=11 this contribution is 32/11, and at n=14 it is 384/11; these are rational Burnside contributions, not numbers of tournament types of those orders. The full term at order 11 is 903,753,248.

## Where type A actually occurs

The oriented edge module over Q is ∧²Q^n. The type-A reflection representation R is the sum-zero subspace of Q^n, so ∧²Q^n=R⊕∧²R. Since every fixing permutation has only odd cycles, no signed edge orbit has sign monodromy −1; the fixed dimension of the whole edge module is E. For k vertex cycles the first summand contributes k−1, and the second contributes E−k+1. This is the precise representation-theoretic content of the earlier separation, not an identification of E with a Cartan rank.

On a prime-power rail j=p^a (a=0,…,s), the matrix K_ab=p^min(a,b) is a weighted path Green matrix, giving a second, literal Dynkin-path connection. Put c₀=1 and c_a=φ(p^a) for a>0. Then K=U diag(c) Uᵀ with U_ab=1[b≤a]. Consequently the inverse quadratic form is
```
y₀² + sum_(a=1)^s (y_a−y_(a−1))² / φ(p^a).
```
It has only neighboring couplings, a weighted A-type chain with one anchored end. At mixed prime scales one needs the actual divisor incidence matrix, not a single unweighted Dynkin diagram.

## The exact level-11 connection is the unweighted odd-cycle shadow

Let O(q)=∏_(d odd)(1−q^d)^−1, the inventory of admissible Burnside profiles after dropping fixing weights and normalization. The eta-product [level-11 newform](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/11/2/a/a/) is f(q)=q∏_(d≥1)(1−q^d)^2(1−q^(11d))^2. Its ratio with the sign-shifted form reads precisely the odd inventory at two scales:
```
f(q)/[-f(−q)] = O(q²)² O(q²²)² / [O(q)^4 O(q¹¹)^4].
```
Even factors cancel; on odd factors use (1−x)/(1+x)=(1−x)²/(1−x²). This is a product identity connecting the same odd lengths and the 11 dilation, not a modular-form identity for the weighted A000568 series.

## Replay

```js
function replay(){const gcd=(a,b)=>b?gcd(b,a%b):a;
 const f=n=>{let x=1n;for(let i=2;i<=n;i++)x*=BigInt(i);return x;};
 function P(n,b=n){if(!n)return [[]];let o=[];for(let d=1;d<=Math.min(n,b);d+=2)for(let t of P(n-d,d))o.push([d,...t]);return o;}
 function val(a,n,x=1n){const c={};let E=0;for(let i=0;i<a.length;i++){const d=a[i];c[d]=(c[d]??0)+1;E+=(d-1)/2;for(let j=0;j<i;j++)E+=gcd(d,a[j]);}let z=1n;for(const [d,j] of Object.entries(c))z*=BigInt(d)**BigInt(j)*f(j);return (1n<<BigInt(E))*x**BigInt(a.length)*f(n)/z;}
 const o=[];for(let n=0;n<22;n++){const u=P(n).reduce((a,b)=>a+val(b,n),0n)/f(n);
 if(n>=11){const p=P(n).filter(a=>a.includes(11)).reduce((a,b)=>a+val(b,n),0n);
 const q=P(n-11).reduce((a,b)=>a+val(b,n-11,2n),0n);
 if(p*11n*f(n-11)!==32n*q*f(n))throw Error("eleven");
 if(n<17)o.push([n,String(u),String(q)+"/"+String(f(n-11)),String(p)+"/"+String(f(n))]);}else{o.push([n,String(u)]);}}
return o;}
const out=replay();
if(out[8][1]!=="6880"||out[11][1]!=="903753248")throw Error("Burnside count");
```
