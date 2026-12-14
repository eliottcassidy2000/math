# Ordered Type II doubles have an exact cutoff; the exceptional census has cubic and quintic terms

This continues [the sharp universal short-window bound](https://github.com/eliottcassidy2000/math/blob/e1501f012abd1b258115955d2acef891b35a8944/research/erdos_straus_sharp_universal_short_type_ii_pell_descent_20261214.md), [Lagrange's inverse Pell classification](https://github.com/eliottcassidy2000/math/blob/d64eb07d9dcb6d354709cd06caca73935f34e5ee/research/erdos_straus_complete_pell_rays_for_double_type_ii_rows_20261214.md), and [Littlewood's low-numerator extension and cubic-level asymptotic](https://github.com/eliottcassidy2000/math/blob/38e47b80bf9fd91f55c528358c7a241341f5f6b9/research/erdos_straus_pell_ladder_low_numerators_and_second_term_20261214.md). No result here forces a first witness.

## Exact ordering test on every Pell ray

Write U=H²d where d is squarefree; this is unique. Replace the larger Pell coordinate t by Mz, with M=mH. Set N=m²U. The inverse recurrence is
```
s=z=1 at rung 0;  s_new=s+Nz,  z_new=z+s_new.
Y=mU s z,   u=g s²,   v=g m²U z²,   g|U,   D=mY−1.
```
Thus gcd(s,z)=1 and s≡1 mod N, while z≥s. If p≡−m g s² mod D (the residue class for this collision), the reduced ratios at the two divisors are
```
u/Y = s / (m(U/g)z),           v/Y = (mgz) / s .
```
In the Type II reconstruction, the ordering condition for a reduced ratio a/c is (pc+a)/D≥a, equivalently p≥a(D−1)/c. The condition for the larger ratio dominates, so **both candidates yield ordered Type II witnesses exactly when**
```
p ≥ (mgz/s)(mY−2).
```
Here p is prime and Y<p as in the preceding factorization. This criterion does not require p>mK². In particular, every doubled row has (Y≤(p+2m)/m²), even on the exceptional higher rays. For every K<p the ordinary Type II count therefore satisfies
```
S_p(K) ≤ K + floor(min(K, (p+2m)/m²)/m).
```
The earlier exact supremum at fixed K over *all* sufficiently large primes is unchanged.

## The weighted exceptional census, two full levels

Let E_m(K) count *row–residue pairs* in the nonbase rungs j≥1 at Y≤K. Distinct collision pairs in a row cannot have the same residue. For each fixed U and j there are exactly τ(U) choices of g, not merely a divisor-bound error. With (J_j(K)=max\{U:Y_j(U)≤K\}), or 0 if empty, the exact formula is
```
E_m(K) = sum_(j≥1) sum_(U≤J_j(K)) τ(U).
```
Both s_j,z_j are monic polynomials of degree j in N with nonnegative coefficients, so (Y_j(U)) has degree (2j+1) in U and leading coefficient (m^{4j+1}). For each fixed j,
```
J_j(K) = (K/m^(4j+1))^(1/(2j+1)) + O_(m,j)(1).
```
Let (X=(K/m^5)^{1/3}), (Z=(K/m^9)^{1/5}). The elementary Dirichlet hyperbola identity (\sum_{n≤x}\tau(n)=2\sum_{a≤\sqrt x}\lfloor x/a\rfloor-\lfloor\sqrt x\rfloor^2) gives the expansion (x\log x+(2\gamma-1)x+O(\sqrt x)). Rungs j≥3 are jointly (O_m(K^{1/7}\log^2(2K))), since every such rung has (U≤K^{1/7}), and the geometric growth permits only O(log K) rungs; sum the elementary divisor bound over that range. Consequently
```
E_m(K) = X log X + (2γ−1)X + Z log Z + (2γ−1)Z
         + O_m(K^(1/6)).
```
This resolves the entire quintic-scale contribution, including its constant term. For distinct exceptional rows, the first-rung rows are strictly increasing in U, giving (X+O_m(K^{1/5})) as in the independent row-count calculation. The total of the natural densities of the individual exceptional prime classes is finite: each has density (1/\varphi(mY-1)), and dyadic summation gives (O_{m,\epsilon}(K^{-2/3+\epsilon})) for the tail of this *sum*. This last statement is not an interchange of a countable union with prime density.

## Exact counting replay

```js
function tau(n){let v=1;for(let p=2;p*p<=n;p++)if(n%p===0){let e=0;while(n%p===0){e++;n/=p;}v*=e+1;}return n>1?2*v:v;}
function ladder(m,U,K){const N=BigInt(m*m)*U;let s=1n,z=1n,j=0,out=[];while(BigInt(m)*U*s*z<=K){
 let Y=BigInt(m)*U*s*z;if(j)out.push([j,Y]);s+=N*z;z+=s;j++;}return out;}
let out=[];
for(const m of [2,3,4,5,8]){
 const K=1000000000n,A=new Map(),B=new Set();
 for(let U=1n;BigInt(m)**5n*U**3n<=K;U++){
  for(const [j,Y] of ladder(m,U,K)){A.set(j,(A.get(j)??0)+tau(Number(U)));B.add(Y);
   if(Y%BigInt(m)!==0n)throw Error("multiple");
  }
 }
 out.push([m,[...A],B.size]);
}
console.log(out);

```

## Archive crossings

- [Gaussian-square rational light-cone carriers](https://github.com/eliottcassidy2000/math/blob/5c11248f3481e8c17027a2a070953d6df2c995b1/01-canon/theorems/THM-3333-gaussian-square-farey-pythagorean-triangular-light-cone.md)
- [Mersenne deletion clock defects and terminal transport](https://github.com/eliottcassidy2000/math/blob/7231241adc90605c953ad938651bbb197600ff81/05-knowledge/results/collatz_fibre_integration_20261009.md)
- [Minimum six-run cuts and the Golay reconstruction](https://github.com/eliottcassidy2000/math/blob/bca494e71c5e9bc59fb3dfdf7bdc03e1612c2190/05-knowledge/results/pants_extremal_cuts_golay_20261127/README.md)
