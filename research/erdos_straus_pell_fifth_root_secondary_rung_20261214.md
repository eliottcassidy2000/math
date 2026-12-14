# The second Pell rung supplies a distinct fifth-root term

Fix an integer numerator m≥4. Count **row–residue pairs**, not primes: a doubled fiber is a congruence class mod mY−1 containing two distinct divisors of Y². Subtract the ordinary collisions (g,mYg) at rows divisible by m. Their exact count through K is the divisor summatory function at K/m. Let E_m(K) be the remaining count. Put X_1=(K/m⁵)^(1/3), X_2=(K/m⁹)^(1/5). Then
```
E_m(K) = X_1 log X_1 + (2γ−1)X_1
       + X_2 log X_2 + (2γ−1)X_2 + O_m(K^(1/6)).
```
In particular both terms of the fifth-root rung lie above this elementary error. The previous [cubic-rung asymptotic](https://github.com/eliottcassidy2000/math/blob/38e47b80bf9fd91f55c528358c7a241341f5f6b9/research/erdos_straus_pell_ladder_low_numerators_and_second_term_20261214.md) left this rung in the remainder. This is not existence of Type II witnesses for all primes and does not solve Erdős–Straus.

## A single positive parameter, at all rungs

Use the [complete weighted Pell reversal](https://github.com/eliottcassidy2000/math/blob/d64eb07d9dcb6d354709cd06caca73935f34e5ee/research/erdos_straus_complete_pell_rays_for_double_type_ii_rows_20261214.md). Write its parameter S=H²b (unique squarefree part b), set Q=m²S and replace t by u=t/(mH). Then the transition becomes
```
(s,u) -> (s+Qu, s+(Q+1)u),  (s_0,u_0)=(1,1).
```
The row is F_j(S)=m S s_j u_j and its weight is exactly τ(S), the number of scalings g dividing S. In particular the exact answer is a sum of ordinary divisor summatory functions at inverse polynomial cutoffs. Multiplicity counts add even if rows coincide: the Pell inverse is unique for each collision pair and no residue contains three divisors. Equivalently, for x=1+Q/2 and the usual second-kind Chebyshev polynomials, u_j=U_j(x), s_j=U_j(x)−U_(j−1)(x), with U_(-1)=0. Thus the apparent two-parameter dependence of the row and multiplicity disappears.

The first three polynomials are
```
F_0(S) = mS,
F_1(S) = mS(Q+1)(Q+2),
F_2(S) = mS(Q²+3Q+1)(Q²+4Q+3).
```
For m=4 the first fifth-root row is 394,060 and the new pair at S=1 is 93,025 and 1,669,264, differing by 4Y−1. The second primitive divisor is m²S times u_j².

## Error estimate

For each fixed j, both s_j and u_j are monic in Q of degree j with nonnegative coefficients. Hence F_j(S) is strictly increasing on positive integers, with leading monomial m^(4j+1) S^(2j+1). At j=1 and 2 its largest permitted integer S differs from X_j by O_m(1); changing the argument of the elementary divisor summatory asymptotic by O_m(1) changes only the asymptotic main expression by O_m(log K). The hyperbola estimate `sum_{n≤X}τ(n)=X log X+(2γ−1)X+O(√X)` gives O_m(K^(1/6)) on the first rung and O_m(K^(1/10)) on the second. For j≥3, F_j(S)≥m^13 S^7 by the nonnegative monic recurrence, and there are only O_m(log K) active rungs because F_j(1)≥m^(4j+1). Thus the entire later tail is O_m(K^(1/7) log²(2K))=O_m(K^(1/6)). These are counts of permitted residue classes; for each named class there are primes realizing it above the ordering cutoff, but the simultaneous prime distribution is not counted by this argument.

## Deterministic cross-check

```js
const lim=12000,M=[4,5,7,9];function rows(m,N){const lookup=Array(N+1).fill(0);for(let S=1;m*S<=N;S++){const q=m*m*S;let a=1,b=1;
while(m*S*a*b<=N){let d=0;for(let i=1;i*i<=S;i++)if(S%i===0)d+=i*i===S?1:2;lookup[m*S*a*b]+=d; a+=q*b;b+=a;}}
return lookup;}
function divisors(y){let A=[1];for(let p=2;p*p<=y;p++)if(y%p===0){let e=0;while(y%p===0){y/=p;e++;}const old=A.slice();for(let j=1,x=p;j<=2*e;j++,x*=p)for(const z of old)A.push(x*z);}if(y>1)for(const z of A.slice())A.push(y*z,y*y*z);return A;}
for(const m of M){const C=rows(m,lim);for(let Y=1;Y<=lim;Y++){const d=m*Y-1, R=new Set();let hits=0;for(const u of divisors(Y)){const r=u%d;if(R.has(r))hits++;R.add(r);}if(C[Y]!==hits)throw Error(JSON.stringify([m,Y,C[Y],hits]));}}
function sc(m,z,j){let a=1,b=1,q=m*m*z;for(let i=0;i<j;i++){a+=q*b;b+=a;}return {a,b,Y:m*z*a*b};}
const S2=sc(4,1,2);if(S2.Y!==394060||S2.a!==305||S2.b!==323)throw Error("second rung");
const d=4*S2.Y-1,u=S2.a*S2.a,v=16*S2.b*S2.b;
if(v-u!==d||!divisors(S2.Y).includes(u)||!divisors(S2.Y).includes(v))throw Error("second rung divisor pair");
return M.map(m=>{const C=rows(m,lim);return [m,C.reduce((s,n)=>s+n,0),m*(m*m+1)*(m*m+2)];});
```
