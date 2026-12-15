# Six exact odd shallow moments: 1,024 slots are sufficient and necessary

For a positive number N of odd 2-adic entries and no deeper tape, the first six power sums can vanish exactly **iff 1,024 divides N**. The missing converse in [Ramanujan's count ladder](https://github.com/eliottcassidy2000/math/blob/05b342ee0ab6ed1d65f8cc0203fbfd7d7bf81869/research/ramanujan_roth_odd_shallow_zero_fifth_seventh_ninth_exact_20261215.md) does not require opposite pairs. Move just six marked entries of one 1,024-slot tape. The [five-moment factorial chart](https://github.com/eliottcassidy2000/math/blob/1e85734b9d14141bcda492b65e8301d8533439c9/research/five-dyadic-moments-factorial-marked-chart.md) is a close parallel; at the scale used here the first-bit function and derivative agree exactly modulo two as matrices.

## Necessity
Write the odd values as 1+2z. The six z-moments must be N(-1/2)^j, j=1,…,6. Thus Σ binom(z,6)=N binom(-1/2,6). The left side is integral in Z₂; the denominator on the right has valuation 6+v₂(6!)=10, with odd numerator. This proves the lower bound.

## The marked six-variable chart
For N=1024 take this explicit seed:
```
residue z:       0   1   2   3   4   5   6
multiplicity:  411  10 401 124  45  26   7
```
Mark one entry in each class r=0,…,5, and let it move to r+32u_r. For i=0,…,5 let ℓ_i(z) be the Lagrange polynomial for position i on 0,…,5; let P_i(z) be its primitive with P_i(0)=0. In place of the six moments, take the six rows (7200/1024)Σ[P_i(r+32u_r)−P_i(r)], with unmarked entries frozen. The linear part is 225u_i. All nonlinear coefficients are even 2-adic integers: the denominator of ℓ_i divides i!(5−i)!, of valuation at most three. Integrating a Taylor monomial adds at most v₂(m) to the denominator for order m. The coefficient's valuation after the shift and scaling is at least 5(m−1)−3−v₂(m)≥1 for m≥2. Consequently the polynomial map and its derivative reduce to the identity modulo two. It lifts any six prescribed 2-adic values uniquely, by a one-bit solve at each precision.

For the displayed seed, the ordinary moment residual to the target is
```
(−2048, −4096, −14336, −53248, −224768, −1033216).
```
In the normalized primitive rows its exact value is
```
(−7640, 630, −8920, 3380, −1920, 70).
```
Thus the target belongs to this chart, and lifting gives the six desired moments. The primitive rows are a basis for polynomials of degrees one through six with zero constant term because their derivatives are the Lagrange basis. Inverting their rational coordinate change therefore preserves all six exact equations. Return to the odd entries by 1+2z and concatenate the tape for each multiple of 1,024. This is 2-adic existence; truncation supplies finite integer tapes at any named precision.

The recipe matches the target *before* the six positions are moved. The marked count, normalization scales and residue seed are different from the [four-moment transfer](https://github.com/eliottcassidy2000/math/blob/aa3b2841b990e7d0ba0d4b653d17bf2ec0a2629b/research/roth_four_actual_shallow_moments_sharp_128_without_deeper_tape_20261215.md). There is no inference about the permitted multiplicities of the released Roth proof, or about a common higher lattice. For a separate appearance of a fixed Pascal transfer carrying named bits rather than just a count, see the [Rule 30 moving-boundary phase result](https://github.com/eliottcassidy2000/math/blob/bd562cddd6af05ba2e38f2c9fa3433616714bc19/research/rule30_phase_mark_density_half_pascal_transfer_20261215.md); that transfer gives an upper bound on visible phase, not this lifting argument.

## Replay
Thirty one-bit corrections, with direct checking on the actual 1+2z tape.

```js
const k=6, S=7200n, N=1024n, occ=[411n,10n,401n,124n,45n,26n,7n];
const mod=(x,m)=>(x%m+m)%m;
const prim=[];
for(let i=0;i<k;i++){
 let a=[1n],den=1n;
 for(let j=0;j<k;j++)if(j!==i){let b=Array(a.length+1).fill(0n);a.forEach((x,m)=>{b[m]-=BigInt(j)*x;b[m+1]+=x;});a=b;den*=BigInt(i-j);}
 prim.push(a.map((x,m)=>{const b=den*BigInt(m+1);if(S*x%b)throw Error('scale');return S*x/b;}))
}
const target=Array.from({length:k},(_,j)=>N*(-1n)**BigInt(j+1)/2n**BigInt(j+1));
const base=Array.from({length:k},(_,m)=>occ.reduce((s,v,j)=>s+v*BigInt(j)**BigInt(m+1),0n));
const B=S*32n, normal=(d)=>prim.map(a=>{let s=a.reduce((v,w,m)=>v+w*d[m],0n);if(s%1024n)throw Error('2-integrality');return s/1024n;});
const wanted=normal(target.map((x,m)=>x-base[m]));
const moments=u=>base.map((s,m)=>s+u.reduce((v,x,i)=>v+(BigInt(i)+32n*x)**BigInt(m+1)-BigInt(i)**BigInt(m+1),0n));
let u=Array(k).fill(0n);
for(let b=0n;b<30n;b++){
 const f=normal(moments(u).map((x,m)=>x-base[m]));
 u=u.map((x,i)=>x+mod((wanted[i]-f[i])/(1n<<b),2n)*(1n<<b));
 if(normal(moments(u).map((x,m)=>x-target[m])).some(v=>mod(v,2n<<b)))throw Error('bad lift');
}
const full=moments(u).map((_,m)=>{const j=m+1;let s=0n;
 for(let r=0;r<occ.length;r++){let z=BigInt(r);s+=(occ[r]-(r<k?1n:0n))*(1n+2n*z)**BigInt(j);}
 for(let r=0;r<k;r++)s+=(1n+2n*(BigInt(r)+32n*u[r]))**BigInt(j);
 return s;});
if(full.some(s=>mod(s,1n<<30n)))throw Error('actual odd moments did not vanish');
console.log(u.map(String),B.toString());
```
