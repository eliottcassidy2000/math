# A two-seed graft menu changes the first-arrival law from three branches to six

Use the fixed S225 graft matrix and the two literal seeds x=(5,1,7,1) and x′=(13,2,18,3) from [Gauss's six-clock cover](gauss_chan_pak_two_seed_six_clock_full_lifts_20261210.md). For an independent uniform odd target mod 2^A (A≥5) and uniform target mod 7^n, let J be the first positive depth matching both on **either** seed. Set T=3·2^(A−1)·7^n. As n tends to infinity, uniformly in A≥5,
```
Pr(J/T > u) → (1−u)^6,       0 ≤ u ≤ 1,
E[J]/T → 1/7.
```
With only the first seed these are (1−u)^3 and 1/4, by [Kaczynski's single-seed theorem](slack_seminar_chan_pak_graft_first_arrival_law_20261210.md). The new seed changes the asymptotic typical depth by a constant factor, not the order of growth in the target modulus. This does not claim a law for the minimum depth at all six or eight prime clocks.

## Joint inverse-branch certificate

The stable dyadic phase is unique mod D=2^(A−1) for each seed. This follows for both seeds by the full-state return and unit-slope lifting in Gauss's proof. Modulo 32 the two orderings of odd target digits are printed by the replay below. Each target occurs at the same depth parity ε in both orderings. Higher dyadic digits never change that parity.

On each seed, in each stripe a mod 6, the seven base digits of h(a+6t) as t goes from 0 to 6 are distinct, and the 42-return lift slope is a 7-adic unit at all 42 phases (replay). Thus fixing the units digit b of the target at 7, every pair (seed,a) with a=ε,ε+2,ε+4 has an inverse analytic depth function F_(seed,a)(z) over Z₇, where the target is b+7z. The restricted integral power series argument from the one-seed proof applies unchanged: after division by 7 the first Taylor term is a unit and the higher binomial terms are divisible by 7, so the inverse exists by contraction.

For each of the fourteen (ε,b), form the 6×6 matrix with columns indexed by the six seed/phase pairs, and rows i=1,…,6 given by F_(seed,a)(i)−F_(seed,a)(0). Its determinant has 7-adic valuation **exactly 30 in every case**. The digit lift below computes entries mod 7^27; each entry is divisible by 7, so the determinant uncertainty is a multiple of 7^(27+5), enough to certify valuation 30. In particular, no nonzero integer linear combination of the six analytic functions can be constant.

For each column, let r_(seed,a) be its solution of the dyadic phase and j≡a mod 6, reduced mod 3D. The normalized depth modulo one is the angle represented by
```
r_(seed,a)/T + (((F_(seed,a)(z)−r_(seed,a))·(3D)^−1) mod 7^n)/7^n.
```
For a fixed nonzero integer Fourier vector m, put G(z)=Σ m_(seed,a)F_(seed,a)(z). Its derivative is nonzero analytic and has finitely many zeros on Z₇. Average the corresponding character over z mod 7^n; the F reductions depend only on z mod 7^(n−1). Split into classes mod 7^ceil(n/2). The Taylor expansion is affine mod 7^n in each class, so a class contributes zero unless the derivative vanishes mod 7^floor(n/2). The exceptional fraction tends to zero; multiplication by the common unit (3D)^−1 and subtraction of the offsets make no difference to the bound. This proves joint uniformity on the real six-torus by Weyl, uniformly in the dyadic exponent and stripe. The minimum of the six uniform angles gives the survival function. Depths before max(32,A) may break the eventual description, but account for at most 2·max(32,A) targets out of D·7^n; in the worst case the next representative lies one full period later, giving the uniform bound J/T≤1+max(32,A)/T. This also proves mean convergence.

## Exact replay (JavaScript)

```js
const K=[[5n,-5n,27n,-22n],[1n,-1n,6n,-6n],[5n,-4n,29n,-20n],[1n,-1n,7n,-6n]], X=[[5n,1n,7n,1n],[13n,2n,18n,3n]], N=27, P=7n**BigInt(N);
const mod=(a,m)=>(a%m+m)%m,I=K.map((r,i)=>r.map((_,j)=>BigInt(i===j)));
const mul=(A,B,m)=>A.map(r=>r.map((_,j)=>mod(r.reduce((s,a,i)=>s+a*B[i][j],0n),m)));
const vec=(A,x,m)=>A.map(r=>mod(r.reduce((s,a,i)=>s+a*x[i],0n),m));
function pow(A,e,m){let a=I;for(;e;e>>=1n,A=mul(A,A,m))if(e&1n)a=mul(a,A,m);return a}
const jumps=[pow(K,6n,P)];for(let i=1;i<N;i++)jumps.push(pow(jumps[i-1],7n,P));
function lift(a,y,x){let j=BigInt(a),q=1n,D=6n,v=vec(pow(K,j,P),x,P);for(let i=0;i<N;i++){q*=7n;let found=-1,vnext;for(let b=0;b<7;b++,v=vec(jumps[i],v,P)){if(v[0]%q===y%q){if(found>=0)throw Error('duplicate');found=b;vnext=v}}if(found<0)throw Error('missing');v=vnext;j+=BigInt(found)*D;D*=7n;}return j%P}
function det(A){A=A.map(r=>r.slice());let d=1n,sign=1n;for(let i=0;i<A.length-1;i++){if(!A[i][i]){const j=A.findIndex((r,k)=>k>i&&r[i]);if(j<0)return 0n;[A[j],A[i]]=[A[i],A[j]];sign=-sign}const s=A[i][i];for(let j=i+1;j<A.length;j++)for(let k=i+1;k<A.length;k++)A[j][k]=(A[j][k]*s-A[j][i]*A[i][k])/d;d=s}return sign*A.at(-1).at(-1)}
let values=[];
for(let parity=0;parity<2;parity++){let row=[];for(let b=0;b<7;b++){const C=[];for(const x of X)for(let a=parity;a<6;a+=2)C.push(Array.from({length:7},(_,i)=>lift(a,BigInt(b+7*i),x)));let d=det(Array.from({length:6},(_,i)=>C.map(c=>c[i+1]-c[0])));if(!d)throw Error('zero');let v=0;for(;d%7n===0n;d/=7n)v++;row.push(v)}values.push(row)}console.log(values);
const dy= X.map(x=>Array.from({length:16},(_,i)=> Number(vec(pow(K,BigInt(32+i),64n),x,64n)[0]%32n)));
console.log(dy);
const deg=X.map(x=>Array.from({length:42},(_,i)=>{let z=BigInt(i);return mod((vec(pow(K,z+42n,49n),x,49n)[0]-vec(pow(K,z,49n),x,49n)[0])/7n,7n)}).every(e=>e!==0n));console.log(deg);
for(const x of X)for(let j=32n;j<48n;j++){
  const a=vec(pow(K,j,64n),x,64n), b=vec(pow(K,j+16n,64n),x,64n);
  if(!a.every((v,i)=>v%32n===b[i]%32n)||mod(b[0]-a[0],64n)!==32n)throw Error('dyadic lift');
}
```
