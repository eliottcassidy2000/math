# Exact reverse denominator for one long wild jet

[Hardy's marked-lattice comparison](https://github.com/eliottcassidy2000/math/blob/c2661ba60e67a568567e8fee859129e0b140f96a/research/hardy-project03-marked-wild-jet-lattice-denominator.md) gives the exact forward and symmetric denominator and identifies sharp reverse equality when the longest grade is a power of p. For the ragged family with **one long branch and all other branches of the same shorter length**, the exact reverse denominator has a closed finite formula in all degrees. The same formula includes two branches with arbitrary lengths.

Use the same local assumptions: residue characteristic p, ρ=v_R(p), distinct offset residues, d with s=v_p(d), offset stride ℓ with k=v_p(ℓ)<s. Put a=s−k, q=ℓ/d, H=long length−1, M=short length, and W(i)=ρ(ai+v_p(i!)). Write S for the split jet lattice and B for the physical-offset bank, in the same marked jet coordinates. The least w with π^w S⊆B equals the maximum of W(M−1) and
`W(n−j) − ρ v_p binom(n−j−1,M−1−j)`
over M≤n≤H and 0≤j<M. With no high part, use just W(M−1). Thus p-carries measure the reverse discount exactly, rather than merely upper-bounding it. For example, p=3, d=6, ℓ=1, lengths (5,2) give forward 5 and reverse 4; lengths (11,2) give forward 14 and reverse 13, with the worst reverse entry at grade 9 rather than grade 10.

## Proof

Write t=y/β where β is the common stride power and is a unit. The substitution t for y changes only integral unit factors. Put z(t)=(1+t)^q, and let V be the invertible constant Vandermonde with entries α_i^(ℓb), 0≤b<c₀. Through degree M−1 every branch and every column index b is active. Given target split jet coefficients f, multiply its low part by V⁻¹ to obtain independent integral target series g_b. The physical bank coefficients for each b are
`C_b = [z^(−b) g_b]_(<M)`.
Above degree M−1, the only active branch is the long one and only column 0 can still be adjusted. Its residual at grade n is therefore the negative spill from z^b C_b, with unit branch coefficients. The direct upper-part target itself is integral and contributes no denominators. Choosing g_1=t^j and all other g_b zero isolates an entry of the spill, so cancellations between different b's do not blunt the lower bound. The short grades cost exactly W(M−1), by the leading b=1 inverse coefficient.

For i=n−j>r=M−1−j, the spill entry from b=1 is
`S_r = Σ_(h=0)^r binom(−q,h) binom(q,i−h)`.
Let T_r be its final summand. Checking the ratio T_(r−1)/T_r, or subtracting the two consecutive partial formulas, gives
`S_r = T_r (i−r)(q+r)/(i q)`.
As q has negative p-valuation, (q+r)/q is a unit. The valuation of T_r is −W(r)−W(i−r), hence the valuation of S_r is exactly −W(i)+ρ v_p binom(i−1,r). For any other b with bq still p-nonintegral, the same formula uses the smaller deficit a−v_p(b), and therefore costs no more. If bq is p-integral, all these coefficients are integral. This proves the full maximum and its sharpness.

## The asymmetry grows even at fixed wild stride

If the high part is nonempty, reverse equality with W(H) holds exactly when binom(H−1,M−1) is a p-unit: W is strictly increasing, so only n=H,j=0 can reach it. More strongly the forward/reverse gap can grow as log_p(H) even with fixed p and fixed a≥1.

Take an integer b≥2, H=p^b+b and M=2b (assume 2b≤p^b). Put v=ceil(log_p(2b)). If a spill has i=n−j≤H−b, its loss to W(H) is already at least ρ a b. Otherwise let Δ=H−i<b; j≤Δ. The low b digits of i−1 encode b−Δ−1, strictly below r=2b−1−j. Both low numbers fit in v digits. Subtracting r from i−1 therefore propagates a borrow through every intervening zero digit from v up to b−1, giving at least b−v borrows. The short-bank cost also lies at least ρ a b below W(H), since H−(M−1)≥b. Thus the gap is at least ρ(b−v). The top spill itself gives gap at most ρ b (its subtraction uses at most b borrows). In this family the saving is ρ log_p H−O(ρ log log H), with no variation of the wild stride. It is still a comparison of two lattices inside one fixed local frame.

## A fast way to take the maximum

Write r=M−1−j and l=n−M, so i=r+l+1 and the cost divided by ρ is a i+v_p(r!)+v_p(l!)+v_p(i). For fixed v_p(i), it suffices to test the *largest* i≤H with that valuation: increase r,l coordinatewise inside their rectangle until the new total is attained. The two factorial valuations cannot decrease. At that i minimize v_p binom(i−1,r) on
`max(0,i−1−(H−M)) ≤ r ≤ min(M−1,i−1)`.
A base-p digit DP needs only the borrows in i−1−r, r−lower, and upper−r, plus accumulated cost in the first subtraction. Retain only terminal states with all borrows zero. Thus only O(log_p H) targets i and O(p log_p H) digit operations per target are needed (integer valuation of factorials by digit sums). The replay below uses the smaller direct maximum for comparison.

## Exact replay against marked matrix inversion

```js
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
function R(a,b=1n){if(b<0n){a=-a;b=-b}const g=gcd(a,b);return [a/g,b/g]}
const add=([a,b],[c,d])=>R(a*d+b*c,b*d);
const neg=([a,b])=>[-a,b];
const mul=([a,b],[c,d])=>R(a*c,b*d);
const div=(x,[a,b])=>mul(x,R(b,a));
const z=()=>[0n,1n],one=()=>[1n,1n];
const vp=(a,p)=>{if(!a)return Infinity;let n=0;while(a%p===0n){a/=p;n++}return n};
const val=([a,b],p)=>vp(a,p)-vp(b,p);
function C(A,B,n){let v=one();for(let i=0;i<n;i++)v=mul(v,R(A-B*BigInt(i),B*BigInt(i+1)));return v}
function inv(M){
 let m=M.length;
 const W=M.map((row,i)=>[...row,...Array.from({length:m},(_,j)=>i===j?one():z())]);
 for(let j=0;j<m;j++){
 const h=W.findIndex((row,i)=>i>=j&&row[j][0]);if(h<0)throw Error('singular');
 [W[h],W[j]]=[W[j],W[h]]; const d=W[j][j];
 W[j]=W[j].map(x=>div(x,d));
 for(let i=0;i<m;i++)if(i!==j&&W[i][j][0]){
 const f=W[i][j];W[i]=W[i].map((x,k)=>add(x,neg(mul(f,W[j][k]))));
 }
 }return W.map(row=>row.slice(m));
}
function compare(p,d,l,m){
 const rows=[],cols=[];
 for(let j=0;j<Math.max(...m);j++){
   const active=m.map((x,i)=>i).filter(i=>j<m[i]);
   for(const i of active)rows.push([j,i]);
   for(let a=0;a<active.length;a++)cols.push([j,a]);
 }
 const G=rows.map(([g,i])=>cols.map(([j,a])=>{
   if(g<j)return z();
   const x=C(BigInt(l*a),BigInt(d),g-j);
   return i===1&&l*a%2?neg(x):x;
 }));
 const size=M=>Math.max(0,...M.flat().map(x=>-val(x,BigInt(p))));
 return [size(G),size(inv(G))];
}

function rev(p,a,H,M){
 const v=n=>{let z=0;while(n&&n%p===0){z++;n/=p}return z};
 const F=[0];for(let i=1;i<=H;i++)F[i]=F[i-1]+v(i);
 let b=a*(M-1)+F[M-1],w=['short',M-1];
 for(let n=M;n<=H;n++)for(let j=0;j<M;j++){
 const c=a*(n-j)+F[M-1-j]+F[n-M]+v(n-j);
 if(c>b){b=c;w=[n,j];}
 }
 return [b,w]
}
let tested=0;
for(const p of [3,5,7])for(const a of [1,2])
for(let H=0;H<=11;H++)for(let M=1;M<=H+1;M++){
 const [forward,reverse]=compare(p,2*p**a,1,[H+1,M]);
 if(reverse!==rev(p,a,H,M)[0])throw Error([p,a,H,M,reverse]);
 tested++;
}
if(tested!==468||String(compare(3,6,1,[11,2]))!=="14,13")throw Error("replay");
```

This computes a reverse inclusion in a fixed **local** jet frame. It does not assert the same formula when multiple larger multiplicities interlace, or compatibility of local frames across primes. The original [Project 03 named-offset identity](https://github.com/Deicyde/alpoge-dec14/blob/97456339/Arithmetic/project-03/src/P/M35734.lean#L88-L130) supplies the model's motivation, not this p-adic inclusion.
