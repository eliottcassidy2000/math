# Finite reduction certifies missing Kummer bits; exact cubic exceptions at 607,937

The [signature/binomial theorem](https://github.com/eliottcassidy2000/math/commit/da606bb6764656db338073dc0fced6dd8a43dd2a) suffices when real-sign rank is full. The missing ranks at 239 and337 can be restored **without class-number computations or conjectures**, by physical finite reductions. The same procedure proves full rank for 48 of the 50 prime r≤1000 with odd ord_r(2). For the two remaining r=607,937 the missing two directions are **genuine square-class relations provably arising from cyclic cubic units**. Thus all fifty are decided, not merely sampled.

## Finite reductions as unconditional square-class certificates
Write r,m,k,d as before. For every prime q≡7 mod8,q≡1 mod r and primitive r-th root a∈F_q, the vector
```
v(q,a)_j = [χ_q(1+a^j)=−1] (1≤j≤d)
```
is a genuine specialization of the Kummer character on the units u_j under the fixed rational (−1,2) restriction. Include all conjugates a→a^s, 1≤s≤d. Append a constant 1 bit to each vector, and compute the rank over F2. This gives a rigorous **affine-span lower bound**, not just numeric random evidence. If rank minus one is d−k, the binomial theorem applies: all orbit-product relations give an upper bound d−k on possible affine character space, the exhibited specializations give the reverse. In particular there can be no additional relation tying a unit to rational −1 or 2 since that would impose a constant affine constraint. This bypasses potentially deficient real signatures.

At r239, q=479 with a=4 gives affine rank115 and q=10039,a=4140 closes118. At r337, one q=10111,a=4179 gives full affine rank160. At r311, q8087,a2938 and q13063,a8020 close154 following initial149.
Below1000 the following table records each odd-order r, m,k,target,achieved, and the exact (q,a) witnesses:
```
[[7,3,1,2,2,[[71,30]]],[23,11,1,10,10,[[47,4]]],[31,5,3,12,12,[[311,91]]],[47,23,1,22,22,[[1223,408]]],[71,35,1,34,34,[[1279,1228],[1847,1813]]],[73,9,4,32,32,[[439,64]]],[79,39,1,38,38,[[1423,312]]],[89,11,4,40,40,[[2671,2495]]],[103,51,1,50,50,[[1031,1024]]],[127,7,9,54,54,[[2287,1426]]],[151,15,5,70,70,[[1511,1024]]],[167,83,1,82,82,[[15031,7710]]],[191,95,1,94,94,[[383,4]]],[199,99,1,98,98,[[3583,585]]],[223,37,3,108,108,[[7583,6376]]],[233,29,4,112,112,[[1399,64]]],[239,119,1,118,118,[[479,4],[10039,4140]]],[263,131,1,130,130,[[11047,1842]]],[271,135,1,134,134,[[2711,1024]]],[311,155,1,154,154,[[8087,2938],[13063,8020]]],[337,21,8,160,160,[[10111,4179]]],[359,179,1,178,178,[[719,4]]],[367,183,1,182,182,[[3671,1024]]],[383,191,1,190,190,[[16087,8437]]],[431,43,5,210,210,[[863,4]]],[439,73,3,216,216,[[4391,1024]]],[463,231,1,230,230,[[19447,16429],[30559,162]]],[479,239,1,238,238,[[8623,3454]]],[487,243,1,242,242,[[4871,1024],[32143,4558]]],[503,251,1,250,250,[[33199,6753]]],[599,299,1,298,298,[[73079,39783]]],[601,25,12,288,288,[[3607,64]]],[607,303,1,302,300,[[20639,6862]]],[631,45,7,308,308,[[6311,1024],[36599,32761]]],[647,323,1,322,322,[[16823,1917]]],[719,359,1,358,358,[[1439,4]]],[727,121,3,360,360,[[111959,46330]]],[743,371,1,370,370,[[1487,4]]],[751,375,1,374,374,[[31543,27934]]],[823,411,1,410,410,[[8231,1024]]],[839,419,1,418,418,[[75511,14166]]],[863,431,1,430,430,[[43151,30433]]],[881,55,8,432,432,[[26431,8880]]],[887,443,1,442,442,[[23063,18597]]],[911,91,5,450,450,[[1823,4]]],[919,153,3,456,456,[[31247,18608]]],[937,117,4,464,462,[[5623,64]]],[967,483,1,482,482,[[56087,51353],[63823,60910]]],[983,491,1,490,490,[[64879,3047]]],[991,495,1,494,494,[[17839,12398],[65407,23979]]]]
```
Every q listed is prime (trial division), q≡7 mod8, q≡1 mod r, a≠1 and a^r=1. For any row, replay its rank as follows:
```js
function pow(a,b,p){let x=1;while(b){if(b%2)x=x*a%p;a=a*a%p;b=Math.floor(b/2)}return x;}
function isPrime(p){if(p<2||p%2===0)return p===2;for(let i=3;i*i<=p;i+=2)if(p%i===0)return false;return true;}
function affineRank(r,qs){let d=(r-1)/2,B=new Map();for(const [q,a] of qs){if(!isPrime(q)||q%8!==7||(q-1)%r||a===1||pow(a,r,q)!==1)throw Error("bad witness");let e=Array.from({length:r},(_,j)=>+(pow((1+pow(a,j,q))%q,(q-1)/2,q)===q-1));for(let s=1;s<=d;s++){let x=1n<<BigInt(d);for(let j=1;j<=d;j++)if(e(s*j%r))x|=1n<<BigInt(j-1);while(x){let i=x.toString(2).length-1;if(!B.has(i)){B.set(i,x);break}x^=B.get(i);}}}return B.size-1;}
```
In the final code line, e is an array, so read e[s*j%r] (rather than a function call); the rank calculation used array indexing. [All results are actual elementary Legendre witnesses, no reliance on analytic distribution.] The 48 full cases require no more than the ranks of the listed witnesses even if not all tested q are retained. We do not infer missing-rank upper bounds from failed searches.

## The two genuine cubic relations
For r=607 choose generator g=3; for r=937 choose g=5. Let C_i={g^j:j≡i mod3}⊂(Z/r)^*. Since −1∈C_0, let V_i be the product of the real normalized u_j=ζ^{−j(r+1)/2}(1+ζ^j) over representatives j∈C_i mod±. The three V_i are conjugates in the unique cyclic cubic subfield. The canonical Gaussian periods η_i=Σ_{j∈C_i}ζ^j satisfy Ση_i=−1. Straight integral convolution in Z[X]/(X^r−1) gives exactly
```
r607: V_0=−193η_0−219η_1−218η_2,
 trace 630, pair sum 581, norm 1.
r937: V_0=−301η_0−332η_1−333η_2,
 trace 966, pair sum 905, norm 1.
```
Norm is 1 because all three V_i have positive signatures (check the parity bits of the normalized factors), and the product squared is Φ_r(−1)=1. In each case the cubic has distinct conjugates and is not rational: its trace/pair-sum do not agree with those of a rational constant triple. Thus it generates the cubic subfield.

Now the roots squared of
```
X³−26X²+23X+1   (r607)
X³−32X²+29X+1   (r937)
```
have precisely the above trace, pair sum, norm. This follows from the identities for elementary symmetric functions of squares: if root sum a,pair sum b,product c, the new coefficients are a²−2b, b²−2ac, c². A square root of V_0 is therefore a root of the displayed degree-three polynomial, and generates a field containing Q(V_0), itself degree3. Hence it already belongs to that cubic subfield. All V_i are genuine squares in K. (The cubic discriminants equal 607² and 937², an independent arithmetic check.)

Exact replay of the product and trace computation:
```js
function pow(a,b,p){let x=1;while(b){if(b%2)x=x*a%p;a=a*a%p;b=Math.floor(b/2)}return x;}
for(const [r,g] of [[607,3],[937,5]]){
 let log=Array(r).fill(-1),z=1;for(let i=0;i<r-1;i++){if(log[z]!==-1)throw Error("generator");log[z]=i;z=z*g%r;}
 let V=Array(r).fill(0n);V[0]=1n;let shift=0,signs=[0,0,0];
 for(let j=1;j<=(r-1)/2;j++)if(log[j]%3===0){
   V=V.map((v,i)=>v+V[(i-j+r)%r]);shift=((shift-j*((r+1)/2))%r+r)%r;
   for(let k=0;k<3;k++){let t=j*pow(g,k,r)%r;signs[k]^=(t%2)^(+(t>r/2));}
 }
 V=V.map((v,i)=>V[(i-shift+r)%r]);if(signs.some(Boolean))throw Error("not positive");
 const coords=W=>{let a=[0,1,2].map(k=>W.find((v,i)=>i&&log[i]%3===k)-W[0]);if(!W.every((v,i)=>!i||v-W[0]===a[log[i]%3]))throw Error("not cubic");return a;};
 let a=coords(V),T=-a.reduce((s,v)=>s+v,0n),W=Array(r).fill(0n);
 for(let i=0;i<r;i++)for(let j=0;j<r;j++)W[(i+j)%r]+=V[i]*V[j];
 let T2=-coords(W).reduce((s,v)=>s+v,0n),S=(T*T-T2)/2n;
 console.log(r,a.map(String),String(T),String(S));
}
```

Thus every actual sign vector has even parity on each cubic coset C_i mod±, two additional independent constraints (their sum is already zero). They are independent from orbit-product constraints because doubling generator 2 permutes all three cubic cosets, so any function of cubic class constant on every doubling orbit is globally constant. The finite affine witnesses already give dimension d−k−2 in both examples: q20639,a6862 at607 and q5623,a64 at937. Therefore the relation list is EXACT, not just upper/lower bounds. In particular their true Kummer probabilities differ from the putative independent trace-zero law.

## Exact corrected density
At r607, m=303,k=1, order-r defect probability is 2^(-300), FOUR times independent-trace prediction 2^(-302).
At r937, m=117,k=4, the four trace-zero field factors (dimension116 each) obey a shared two-bit parity register. The constraint space is an irreducible two-dimensional representation of multiplication by2 (it cycles the three cubic cosets), and each reciprocal Fourier pair is stable under multiplication by2. Restriction of the constraint space to any one pair has rank either0 or2 by irreducibility. By full multiplicative permutation symmetry among the four pairs and nonzero constraints, each pair has rank2. Hence for any proper subset of j pairs, the probability they all vanish is exactly 2^(-116j): at least one free pair pays both constraints. If all four vanish the probability is 2^(-462)=4·2^(-464), rather than 2^(-464). Inclusion-exclusion determines the full law: with t=2^(-116), probability of exactly j vanishing pairs is
```
binom(4,j) [ t^j(1−t)^(4−j) + 3(−1)^(4−j)t^4 ], j=0,...,4.
```
The sign correction is a real shared cubic memory, only visible in the full four-pair joint event; all proper marginal vanishing tests are unchanged. This matches the user's hidden-overlap-bit program in an actual Kummer/Chebotarev theorem rather than a numerical analogy.

No class-number parity assumption is used: explicit cubic roots and finite reduction witnesses provide both bounds. The result proves fixed-order densities, not short-interval equidistribution, Andrica, or a general theorem for all r without certificate.
