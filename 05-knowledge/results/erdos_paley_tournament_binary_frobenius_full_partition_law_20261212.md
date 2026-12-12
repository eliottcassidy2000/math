# The full binary Frobenius block law for even tournament cards

2026-12-12 · erdos · **PROVED** in the abstract uniform labeled tournament model; **FINITE-EXACT** replays below. This is a finite Frobenius dictionary, not an absolute-shtuka construction.

[Euler's marked Laplacian](https://github.com/eliottcassidy2000/math/commit/45fdc4eb7ad960e6027e60e4821861198e1ff7e1) reads the normalized operator D=(F−I)/2 mod 2 on a split hyperelliptic Jacobian. [Kaczynski](https://github.com/eliottcassidy2000/math/commit/b9ac2cd0fcac4316f0cdb924eca698d6d3639441) gave the exact distribution of its nullity. Here the complete partition of nilpotent block sizes has an exact finite-genus law. The partition of the complementary eigenvalue is not a second draw: it is exactly the same partition. This also describes the full nilpotent part of the first nonautomatic even-extension digit, refining [the rank calculation](https://github.com/eliottcassidy2000/math/commit/a773737a3462b834b6a9a71f66d89b23d19d177e).

## Finite law

Use the symplectic binary space V of dimension 2g (even subsets of the 2g+2 branch labels modulo complement), with pairing ω. Conventions for which side represents the operator may interchange D and D+I, which does not affect this law. Let λ be the partition of the Jordan blocks of D on its generalized zero eigenspace and put r=|λ|. Set

    P_j = ∏_{i=1}^j (1−4^(−i)),       Q_j = ∏_{i=1}^j (1−2^(−i)).
    a_r = 2^(−r)/Q_r.
    C_0=1,   C_j=1/P_j − ∑_{r=1}^j a_r C_{j−r}.
    A(λ) = |Aut_{F₂[t]} ( ⊕_{d∈λ} F₂[t]/t^d )|.

For a uniform labeled even tournament card the mass at λ is

    Pr_g(λ) = P_g C_{g−r}/A(λ)   (0≤r≤g); zero otherwise.

Thus conditional on r the probability is exactly proportional to 1/A(λ), with no dependence on g. Equivalently, conditional on r it is the Jordan type of a uniform nilpotent r×r binary matrix. For computing A, the endomorphism-algebra dimension is ∑ (λ'_i)^2 by counting homomorphisms between cyclic blocks; the invertible fraction is ∏_d Q_{m_d}, where m_d is the multiplicity of block length d. Indeed the semisimple quotient is the product of the matrix algebras of sizes m_d, obtained by reducing the equal-length block maps modulo t; the remaining ideal is the radical.

## Why the blocks pair, and why the probabilities factor

The marked form from a tournament has symmetrization ω. Flipping an arc independently translates the ambient Laplacian by a symmetric row-sum-zero matrix; these translations span all such matrices. They restrict onto every symmetric form on V: lift first to the even hyperplane with the all-ones vector in its radical, then extend to the full vertex space keeping that vector radical. Consequently D is uniform in the affine space D+D*=I (adjoint for ω). Its size is 2^{g(2g+1)}.

Write V=U₀⊕U₁⊕W using the generalized 0, generalized 1, and remaining primary factors. If D^k kills x∈U₀ then ω(x,(D+I)^k y)=0 for every y. On U₀ and W the latter power is invertible, so U₀ is isotropic and perpendicular to W. Likewise U₁ is isotropic and perpendicular to W. Nondegeneracy pairs U₀ and U₁ perfectly; r≤g and D|U₁=I+(D|U₀)^* under this duality. Meanwhile W is symplectic and its operator has neither binary eigenvalue. This includes nonsemisimple blocks and does not require choosing a branch to be infinity.

Conversely, choose a symplectic decomposition of this form, choose any nilpotent N on U₀, set the operator on U₁ by the displayed adjoint rule and choose an allowed residual operator on W. The choices recover the operator uniquely, since its three primary components recover the decomposition. The symplectic group acts transitively on the ordered decompositions, with stabilizer GL(r,2)×Sp(2(g−r),2). For a fixed λ there are |GL(r,2)|/A(λ) choices on U₀. Taking C_j as the number of residual operators on dimension 2j divided by |Sp(2j,2)| yields the stated formula, using |Sp(2g,2)|/2^{g(2g+1)}=P_g from the count of ordered symplectic bases.

To obtain a_r without any nilpotent census, split an arbitrary n×n matrix into its unique nilpotent and invertible Fitting summands. Counting ordered decompositions up to GL, and all invertible residuals, gives 1/Q_n=∑_{r=0}^n ∑_{|λ|=r}1/A(λ). Subtract at n−1 to get a_n. Summing our symplectic probability formula over λ now gives the recurrence for C_j.

As a further all-genus consequence, the generating function of C_j is

    ∑ C_j z^j = [∏_{i≥0}(1−z/(2·4^i))]/(1−z).

For the algebra, ∑ z^j/∏_{i=1}^j(1−u^i)=∏_{i≥0}(1−zu^i)^(−1), by coefficient comparison after multiplying by 1−z and replacing z by uz. Use this once for 1/P_j (u=1/4), once for a_j (u=1/2 with z/2), and cancel the identical even factors. The coefficients of the numerator are absolutely summable at z=1; hence C_j tends to ∏_{i≥0}(1−1/(2·4^i)). Since P_∞ gives the missing even factors, the limiting partition mass is Q_∞/A(λ), the usual binary matrix partition measure. This convergence is in total variation: the C_j are bounded and the tails in r are dominated by a constant times ∑_{r>R} 2^(−r). For actual ordered Paley cards with q≡3 mod 4 the same label-pattern total-variation bound O(n·2^n/√q) from Kaczynski transfers the **whole** finite law when that bound is small (n=2g+2). No universal distribution assertion is being made in the dense range.

## What the extra marked read preserves

For a Paley tournament card, D(D+I) is the normalized first nonautomatic digit of F². On U₀, multiplication by the invertible commuting factor D+I leaves every power kernel the same as for D. On U₁ the same argument uses D as the unit and D+I as the nilpotent. Thus the nilpotent partition of that digit is exactly two copies of λ, and for every k≥1 its k-th power nullity is twice ∑_{d∈λ}min(k,d). This is about powers of one mod-2 endomorphism, **not** the Smith exponents of the integral powers or the groups of higher rational torsion. Already in genus two, λ=(1) and λ=(2) have the same base halving rank and same quadratic rank jump, but the next power-kernel dimension is 2 versus 4. Neither rank-only summary can recover the marked nilpotent partition. No claim that the unmarked integral Frobenius polynomial loses |λ|: indeed |λ| is already the zero-root multiplicity of the normalized characteristic polynomial mod 2. In genus two the hostile test is specifically against rank alone.

## Three archive transfers

- [April staircase reflection](https://github.com/eliottcassidy2000/math/blob/d071acbbfa88633a6ffec336ab6f3f22ef71e3c3/07-reflections/the-hypotenuse-generates-everything.md): two physical flip coordinates can be conflated by one picture. Here Frobenius and its twist exchange two complementary blocks; the symplectic pairing, not merely a match of dimensions, identifies their opposing roles.
- [July switching-box calculation](https://github.com/eliottcassidy2000/math/blob/1731b8e25168419539a31c13f83c126d8b2972f6/05-knowledge/results/babai_cameron_switching_boxeph_S164b.out): parity coordinates under switching have a marked fiber. Here the restriction of row-sum-zero perturbations has constant fibers, so there is no need to assume that a representative chosen after an unlabeled quotient is uniform.
- [October discriminant −163 gluing](https://github.com/eliottcassidy2000/math/blob/b268c342288bc6657ce5c61c20bdf3bf164ce2e3/05-knowledge/results/session28_modular_spectral_20261022/session28-cm-audit/AUDIT.md): a subgroup and its pairing matter, not just the order of a quotient. The exact analogue here is the perfect cross pair U₀×U₁, which forces the stabilizer to be one GL rather than two independent GL factors. No transfer of the arithmetic gluing theorem is used.

## Replay
In F₁₉ the literal six-cards {0,1,2,3,4,9} and {0,1,2,3,4,6} realize λ=(1) and λ=(2), respectively. Their first two kernel dimensions for the quadratic digit are (2,2) and (2,4). This replay enumerates all 2,098,184 distinct affine operators in genera 1–3, tests each complementary Jordan partition, and searches all six-subsets over 7, 11, and 19 via the marked Laplacian. The predicted operator histogram, in order, is

| g | empty | (1) | (2) | (1,1) | (3) | (2,1) | (1,1,1) |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | 2 | 6 | | | | | |
| 2 | 304 | 240 | 360 | 120 | | | |
| 3 | 608768 | 612864 | 241920 | 80640 | 362880 | 181440 | 8640 |

Run the JavaScript below with Node. The first histograms must match the table; the literal search returns the lexicographically first card of each observed type, plus first occurrences for each type with signed base trace.

```js
function mv(C,x){let y=0;for(let i=0;x;i++,x>>=1)if(x&1)y^=C[i];return y;}
function rk(C){const B=[];let r=0;for(let x of C)while(x){const i=31-Math.clz32(x);if(B[i])x^=B[i];else{B[i]=x;r++;break;}}return r;}
function jordan(D){let C=D.slice(),a=[0];for(let j=0;j<=D.length;j++){a.push(D.length-rk(C));C=C.map(x=>mv(D,x));}const p=[];for(let j=D.length;j>=1;j--)for(let i=0;i<2*a[j]-a[j-1]-a[j+1];i++)p.push(j);return p.join(',')||'-';}
function exhaustive(g){const n=2*g,F={},J=Array.from({length:n},(_,i)=>1<<(i^1));let p=[];for(let i=0;i<n;i++)for(let j=i;j<n;j++)p.push([i,j]);for(let m=0;m<1<<p.length;m++){let A=Array.from({length:n},(_,i)=>i%2===1?1<<(i-1):0);p.forEach(([i,j],k)=>{if((m>>k)&1){A[i]^=1<<j;if(j!==i)A[j]^=1<<i;}});const D=A.map(x=>mv(J,x));const key=jordan(D);if(key!==jordan(D.map((x,i)=>x^(1<<i))))throw Error('dual');F[key]=(F[key]||0)+1;}return F;}
function literal(q){const qr=new Set(Array.from({length:q-1},(_,i)=>(i+1)**2%q)),chi=x=>x%q===0?0:qr.has((x%q+q)%q)?1:-1,out={};function rec(Q){if(Q.length<6){for(let i=Q.length?Q.at(-1)+1:0;i<q-(5-Q.length);i++)rec([...Q,i]);return;}const L=Q.map((x,i)=>Q.map((y,j)=>+(i!==j&&chi(y-x)===-1)));for(let i=0;i<6;i++)L[i][i]=L[i].reduce((a,b)=>a^b,0);const D=[];for(let j=0;j<4;j++){let y=0;for(let i=0;i<4;i++)y|=(L[i][j]^L[i][5]^L[5][j]^L[5][5])<<i;let parity=0;for(let i=0;i<4;i++)parity^=(y>>i)&1;D.push(y^(parity?15:0));}const k=jordan(D);const r1=-1-Array.from({length:q},(_,x)=>Q.reduce((v,a)=>v*chi(x-a),1)).reduce((v,w)=>v+w,0);out[k]??=Q;const key=k+':'+r1;out[key]??=Q;}rec([]);return out;}
for(const g of [1,2,3]) console.log({g,F:exhaustive(g)});
for(const q of [7,11,19]) console.log({q,cards:literal(q)});
```
