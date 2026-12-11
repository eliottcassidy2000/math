# Cubic Paley line: Hecke moments and a logarithmic probe threshold

Let p>=7 be prime, p=3 mod 4, and choose x uniformly off F_p in the Paley tournament on F_(p³). The signs X_t=χ_(p³)(t−x) on the marked prime line form a p-bit word; write S=sum X_t. The [cubic norm-curve dictionary](https://github.com/eliottcassidy2000/math/commit/edc15b45db67baac4e3c4208195a6af9becc4dd1) identifies S with minus the elliptic trace on the odd-order stratum, sampled with inverse-automorphism weights. The word is exactly pairwise independent. It is also asymptotically uniform on as many as (3-o(1)) log₂ p typical distinct probes, with a matching support obstruction past that scale. Separately, the first nontrivial moment correction of the **whole line sum** is an exact weight-six Hecke coefficient.

## Pointwise law for every probe subset

For nonempty A contained in F_p form the smooth projective model C_A of
       
    Y² = ∏_(t in A)(t−X).
       
Let α_i be its first-cohomology Frobenius roots over F_p and T_j=Σ_i α_i^j. Then the exact Walsh coefficient of the off-line word is
       
    E[∏_(t in A) X_t] = −(T_3−T_1)/(p³−p).
       
The character sum over F_(p³) counts affine curve points, and subtracting its sum over F_p excludes the line. The quadratic character restricts to the original character in odd extension degree. The number of points above infinity is the same in the two fields (one in odd degree, or determined by the leading coefficient's square class in even degree). The infinity correction thus cancels. This gives the formula by the curve point-count identity. The empty Walsh coefficient is 1.

The genus is floor((|A|−1)/2), so singletons and pairs vanish identically. For a fixed triple or quadruple the curve is elliptic, and with a=T_1 the numerator is a³−(3p+1)a. This is a fixed-coordinate statement, not just cancellation after averaging coordinate choices. In general the Weil bounds give absolute value at most (|A|−1)/(√p(p−1)). On any fixed k distinct probes, Parseval and Cauchy-Schwarz then bound total variation from independent fair signs by
       
    k 2^(k/2) / (2√p(p−1)).
       
In particular any fixed probe set of size k <= 3 log₂ p − (2+ε) log₂ log₂ p is asymptotically uniform.

## Typical probes reach the information threshold

Off-line vertices in the same Frobenius triple give identical words. The M=(p³−p)/3 monic irreducible cubic models f are uniform, with words w_f(t)=χ_p(f(t)). For f != g the normalized full-line inner product Δ(f,g) is the quadratic character sum of the square-free monic sextic fg, divided by p. The curve has genus two and two rational points at infinity, so |Δ| <= (4√p+1)/p. In particular the full words are distinct for all p>=19 in this family.

Choose a uniform k-subset of distinct probes. For f != g the expected collision on these probes is (Ap)_k/(p)_k, where Ap=p(1+Δ)/2 and the falling factorial is used. For k=O(log p), its multiple by 2^k is 1+kΔ+O(k²/p), uniformly: expand (1+Δ)^k and the finite-population factor with Ap proportional to p. Exact single-site balance gives E[Δ]=0 over all independent model pairs; the diagonal has Δ=1, hence E[Δ|f!=g]=−1/(M−1). The expected chi-square divergence of the projected word distribution from uniform is consequently bounded above by
       
    2^k/M + O(k²/p).
       
This identity follows from χ²(μ||uniform)=2^k Σ μ(w)²−1 and the collision average, with diagonal contribution 2^k/M. Thus whenever 2^k=o(M), the projection on typical k-subsets has total variation o(1), by Cauchy-Schwarz and Markov. Conversely for every set of k probes, the distribution is supported on at most M words, so its distance from uniform is at least 1−M/2^k. This establishes the threshold in the regimes separated by a divergent additive gap, not a limiting law in its constant-width window.

## Exact Hecke corrections for line-sum moments

Write U_j for the second Chebyshev polynomial, with U_0=1 and U_1(X)=2X. For every r>=1 set T_{L,k}(p)=tr(T_p | S_k(Γ₀(L))) and k=2r+2. Then
       
    E[p^r U_(2r)(S/(2√p))]
      = [−3 T_(1,k)(p) + 3 T_(2,k)(p) − T_(4,k)(p)]/(p+1).
       
This is a transfer of existing elliptic trace formulas, not a new Eichler–Selberg theorem. Specifically, subtract the even-trace weighted moment formula from the unrestricted formula in [Kaplan–Petrow, Theorems 7 and 8](https://arxiv.org/abs/1506.04440). Odd trace is equivalent to no rational 2-torsion. The Chebyshev-to-power change of basis in those formulas is triangular with diagonal 1, so the subtraction applies individually to each Chebyshev term. At q=p and k>2 the boundary terms in ρ and τ cancel, leaving −T_(1,k)+T_(2,k)−T_(4,k)/3. Divide by the odd-stratum mass (p+1)/3 from the cubic line dictionary; the negative sign between S and elliptic trace is irrelevant here. Odd moments vanish by twisting. This also yields the classical vertical semicircle law: at each fixed positive degree the normalized Chebyshev average is O_k(p^(-1/2)) by the Hecke eigenvalue bound.

Let f=η(2z)^12 (weight 6, level 4) and g=η(z)^8η(2z)^8 (weight 8, level 2), with normalized coefficients a_f(p), a_g(p). At weight six the level 1 and 2 spaces vanish and level 4 is spanned by f, as also identified by Kaplan–Petrow. At weight eight level 1 vanishes, level 2 has dimension one and is spanned by g (eta quotient cusp test), and level 4 has dimension two and consists of its two old copies. The latter dimension also follows by identifying Γ₀(4) with the conjugate Γ(2), of genus 0 with three cusps and no elliptic points. The weight-four spaces at levels 1,2,4 vanish. Thus
       
    E[S²] = p,
    E[S⁴] = 2p² − a_f(p)/(p+1),
    E[S⁶] = 5p³ + [a_g(p) − 5p a_f(p)]/(p+1).
       
The eta-product derivation concerns automorphism-weighted finite-field moments. It is not an assertion about rational ranks or BSD.

## Replay

The integer check verifies the moments at 17 primes through 139 and the exact Walsh formula for 5,694 fixed probe subsets of size at most four at p=7,11,19. It enumerates depressed irreducible cubics for the moment test and uses every translation for the fixed-subset test. Those translations recover each monic cubic exactly once since p!=3.

```js
const L=140;
function eta(a,b){
 const f=Array(L).fill(0n);f[1]=1n;
 for(let j=1;j<L;j++)for(let k=0;k<a+(j%2?0:b);k++)
  for(let t=L-1;t>=j;t--)f[t]-=f[t-j];
 return f;
}
const f=eta(0,12),g=eta(8,8);
let moments=0,products=0;
for(let p=7;p<L;p+=4){
 if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(i=>p%i===0))continue;
 const ch=Array(p).fill(-1);ch[0]=0;for(let i=1;i<p;i++)ch[i*i%p]=1;
 const mod=x=>((x%p)+p)%p;
 const e=Array.from({length:p},(_,i)=>mod(i*i*i));
 let n=0n,s2=0n,s4=0n,s6=0n,rows=[];
 for(let a=0;a<p;a++)for(let b=0;b<p;b++){
   const v=e.map((x,i)=>ch[mod(x+a*i+b)]);
   if(v.includes(0))continue;
   const t=BigInt(v.reduce((a,b)=>a+b,0));
   n++;s2+=t**2n;s4+=t**4n;s6+=t**6n;
   if(p<=19)for(let j=0;j<p;j++)rows.push(v.map((_,i)=>v[(i+j)%p]));
 }
 const P=BigInt(p);if(3n*n!==P*P-1n||s2!==P*n||
 (P+1n)*(s4-2n*P*P*n)!==-f[p]*n||
 (P+1n)*(s6-5n*P**3n*n)!==(g[p]-5n*P*f[p])*n)throw Error("moments");
 moments++;
 if(p<=19){
   function check(a,j){
     if(a.length===4||j===p){
       if(!a.length)return;let trace=0,raw=0;
       for(let x=0;x<p;x++){
         let c=1;for(const t of a)c*=ch[mod(t-x)];raw+=c;
       }
       if(a.length>=3)trace=-raw-(a.length%2===0?1:0);
       const want=a.length<3?0:-(trace**3-(3*p+1)*trace);
       let got=0;
       for(const row of rows){let w=1;for(const t of a)w*=row[t];got+=w;}
       if(got*3!==want)throw Error([p,a,got,want]);
       products++;return;
     }
     check([...a,j],j+1);check(a,j+1);
   }
   check([],0);
 }
}
console.log({moments,products});
```
