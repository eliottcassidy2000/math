# The primorial rare-jump pair law retains the common factor
December 12, 2026. [Lagrange's all-power jump law](lagrange_ramanujan_primorial_all_fixed_powers_buchstab_rare_jumps_20261212.md) transfers the [archived harmonic-address genealogy](harmonic_address_collision_genealogy_buchstab_marks_20261210.md) to one near-cutoff Ramanujan summand at a time. The archived genealogy has independent residual integers, so a common rough factor disappears there. Two hits in the *same* primorial sample behave differently: the shared factor survives in a positive fraction of rare pairs. The result below is for raw divisor hits in a fixed proportional shell, not a second-order expansion for the untruncated centered Ramanujan sum.

## Statement

Fix 0<α<1 and B>1; set y=L^α, Q=∏_{p≤y}p. In any fixed unit class mod Q with complete-period sampling, let N count the y-rough integers d in (L/B,L] dividing the sample. Write H=log L. Define ν(ds)=1_{[α,1]}(s) ds/s and the measure

    U = δ_0 + Σ_{k≥1} ν^{*k}/k! = δ_0 + r(s) ds.

Only finitely many terms matter for s≤1. This is the unordered version of the archive's log-prime simplex; at c∈(α,1], r(c)=ω(c/α)/α, with ω Buchstab's function. Set r(c)=0 for c<α; its value at α is irrelevant below. Define

    A = r(1),
    J = ∫_α^{1−α} r(s) r(1−s)^2 ds,    with J=0 if α≥1/2.

Then
     
    H² E[N(N−1)] → (A²+J)(log B)²,
    H² P(N=2) → (A²+J)(log B)²/2,
    P(N≥3) = O_{α,B}(H⁻³).

More precisely, order the two hits uniformly on N=2. Their size marks d/L and e/L converge to independent log-uniform points of [1/B,1] and are independent of the gcd exponent log gcd(d,e)/H. That exponent has an atom A²/(A²+J) at zero (from *exactly coprime* hits) and density r(s)r(1−s)²/(A²+J) on (α,1−α). Thus sizes do not signal whether the two summands shared a factor. Pushing the sizes through the bounded step function u↦m(1/u), with m(t)=Σ_{n≤t}μ(n)/n, gives the same independence for the two individual near-cutoff Ramanujan marks.

For 1/3<α<1/2 the shared part comes from two semiprimes pq and pr, and
     
    A = 1 + log((1−α)/α),
    J = ∫_α^{1−α} ds/[s(1−s)^2]
      = 2 log((1−α)/α) + 1/α − 1/(1−α).

At α=2/5 the shared coefficient is about 1.6443 versus the coprime coefficient about 1.9753: about 45% of exact two-hit samples share a prime. An independent-hit approximation misses this even with the correct one-hit intensity.

## Proof of the pair law

CRT gives probability 1/lcm(d,e) for a specified pair. Write d=ga, e=gb with g=gcd(d,e). In the fixed shell, distinct d,e cannot divide one another for large L, because a nontrivial rough quotient exceeds y>B. Thus a,b>1. Their weight is 1/(gab). For size intervals I,K⊂[1/B,1], temporarily sum over all rough g, a,b>1 with ga/L∈I and gb/L∈K, with no coprimality or squarefreeness conditions. All three factors are at most L and carry at most floor(1/α) prime factors apiece. The excess from gcd(a,b)>1 is O_α(1/y): a repeated prime contributes p⁻², and all other factors are bounded by finite powers of the bounded sum Σ_{y<p≤L}1/p. This also handles repeated factors within g,a,b, shared primes across any two of them, and the artificial diagonal a=b. Consequently none affects the pair limit.

For a fixed proportional interval I=[i,j] of positive length, write b_I=log(j/i). The elementary shell estimate we need is

    H Σ_{a>1 rough, a∈L^{c_L} I} 1/a → b_I r(c)
    whenever c_L→c in [0,1] and c≠α.

The left side is uniformly O_{α,B}(1). To prove it, separate a into k prime factors and sum over ordered products, dividing by k!, with repeated factors negligible. For k=1, use the [prime number theorem](https://dlmf.nist.gov/27.2) and partial summation, uniformly at scale L^{c_L}; the cutoff makes the sum empty eventually for c<α. For k≥2, fix the first k−1 primes, with exponents s_i. Away from the boundary c−Σ s_i=α, summing the final prime gives b_I/[H(c−Σ s_i)] if the remaining exponent exceeds α, and zero below α. The reciprocal-prime measure in the s coordinate tends weakly to ν, again by partial summation. A bounded-ratio final prime interval restricted to p>y has reciprocal mass O(1/H) uniformly, giving the bound as well as control of the discarded boundary layer: the limiting (k−1)-fold product measure gives zero mass to the boundary hyperplane. This proves the convolution formula. For c=1 endpoints in [1/B,1] do not exceed L. The convolution density equals ω(c/α)/α by the same Buchstab simplex identity as in the archive; the proof may use the convolution definition throughout.

The measures Σ_{g≤L, rough} g⁻¹ δ_{log g/H} tend weakly to U restricted to [0,1]: multiply the prime measures, discard repeated primes, divide by k!, and note that the cutoff at s=1 has no limiting atom. The atom at 0 is exactly g=1. Apply the shell estimate to both cofactor sums with c_L=1−log g/H. Away from s=1−α, convergence is uniform on compact sets (the estimate holds along every convergent sequence c_L); the bounded estimate and absence of an atom at 1−α control its neighborhoods. For any interval of gcd exponents with boundary away from atoms, the rescaled pair intensity is therefore b_I b_K times the restriction of r(1−s)² U(ds). The exact atom g=1 can also be kept separately before taking the limit. This proves the measure assertion for factorial pairs.

## Why three hits cannot change the second-order constant

The contribution of triples with a nonsquarefree divisor is O_α(1/y): CRT supplies 1/lcm(d,e,f), expand each of the finitely many possible prime-incidence and multiplicity patterns, and sum the prime with multiplicity at least two against p⁻², all others against bounded reciprocal mass. For squarefree triples take the 3-row binary prime-incidence matrix M, whose rows are distinct. There are finitely many matrices at fixed α. If its rows had a fixed nonzero linear relation whose coefficients sum to a nonzero number, then log d, log e, log f=H+O_B(1) would contradict it for large L. A relation whose coefficients sum to zero would make three distinct binary vertices affinely dependent. But an affine line through two distinct cube vertices contains no third: a coordinate where the two vertices differ fixes the possible affine parameter to 0 or 1. Thus every matrix that occurs for large L has row rank three.

Choose three independent prime columns. After fixing the other primes, the shell inequalities and the inverse of the resulting 3×3 matrix force each selected log prime into an interval of bounded length. Each reciprocal prime sum there is O_{α,B}(1/H), uniformly, because the primes exceed y. Summing the other factors using bounded total reciprocal mass proves E[N(N−1)(N−2)]=O(H⁻³). The factorial pair mass on N≥3 is bounded by that same third moment. On N=2 there are exactly two ordered pairs; this proves the probability law and the mark law. Rank three is special to triples: four distinct cube vertices can be affinely dependent, so this proof does not give a Poisson law for all higher clusters.

## Finite replay

Exact complete-period counts for 27 small grids (21,671 residues), plus 29,760 affine-rank checks. These checks verify the CRT and rank gates, not the limiting estimates.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a/gcd(a,b)*b;
let grids=0,residues=0,rankChecks=0;
for(let L=7;L<=15;L++)for(let y=2;y<=4;y++){
 const P=[2,3,5,7,11,13],Q=P.filter(p=>p<=y).reduce((a,b)=>a*b,1);
 const E=Array.from({length:L},(_,i)=>i+1).filter(d=>2*d>L&&gcd(d,Q)===1);
 const period=E.reduce(lcm,1);
 let first=0,second=0,third=0,exactTwo=0;
 for(let x=0;x<period;x++){
  const n=E.filter(d=>(Q*x+1)%d===0).length;
  residues++;first+=n;second+=n*(n-1);third+=n*(n-1)*(n-2);exactTwo+=(n===2);
 }
 let a=0,b=0,c=0,split=0;
 for(const d of E){a+=period/d;for(const e of E)if(d!==e){
  const g=gcd(d,e);b+=period/lcm(d,e);
  split+=(period/g)/(d/g)/(e/g);
  for(const f of E)if(f!==d&&f!==e)c+=period/lcm(d,lcm(e,f));
 }}
 if(a!==first||b!==second||c!==third||Math.abs(b-split)>1e-8||b-2*exactTwo>c)throw Error([L,y]);
 grids++;
}
for(let a=0;a<32;a++)for(let b=0;b<32;b++)for(let c=0;c<32;c++)if(a!==b&&a!==c&&b!==c){
 const D=new Set(Array.from({length:5},(_,i)=>[ ((a>>i)&1)-((c>>i)&1),((b>>i)&1)-((c>>i)&1)]).map(p=>p.join(',')));
 const pairs=[...D].map(s=>s.split(',').map(Number));
 if(!pairs.some(([u,v])=>pairs.some(([w,z])=>u*z!==v*w)))throw Error('affine rank');
 rankChecks++;
}
console.log({grids,residues,rankChecks});
```
