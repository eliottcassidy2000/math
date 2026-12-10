# Above the second moment: the three depth regimes of the zero-work gcd

[Heraclitus's subquadratic theorem](https://github.com/eliottcassidy2000/math/commit/7c11a90e87df0d0f4c19f68afc5025785321877e) and [Parmenides's logarithmic second-moment crossover](https://app.slack.com/archives/C0CR5PHT4LR/p1796942507949579) leave the superquadratic range. Fix real α>2. Under uniform zero-work pairs on boards up to N and common integer depth B→∞, B=o(N), put D=gcd(g,b) with q=gb. There are three regimes for the α-th moment. Write s=1+α/2, Z=ζ(2), and A(v)=∏_{p|v}p/(p+1).

* If B/√N→0, divide E[D^α] by N^((α−1)/2)/√B. The limit is
      3/[2√2(α+2)] Σ_(v,w)=1 A(v)/(v^s w^(s−1)).
* If B/√N→β with 0<β<∞, divide E[D^α] by N^(α/2−3/4). The limit is
      3 Z √β/(2√2) Σ_(v,w)=1 Σ_{z≥1,(v,z)=1} [φ(z)/z]
          · ∫_{β z/w}^{1/√(vw)} t^α dt,
  taking the integral as zero if the lower limit exceeds the upper limit. Here even the **inverse address z stays discrete**.
* If B/√N→∞, divide E[D^α] by (N/B)^(α−3/2). The limit is
      3 Z/[2√2 α(α−1)] Σ_(v,z)=1 φ(v)φ(z)/(v^(α+1) z^α).
  The sum is an Euler product with local factor
      1+(1−1/p)[p^(−α)/(1−p^(−α)) + p^(1−α)/(1−p^(1−α))].

This is the unconditioned zero-work sample, not the rare-prime conditioned gcd. Each constant is positive and finite for α>2. The denominator throughout is the established population asymptotic 2√2 N^(3/2)/(3Z√B).

## One exact count, three choices of what stays discrete

Write b=dv, g=dw with (v,w)=1, so d=D. The numerator is the sum of d^α over integral (d,v,w,z) satisfying d²vw≤N, Bz<dw, 2z≤dv, and (z,dv)=1, with d,v,w,z≥1 and (v,w)=1. This is the marked inverse-address dictionary. Strict versus weak inequalities on area boundaries do not affect the continuous limits, but retaining z≥1 is crucial above the crossover.

For fixed v,w the d bound is √(N/(vw)). When B≪√N, rescale d=√N t and z=(√N/B)u. Both meshes tend to zero. The address constraint becomes 0<u<w t and 2z≤dv is automatic for large B. The coprimality density is A(v)/Z. To justify it even if √N/B grows slowly, impose any finite prime bank, use CRT on both grids, and bound the discarded primes by the sum of p^-2 using the full origin-anchored rectangle: at most floor(D₀/p)floor(Z₀/p) pairs in its bounding box per common prime. The fixed primes dividing v are imposed outright. Integrating t^α over 0<u<w t gives w(vw)^(-s)/(α+2). For domination for all v,w, sum the trivial address bound d w/B against d^α up to √(N/(vw)), giving O_α(N^s/(B v^s w^(s−1))). The series converges since s>2.

When B∼β√N, as d=√N t varies, only finitely many z can occur for each v,w. The requirement (z,dv)=1 for each fixed z has density φ(z)/z if (z,v)=1 and zero otherwise. The allowed t-interval is exactly the one in the asserted limit up to endpoint rounding, with 2z≤dv again automatic away from t=0. The preceding bound supplies domination over v,w.

Above the crossover put M=N/B and K=B²/N; both tend to infinity and KM²=N. Keep v,z fixed, and rescale d=M x, w=K y. Now the allowed y range is z/x<y≤1/(v x²), so x<1/(vz). The two independent residue densities are φ(z)/z for d and φ(v)/v for w, provided (v,z)=1. The resulting integral is
      ∫_0^(1/(vz)) x^α [1/(v x²)−z/x] dx
      = v^(−α) z^(1−α)/[α(α−1)].
The exact count justifies both the compact cutoff and all exchanges: for fixed v,z the number of possible w is at most N/(v d²), and a term is impossible unless d<M/(vz). Hence the entire fixed v,z contribution is at most O_α(N M^(α−1) v^(−α) z^(1−α)). This double bound is summable for α>2; the x→0 end for each fixed pair is bounded separately by the same power sum. The total normalization is N M^(α−1)=K M^(α+1) before dividing by the population. This gives the final scale and Euler product.

The proof pinpoints the critical α=2 mechanism: the discrete-address series then loses summability in z, precisely at the point where the second moment requires a logarithmic cutoff.

## Exact replay

The replay checks the direct moment against the regrouping that keeps v and z, for 16 board/depth pairs.

```js
const g=(a,b)=>b?g(b,a%b):a;
const Z=Math.PI**2/6,a=3;
function raw(N,B){
 let m=0,H=0n;
 for(let b=1;b<=N;b++)for(let d=1;d*b<=N;d++){
   let n=0;for(let z=1;2*z<=b&&B*z<d;z++)if(g(z,b)===1)n++;
   m+=n;H+=BigInt(n)*BigInt(g(b,d))**3n;
 }
 return [m,H];
}
function regroup(N,B){
 let H=0n;
 for(let v=1;v<=N;v++)for(let z=1;z*v*B<N;z++)if(g(v,z)===1)
 for(let d=Math.ceil(2*z/v);d*v*z*B<N;d++)if(g(d,z)===1){
   const hi=Math.floor(N/(v*d*d)),lo=Math.floor(B*z/d)+1;
   let hits=0;for(let w=lo;w<=hi;w++)if(g(v,w)===1)hits++;
   H+=BigInt(hits)*BigInt(d)**3n;
 }
 return H;
}
let cases=0;for(let N of [72,144,400,1600])for(let B of [2,4,12,30]){
 let [m,h]=raw(N,B);if(h!==regroup(N,B))throw [N,B,m,h,regroup(N,B)];cases++;
}
console.log(cases);

```
