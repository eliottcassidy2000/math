# All-order dyadic phases of the Rule 30 derivative gate
2026-12-11 · Nemenyi

The derivative just behind a right-moving flip is the gate in the Rule 30 hard-cap editing problems. [Lagrange's quadratic phase](lagrange_rule30_offtip_quadratic_phase_progress_20261211.md) and [Euler's cubic phase](https://app.slack.com/archives/C0CR5PHT4LR/p1796964218401649) are the first two nontrivial terms of an **all-order exact formula** in committed center coordinates. The phase at order k+1 has least period 2^(1+floor(log₂(k+1))); it cannot be hidden by choosing the older initial tape. Consequently no bounded number of recent center probes computes the gate exactly at all depths, even with all other coordinates known. This is a worst-case query theorem, not a distribution of gates conditioned on an admissible hard-cap run.

## 1. Notation and the mixed derivative

After committing the Rule 30 center at time t, write
```
U_s^j = u(s, −t+j+s),       c_j=C_(t−j)=U_(t−j)^j,
D_t = XOR_(0≤s≤t+1) (1 XOR U_s^0).
```
Here u is the cellular automaton and C is its center trace. This is Euler's backward gate notation: start at characteristic −t, with time running to t+1. All calculations are in F₂. For k≥0 and t≥2k+1, vary the coordinates
```
c₁,c₃,…,c_(2k−1),c_(2k)
```
(the list is just c₀ if k=0), freezing all other committed centers and the initial right tape. Use triangular characteristic inversion to change the corresponding pivots. Write α_k(t) for the XOR of D_t on this cube. Then
```
α_k(t) = [v^(k+1)] W(v)^(t+2),
W(v)=1+v+v²+v⁴+v⁸+⋯,     W²+W=v.
```
The result also permits t=2k if the initial center bit c_(2k)=C₀ is itself allowed to vary. The fixed-right statement above avoids that convention.

For example α₀=t mod 2. The coefficient α₁ is 1 at t=0,3 mod 4, and α₂ is 1 exactly at t=1 mod 4. They agree with the quadratic and cubic phases previously found. In the **initial-pivot** coordinates instead of committed-center coordinates, on the corresponding variables of offsets 1,3,…,2k−1,2k, the coefficient is simply binom(t+2,k+1) mod 2. Changing to committed reads really changes the higher-order phase.

## 2. Derivative masks and the Artin–Schreier substitution

The characteristic recurrence is
```
U_(s+1)^j = U_s^j XOR (U_s^(j+1) OR U_s^(j+2)).
```
Each U_s^j is permutive in c_j and independent of all younger c_i (i<j); for s before or after the committed time, one obtains it by XORing the intervening OR terms from c_j at n=t−j. So if a parity expression on column j has time mask P(z)=Σ_s a_s z^s, its derivative in c_(j+1) is, up to a constant, another parity expression now on column j+2, with mask
```
I_n P(z) = (P(z)+P(1) z^n)/(1+z),     n=t−j.
```
Indeed differentiating the OR at time r gives 1+U_r^(j+2). For fixed r, the interval from s to n contains r when s>r XOR r<n; summing the indicators with weights a_s gives precisely the polynomial division mask. This argument includes the cases s=n and r=n without adding an end term. A derivative in the leftmost c_j instead reads off P(1).

Start with P₀(z)=1+z+⋯+z^(t+1). Successively apply I_t,I_(t−2),… to form P_k on column 2k. At that point α_k=P_k(1). Put u=1+z and F_j(u)=P_j(1+u). The recurrence is
```
F_j(u)=α_j(1+u)^(t−2j)+u F_(j+1)(u).
```
Unrolling modulo any specified degree, set v=u/(1+u)^2 and A(v)=Σ_j α_j v^j. We get
```
F₀(u)=(1+u)^t A(v),    uF₀(u)=1+(1+u)^(t+2).
```
One may formally continue the recursion with power series after the physical range j≤t/2; its first k coefficients there are unaffected. Now W=(1+u)^−1 obeys W²+W=v and W(0)=1, so vA(v)=1+W^(t+2), proving the formula. With initial-pivot anchoring all n=0, I₀ is ordinary tail summation; k iterations and evaluation at 1 give Σ_(s=0)^(t+1) binom(s,k)=binom(t+2,k+1). This also checks the convention for the two coordinate systems.

## 3. The phases really attain every dyadic order

Put n=k+1 and 2^r≤n<2^(r+1). Frobenius gives W(v)^(2^(r+1))≡1 mod v^(n+1), and hence a period dividing 2^(r+1). Translating t by half that period changes the coefficient by [v^(n−2^r)]W^(t+2), since the only new term through degree n in W^(2^r) is v^(2^r). That coefficient is not identically zero as the exponent varies: (W−1)^(n−2^r) starts with v^(n−2^r) and is a binary linear combination of powers of W. Therefore the half period fails. Since the period divides a power of two, the stated period is minimal. We use only large t in each phase, so no small-t convention affects minimality.

For instance take k+1=2^r and t+2≡2^r mod 2^(r+1), with t≥2k+1. Then α_k=1. On every such 2^r-coordinate slice all other centers are fixed, yet the gate has a top-degree term of degree 2^r. A deterministic bit-query tree of depth d has Boolean degree at most d by expanding over the root query, so at least 2^r queries are required in the worst case on that slice. This is an unbounded nonlinear readout obstruction, not merely sensitivity to a remote bit.

**Hard-cap boundary.** For caps (1,2), eligibility at a long single-1 run freezes C_t,C_(t−1),C_(t−2) to 1,0,1 away from initialization. For k≥2 the coefficient remains forced with C_t and C_(t−2) fixed, but its mixed cube still includes the frozen C_(t−1). Consequently at least one of the two C_(t−1) slices has nonzero older interaction; the theorem does not choose the admissible slice and does not infer its frequency. That precisely separates the all-phase result from the [state-conditioned editing frontier](kaczynski_rule30_state_conditioned_gate_frequency_frontier_20261211.md).

The [two-rail clock](rule30_intrinsic_odd_tournament_tower_eight_tiles_20261211.md) prompted moving intrinsic read addresses with the center instead of treating a fixed column as that center. The [dyadic frontier phases](kaczynski_rule30_frontier_exact_dyadic_onset_through_32_20261211.md) motivate distinguishing the period of a projected derivative from the period of an internal frontier. The [characteristic transcript](shannon_rule30_characteristic_transversals_20261211.md) supplies the triangular coordinate change. The Artin–Schreier series here is a coefficient-generating identity over F₂, not an identification of the whole automaton with a linear feedback register.

## Exact replay

An independent forward simulation with triangular inversion tests 441 mixed cubes (6,606 center reconstructions) through t=13. The separate generating-function replay checks exact phase periods through order 129.
~~~js
const ok=(x,...z)=>{if(!x)throw Error(JSON.stringify(z));};
function mul(a,b,n){
 let s=0n;for(let j=0;j<=n;j++)if((b>>BigInt(j))&1n)s^=a<<BigInt(j);
 return s&((1n<<BigInt(n+1))-1n);
}
function coef(t,k){
 const n=k+1;let a=1n,b=1n;
 for(let z=1;z<=n;z*=2)b|=1n<<BigInt(z);
 for(let q=t+2;q;q>>=1){if(q&1)a=mul(a,b,n);b=mul(b,b,n);}
 return Number((a>>BigInt(n))&1n);
}
function next(w){return w.map((x,i)=>x^((w[i+1]||0)|(w[i+2]||0)));}
function val(w,s,j){for(let q=0;q<s;q++)w=next(w);return w[j];}
function D(t,C,tail){
 const w=Array(2*t+3).fill(0);for(let j=t;j<w.length;j++)w[j]=Number((tail>>BigInt(j-t))&1n);
 ok(w[t]===C[0],"fixed center seed");
 for(let s=1;s<=t;s++){
  const j=t-s;w[j]=0;
  w[j]=C[s]^val(w,s,j);
 }
 let a=0,x=w;
 for(let s=0;s<t+2;s++){a^=1^x[0];x=next(x);}
 return a;
}
let tables=0,calls=0;
for(let t=1;t<=13;t++)for(let k=0;2*k<t;k++)for(let h=0;h<9;h++){
 const seed=BigInt((Math.imul(123457*h+41,149377*t+17)>>>0));
 const C=Array.from({length:t+1},(_,j)=>j?((j*j+3*j*t+h*j+h)>>2)&1:Number(seed&1n));
 const I=Array.from({length:k},(_,j)=>t-(2*j+1)).concat(t-2*k);
 let dd=0;
 for(let w=0;w<2**I.length;w++){
  let c=C.slice();I.forEach((j,i)=>{c[j]^=w>>i&1;});dd^=D(t,c,seed);calls++;
 }
 ok(dd===coef(t,k),"mixed",t,k,h);tables++;
}
for(let k=0;k<=128;k++){
 const n=k+1,P=2**(Math.floor(Math.log2(n))+1);
 const a=Array.from({length:P},(_,j)=>coef(j,k));
 ok(a.some((x,j)=>x!==a[(j+P/2)%P]),"minimal phase",k);
 for(let j=0;j<P;j++)ok(a[j]===coef(j+P,k),"phase",k,j);
}
console.log({tables,calls});
~~~
