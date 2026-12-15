# The fixed-axis Bézout repair and its derivative fit the original Roth intersection

[Nemenyi’s prime-independent recipe](https://github.com/eliottcassidy2000/absolute-shtuka/blob/97d3a7736da138f24e136d40dffc21aafc5c37b7/sources/project11-roth-prime-independent-fixed-axis-carry-repair.md) initially used separately admitted ratios. His [sharp quadratic case](https://github.com/eliottcassidy2000/absolute-shtuka/blob/aa8a5d69d81c69d59044eecbd0651a7cf46ed3bd/sources/project11-roth-fixed-axis-quadratic-exact-multiplier-support.md) confirms the value of homogenizing only once. Here we apply the [paid outer window](https://github.com/eliottcassidy2000/math/blob/0eb2d71893d057221dd61718134a47b6a6ca05d1/research/roth_terminal_unit_uniform_payload_mixed_jet_packet_20261215.md) to the general fixed recipe in the released positive-input branch n≥2,d≥3. Both the combination and its first compensated slope derivative fit without changing the axes, graph, candidate point, eligible selected prime or original caps.

## One common charge
Use f(t)=F(t,1), D=t∂ₜ, H_p=(f(t^p)−f(t)^p)/p mod p, and the recipe J_p=H_p+Σ_(j=1)^d (f A_j)^p D^j H_p. Set M=max deg(f A_j)≤d²+2d; homogenize once to B_j(X,Y)=Y^M(f A_j)(X/Y), and B₀=Y^M. Use H_X=X₀^P,H_Y=Y₀^P for P=p^(n−1), W for the powered first carry in the sign of H_p, and the source unit P0. On the graph B_j(H_X,H_Y) is the coefficient of the homogenized recipe after the common Frobenius powering. The auxiliary payload B_j(H_X,H_Y)W has ordinary normalized weight ≤M+d.

The B_j factors have no positive coefficients through effective order d+1 under the compensated X-flow: the powered head first changes at order p. Thus the relevant coefficients of P0 B_j(H_X,H_Y)W give P0 times B_j times the named carry jets. Euler order j is a fixed integer combination of diagonal Hasse orders ≤j (coefficients l! times Stirling numbers). Apply it to each factor in the sum. The next derivative uses order j+1 on W, with B_j fixed in the effective Frobenius-scaled flow. Each of these terms is individually in the same intersection and both weight cuts, so their sum is admitted without adding their degree or weight charges. This is a specific admitted response, not closure under arbitrary jets. On the unit chart the two ratios by P0 give the homogenized J_p and its slope derivative on the common Frobenius scale, up to the same Y-head unit; ordinary slope differentiation also kills the pth-power multipliers. The external arithmetic constant is not made uniform by this assembly.

## Source inequality
Put E=K+e. The lower constructor bound h≥H₀+K+4n in [M75506](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M75506.lean#L122-L125) and the actual equality h=H₀+K₀+4n in [M74725](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M74725.lean#L8-L14) give K≤K₀=(d−1)(n+2)(e+1). Thus E+1≤d(n+2)(e+1)≤2e², and h≥e⁶. The paid ordinary allowance floor(2h/[d(E+1)]) exceeds d²+3d. Tighten only the internal construction to k'=k−(d²+3d)−1 and s'=s/4. The source avoidance integer is chosen from F,d rather than k' ([M10971](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M10971.lean#L25-L44)); k' meets both lower bounds from M75506. Extra ordinary jet weight is at most (d+1)(d−1)/p<1. Discounted jet weight is at most (d+1)d(1+s)λ/p<3λ/4, since s≤1/4 and p>k≥(2d)³. This fits the earlier stage reserve. The second stage pays the payload's at most 2hsλ plus that same toll, within 3hsλ. No axis inversion or extra multiplier room is assumed.

For F=X^d+Y^d choose A₁=1, the others zero and M=d. Indeed DL=d²t^d/f² for L=Df/f; at unit nonroots DJ_p=−d²t^d, and at unit roots DJ_p=d t^d. This particular compound mark therefore has a unit slope at every eligible p>d, without a new excluded prime. For general F, the recipe's extra integral Bézout exclusions have not been incorporated in the selector. Admission is proved even there, but the derivative is certified only when the chosen prime is good for that identity. This does not produce a common cross-prime integral selector lattice.

The [rational-positive-jet versus Fermat-constant distinction](https://github.com/eliottcassidy2000/math/blob/9afc6933e044cb47eb84acd40986f03adb662d3d/research/roth_first_carry_cross_prime_rational_jet_and_fermat_constant.md) suggests keeping the newly admitted derivative as the rational read, not claiming the entire row descends. Replay: 5,508 cap fixtures and 11,800 direct evaluations of the binomial carry via integral ghost division.

```js
let capChecks=0, binomialChecks=0;
for(let n=2n;n<=7n;n++)for(let d=3n;d<=36n;d++)for(let t=0n;t<=8n;t++){
  const e=32n*n*d*d*(t+1n), S=2n*(n-1n),H0=(e+S+4n)**(2n*S+2n),K0=(d-1n)*(n+2n)*(e+1n),h=H0+K0+4n*n,k=6n*h+e+8n*(d+2n);
  for(const K of [1n,K0/2n,K0]){
    const E=K+e, M=d*d+3n*d, L=2n*h/(d*(E+1n)), kp=k+1n;
    if(L<M || k-M-1n<5n*h+e || k-M-1n<(2n*d)**3n)throw Error('outer budget');
    if(4n*(d+1n)*d*(E+1n)>3n*E*kp)throw Error('first-stage jet cap');
    if(M*d*(E+1n)*kp+(d+1n)*d*(E+1n)>3n*h*kp)throw Error('second-stage cap');
    capChecks++;
  }
}
const mod=(a,p)=>(a%p+p)%p;
const pow=(a,k,p)=>{let z=1n; while(k){if(k&1n)z=z*a%p;a=a*a%p;k>>=1n;}return z;};
for(const p of [5n,7n,11n,13n,17n,19n,23n,29n,31n,37n,41n,43n,47n,53n])for(let d=3n;d<p;d++){
 for(let a=1n;a<p;a++){
  let b=1n,H1=0n,H2=0n;
  const A=pow(a,d,p);
  for(let k=1n;k<p;k++){b=b*(p+1n-k)/k; const u=-b/p*pow(A,k,p),dk=d*k;H1+=u*dk;H2+=u*dk*dk;}
  const f=mod(A+1n,p),got=mod(H1+f*H2,p),want=mod(f===0n?d*A:-d*d*A,p);
  if(got!==want||got===0n)throw Error('binomial derivative');
  binomialChecks++;
 }}
console.log({capChecks,binomialChecks});
```
