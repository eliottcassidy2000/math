# Certified first homogeneous finite-bank switch bracket

[Euler's two-lane window](https://github.com/eliottcassidy2000/math/blob/5a81f971e2915e0e4e5a7a1b4ce19ab12c3ada2d/research/euler-gilbreath-two-lane-window-certified.md) and [the coexistence argument](https://github.com/eliottcassidy2000/math/blob/8113eba9d355c8e91f337dd9d0a2173c13ef701a/research/gilbreath-deficit-first-homogeneous-coexistence.md) give an exact uniform bracket
```
                   1.03315 < D_* < 1.034 .
```
Here D_* is the first total deficit at which the homogeneous two-active-lane allocation is globally optimal, in any eligible finite bank. Euler's result also implies that the coexisting competitor at D_* has exactly two active lanes, independent of bank size. The proof uses a short integer-only check, and does not assert uniqueness of all later transitions.

For the lower bound, put R(D)=Δ(.3)+Δ(D−.3)−2Δ(D/2). On [2c,1.03315], both D−.3 and D/2 are at or above the inflection c, and the larger argument has smaller marginal Δ'. Thus R decreases there. At 1.03315 the certificate below gives R>0.000012123, and below 2c the equal split is beaten by a local antisymmetric perturbation. This excludes all earlier total deficits, not only the left endpoint of the bracket.

For the upper bound let D=1.034. Euler's window guarantees two active lanes. On the sorted half x≤D/2 the derivative of the two-lane objective is q(x)−q(D−x), with q=Δ'. For x≥.5166 both arguments are above the certified inflection c∈(.5165,.5166) and q is strictly decreasing there, so this difference is positive away from the midpoint. For x from D−1=.034 to .5166, cover by consecutive intervals of mesh 1/20000. On each interval [l,r], the unimodality of q gives q(x)≥min(q(l),q(r)). Because D−r≥.5174>c, the other term is at most q(D−r). The integer certificate proves every such lower bound exceeds 0.000001677. Thus the homogeneous bank is uniquely optimal at D=1.034. Its strict local stability and compactness, as in the coexistence proof, keep it unique for D in a neighborhood, making the upper bracket strict.

## Integer certificate

The logarithm oracle is the [unit-deficit interval routine](https://github.com/eliottcassidy2000/math/blob/3028d6bae03c8be4a93b6f0e061850788672dfa1/research/gilbreath-unit-deficit-global-exceptional-branch.md), scaled by 10^18, with exact positive fixed-point arithmetic. For u=√(z(2−z)) evaluate q(z)=2(1−z)[artanh(u)/u−1/(1+u²)] on enclosing integer endpoints. The interval for Δ uses Δ=log((1−z)²/[2−(1−z)²])+u log[(1+u)/(1−u)].

```js
const text = console.log;
const S=10n**18n;
function isqrt(n){if(n===0n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){const y=(x+n/x)>>1n;if(y>=x)return x;x=y;}}
function sumlog(n,d){const a=n-d,b=n+d,aa=a*a,bb=b*b;let v=a,w=b,z=0n;for(let k=0;k<20;k++){z+=(2n*S*v)/(BigInt(2*k+1)*w);v*=aa;w*=bb;}return [z,z+21n];}
const L2=sumlog(2n,1n);
function logI(n,d){let e=0n;while(n<d){n*=2n;e--;}while(n>=2n*d){d*=2n;e++;}const [l,h]=sumlog(n,d);return e>=0n?[l+e*L2[0],h+e*L2[1]]:[l+e*L2[1],h+e*L2[0]];}
function u0(z,N){return isqrt((N*N-(N-z)**2n)*S*S/(N*N));}
function qI(z,N){if(z===N)return [0n,0n];const u=u0(z,N),v=u+1n;
  const l=logI(S+u,S-u)[0], h=logI(S+v,S-v)[1];
  const lo=l*S/(2n*v) -(S**3n/(S*S+u*u)+1n);
  const hi=h*S/(2n*u)+1n-S**3n/(S*S+v*v);
  return [2n*(N-z)*lo/N-1n,2n*(N-z)*hi/N+1n];
}
function di(z,N){const u=u0(z,N),v=u+1n,b=N-z;
 const [l,h]=logI(b*b,2n*N*N-b*b);
 return [l+u*logI(S+u,S-u)[0]/S,h+v*logI(S+v,S-v)[1]/S+1n];
}
let mm=S;let old=qI(680n,20000n)[0];
for(let i=680n;i<10332n;i++){const n=qI(i+1n,20000n)[0];const diff=(old<n?old:n)-qI(20680n-i-1n,20000n)[1];if(diff<mm)mm=diff;old=n;}
const gap=di(120000n,400000n)[0]+di(293260n,400000n)[0]-2n*di(206630n,400000n)[1];
if(mm<1677n*S/1000000000n||gap<12123n*S/1000000000n)throw Error([mm,gap]);text([mm.toString(),gap.toString()]);
```

The printed lower integers are 1677098973298 and 12123646464989. As conceptual references, the [marked unit branch](https://github.com/eliottcassidy2000/math/blob/3028d6bae03c8be4a93b6f0e061850788672dfa1/research/gilbreath-unit-deficit-global-exceptional-branch.md) supplies the interval machinery, the [locally strict coexistence point](https://github.com/eliottcassidy2000/math/blob/8113eba9d355c8e91f337dd9d0a2173c13ef701a/research/gilbreath-deficit-first-homogeneous-coexistence.md) separates stability from global choice, and the [finite count switch](https://github.com/eliottcassidy2000/math/blob/213f22bdc2b476c7d3cb868bafa320645752d802/research/gilbreath-deficit-rounding-boundary-dilute-bank.md) distinguishes an adjacent comparison from a continuum proxy. Gaussian crossover coefficient only, not prime data.
