# All finite deficit phases: three and four complete the classification

[Euler closed five and six](https://github.com/eliottcassidy2000/math/blob/8cafb07f74966606f6d5b8a8e6a9991372aa7779/research/euler-gilbreath-five-six-exception-free.md), and the [explicit tangent-loss threshold](https://github.com/eliottcassidy2000/math/blob/411b2260abefb2ebc5c0f731f518e6d7048dc706/research/gilbreath-deficit-explicit-exception-free-counts.md) covers seven onward. The final three- and four-lane intervals can be certified by checking the exceptional competitor at **one total** per phase, rather than gridding two variables.

Use s=z* for the tangent deficit, c for the inflection, and Δ for the lane gain. For m=3,4 on (m−1)s≤D≤ms, with at least m available lanes, only the homogeneous m−1 or m allocations optimize. Their unique crossings are certified to lie respectively in
```
(1.87633,1.87634),       (2.69244,2.69245).
```
Consequently for **every** m≥3, the full phase interval [(m−1)s,ms] is an adjacent homogeneous comparison. For 1<D≤2s the [two-lane regime](https://github.com/eliottcassidy2000/math/blob/e5d08f67a73920f0d407077e8c5d3439c4e9a8/research/gilbreath-two-lane-global-regime-through-tangent.md) still allows the unequal branch below the first homogeneous switch. For D≤1, the one-lane optimizer is exact by the argument below from the certified unit inequality. If bank capacity Q is reached before the next interval (D≥Qs), the [continuum envelope](https://github.com/eliottcassidy2000/math/blob/ac68ef157f969a662cbdb0d3f3e2c2f77f0236a6/research/gilbreath-heterogeneous-deficit-full-envelope.md) instead makes the equal Q-lane bank optimal. Thus the exceptional branch is confined to a subinterval of the two-lane phase, and all genuinely higher-lane phases are exact.

## Why one certified total suffices

The active-count cap bounds every optimum by m lanes. For at most m−1 lanes the [lower-count comparison](https://github.com/eliottcassidy2000/math/blob/87e531d1f25114fe3afabce7c1d21748825e41b9/research/euler-gilbreath-m-lane-no-reversal.md) reduces the competition to the equal (m−1)-lane bank whenever feasible. The only remaining candidate is one small lane x≤c plus k=m−1 equal large lanes y=(D−x)/k≥c. Let D₀ be the unique equality of the two homogeneous gains, whose bracket is checked below. For fixed x, the exceptional gain relative to the lower-count bank **increases** with D up to D₀, because q(y)≥q(D/k) in the concave region; that reference and the candidate are feasible there since D₀<k. After D₀ its gain relative to the m-lane bank **decreases**, because x≤c<D₀/m implies y>D/m. The candidate can always be moved from such a later D back to D₀: throughout, (D₀−x)/k≥c follows from the numerical bracket, and all intermediate y stay at most one. So beating the candidate strictly at D₀ for every x>0 suffices.

For 0<x≤.05, q(x)<.235, whereas q((D₀−x)/k)>1/4 by decreasing q on the large branch and the upper endpoint of each bracket. Thus transferring all x into the large lanes increases gain. For .05≤x≤c, compare to the lower-count bank at the upper bracket endpoint, where this relative gap is largest. The interval certificate below bounds every sampled gap by less than −.004, even extending x through .5166>c. The derivative in x has magnitude ≤2, since 0≤q≤2, and the grid spacing is at most .001. It stays strictly negative everywhere. Hence the exceptional lane never wins in either phase. This proof also excludes ties with exceptions.

For clarity on the one-lane phase: take any split (x,D−x) at D≤1. To compare with the unit optimum, hold x fixed at the smaller lane and increase the total to one. The relevant inequality is the average gain of the split relative to concentration. At D between s and one and x≤D/2, the derivative is q(D−x)−q(D). If D−x≥c, it is nonnegative; if D−x<c, convexity lets one first increase the imbalance while keeping both lanes at most c until the larger reaches c (or the smaller is exhausted). This never decreases the split gain. It reduces to the preceding case, with the smaller lane then fixed during the increase in D. The [strict unit inequality](https://github.com/eliottcassidy2000/math/blob/3028d6bae03c8be4a93b6f0e061850788672dfa1/research/gilbreath-unit-deficit-global-exceptional-branch.md) finishes the argument.

## Integer certificate

Use the same isqrt and logI enclosures as in [the first-switch bracket](https://github.com/eliottcassidy2000/math/blob/aabfd62afe98a1e9c994a985cf5cd0122dfacb09/research/gilbreath-first-homogeneous-switch-certified-bracket.md). This self-contained replay prints upper gap bounds in units of 10^(−18). It also certifies the lower bound on each large-lane marginal and both signs bracketing each homogeneous crossing.

```js
const text=console.log;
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
const N=100000n;
for(const [m,lo,hi] of [[3n,187633n,187634n],[4n,269244n,269245n]]){
 const k=m-1n;
 if(m*di(lo,m*N)[1]>=k*di(lo,k*N)[0])throw Error("below");
 if(m*di(hi,m*N)[0]<=k*di(hi,k*N)[1])throw Error("above");
 if(qI(hi,k*N)[0]<=S/4n)throw Error("local");
 const other=k*di(hi,k*N)[0];let worst=-S;
 for(let x=5000n;; x=x+100n<51660n?x+100n:51660n){
   const val=di(x,N)[1]+k*di(hi-x,k*N)[1]-other;
   if(val>worst)worst=val;
   if(x===51660n)break;
 }
 if(worst>=-4n*S/1000n)throw Error(worst.toString());
 text([m.toString(),worst.toString()]);
}
```

The scalar crossing is unique by the monotonicity of Δ(z)/z on its two sides of s. The proof preserves the exact named exceptional lane, as do the [finite endpoint optimization](https://github.com/eliottcassidy2000/math/blob/5d78bb7000428e6f5352ad930ad07968007d1f54/research/euler-gilbreath-exact-all-finite-deficit-banks.md), the [marked lattice comparison](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd), and the [two-lane transversality argument](https://github.com/eliottcassidy2000/math/blob/4ecf5c7f98956aa7914e79f8156341382a7895a3/research/euler-gilbreath-coexistence-transversality.md). Gaussian coefficient only, not prime data.
