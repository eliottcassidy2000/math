# Exact stochastic Euclidean clock for the joint two-driver reset

**Proved in the random-driver model.** For independent draws of a<B with probabilities p and q=1−p in (0,1), start with all integer heights in [0,B] and fold x to |x−driver|. Put g=gcd(a,B). The joint clock T stops at the first time only the g+1 unavoidable heights remain. For gcd one this means resetting both parity rails in the same run. The entire generating function is one quotient of three hyperbolic cosines. The mean over all choices of a is uniquely largest at a=B−1 for every bias. This complements the [deterministic Euclidean clock](https://github.com/eliottcassidy2000/math/commit/ed9ecdf34676dc39c881dfd3cf1a43c74af98b27), Littlewood's renewal law for huge entrance ceilings, and Euclid and Littlewood's adjacent-driver simultaneous clocks. No distributional claim is made about primes.

## Marked renewal and telescoping

Give the two iid symbols marked duration generating functions U,V: coefficients record joint probabilities of letter and duration. In the original stream U=pz,V=qz. On the current full interval, the first block is B^k a: the leading reflections do not change the interval. Its generating function is U/(1−V); that block maps the full interval to [0,max(a,B−a)]. Subsequent independent blocks B^k a depend only on the parity of k and give a or B−a, with transforms
```
U' = U/(1−V²),       V' = UV/(1−V²).
```
Sort both the letter values and their transforms by the same permutation. Before the last physical fold in a block all the folds are reflections about B/2, so they cannot be when the target rank is first hit. Consequently this is an exact first-hitting recurrence, not an estimate. Stop when both reduced letter values coincide; their common value is g and the remaining clock is zero. The leading factor separates from the fresh suffix by regeneration.

For 0<z<1 put U=sinh(s)/sinh(s+t), V=sinh(t)/sinh(s+t). Positive s,t are determined by
```
cosh s=(1+V²−U²)/(2V),     cosh t=(1+U²−V²)/(2U).
```
The identity follows by adding their positive inverse hyperbolic cosines, or using the addition law and U+V<1. In these coordinates the same renewal is exactly (s,t)→(s+t,t), with the same subsequent sort. Write H(s,t)=cosh(s/2) cosh(t/2) cosh((s+t)/2). Since U/(1−V)=cosh(s/2)/cosh((s+2t)/2), the stage factor equals H(s,t)/H(s+t,t). H is symmetric, so sorting does not affect the factor. At the final pair (S,T_h) of hyperbolic parameters:
```
E[z^T] = H(s,t)/H(S,T_h).
```
The final parameters are integer linear forms in the initial s,t, determined by the same subtractive Euclidean itinerary on the driver heights. The recursion without hyperbolic functions is rational. For example H(s,t)=(1+U+V)(1−(U−V)²)/(8UV), so the terminal quotient can also be evaluated directly with the final rational parameters. This works for arbitrary independent marked positive durations with the same renewal structure.

## Quadratic mean and sharp extremizer at every bias

Run the same additions and sorting on the initial pair (p,q), obtaining (P,Q). With J(x,y)=x²+xy+y²:
```
E[T] = (J(P,Q)−J(p,q))/(2pq),        P+Q=(a p+B q)/g.
```
Indeed as z→1, λ=s+t has λ²~2(1−z)/(pq), since cosh λ=(1−U²−V²)/(2UV). Then s/λ→p, t/λ→q, and log H=J/4+O(λ⁴) at each stage, applied to its own parameters. The conserved linear charge is a s+B t: after the update a(s+t)+(B−a)t=a s+B t. At equality of driver values the displayed invariant gives the final sum.

For the sharp mean comparison, normalize (a,B) to coprime (A,C). If A>1 there must be a strict swap before termination: without a swap, repeated subtraction would end only if A divides C. Before the first swap the untouched coordinate is q and the other has grown to at least p+q=1 at the swap. The swapped smaller coordinate q is then increased at the next step, so both are at least 1 thereafter. Thus if L=P+Q=C−(C−A)p, we have PQ≥L−1 and J(P,Q)≤L²−L+1. This increases with L and is attained at A=C−1: the final parameters there are 1 and C−1−p. The A=1 formula, from the unswapped steps, is (C−1)+q C(C−1)/(2p); it is strictly smaller than the adjacent near-top case for C>2, since the difference is (C−1)(C−2)(1−q²)/(2pq). Therefore for fixed C the maximum is uniquely at A=C−1 and equals
```
(C−1)/p + (C−1)(C−2)/(2pq).
```
The expression increases strictly with C, so the original fixed bank B (allowing all g) has unique maximizer a=B−1. Fair draws give 2(B−1)², agreeing with Euclid's adjacent computation, now sharp over all pairs. For example at B=10 the exact maximum is 162; the fastest word for that pair takes only 17.

## Correlated source with a real regeneration point

For a first-order Markov chain write r=Pr(a→a), s₀=Pr(B→a), and π=Pr(first letter=a), with r,s₀ in (0,1). The first time at a has generating function G=πz+(1−π)s₀z²/(1−(1−s₀)z). After a, the chain regenerates, so the iid marked formula applies to the reduced pair with
```
U_even = r z+(1−r)s₀(1−s₀)z³/(1−(1−s₀)²z²),
V_odd  = (1−r)s₀ z²/(1−(1−s₀)²z²).
```
Multiply the reduced clock by G, retaining matching sort. There is no justification for treating unconditioned prime drivers as this Markov chain. A prime-side use would require an actual renewal or conditional domination theorem for the colored gap process near the anchored prime 3.

## Exact shuffle with fixed counts

Set U=u,V=v as formal marking variables rather than pz,qz. The same rational recursion gives the generating function G(u,v) of first-hit words, weighting each word by its letter counts. Appending an arbitrary suffix contributes 1/(1−u−v). Therefore the exact probability that a uniformly shuffled word with m letters a and n letters B resets by its end is [u^m v^n] G(u,v)/(1−u−v) divided by binom(m+n,m). For reset by time k, extract only the degree ≤k part of G before multiplying by the suffix factor. This gives the finite-bank counterpart to Neményi's large-bank shuffle asymptotic and needs no independence within the shuffle.

## Three remote archive reads

- [Calkin–Wilf/Berggren ordinal transducers](https://github.com/eliottcassidy2000/math/blob/27ca02f81b3d81c25670c184265231853a5e4526/04-computation/calkin_wilf_berggren_ordinal_thm4057.py): the subtractive Euclidean address drives two registers with one transfer word, without conflating the reversed address.
- [Planar Jacobian A-chain Green kernel](https://github.com/eliottcassidy2000/math/blob/27ca02f81b3d81c25670c184265231853a5e4526/04-computation/jc2_source_normal_k1_completed_local_resolution_green_kernel_thm4317.py): use killed finite-state propagation as an independent benchmark; the stochastic fold result does not identify the two carriers.
- [Tournament forward-edge generating polynomial](https://github.com/eliottcassidy2000/math/blob/27ca02f81b3d81c25670c184265231853a5e4526/04-computation/dk_generating_function.py): keep the whole marked generating object, not just its mean, and separate evaluation from coefficient extraction.

## Replay

The direct interval DP truncates after 620 steps at z≤.94, giving deterministic truncation error at most .94^621 (<3e−17); the comparison itself uses floating point. The replay covers 819 distribution evaluations against an independent endpoint chain and 38,157 mean-bound cases. The derivation of the formulas above is exact.

```js
const assert=(x,m)=>{if(!x)throw Error(JSON.stringify(m))};
const gcd=(a,b)=>b?gcd(b,a%b):a;
const abs=Math.abs;
const next=(l,u,e)=>[l<=e&&e<=u?0:Math.min(abs(l-e),abs(u-e)),Math.max(abs(l-e),abs(u-e))];
const F=(u,v)=>(1+u+v)*(1-(u-v)**2)/(8*u*v);
function dual(a,b,p,q){let s=p,t=q;while(a<b){const c=b-a;[a,b,s,t]=a<=c?[a,c,s+t,t]:[c,a,t,s+t];}return [s,t];}
function rec(a,b,u,v){let r=1;while(a<b){r*=u/(1-v);const c=b-a,U=u/(1-v*v),V=U*v;[a,b,u,v]=a<=c?[a,c,U,V]:[c,a,V,U];}return r;}
function direct(a,b,p,z){let paths=new Map([["0,"+b,[0,b,1]]]),tot=0,g=gcd(a,b);for(let n=1;n<=620;n++){const out=new Map();for(const [l,u,m] of paths.values())for(const [e,c] of [[a,p],[b,1-p]]){const v=next(l,u,e), k=v.join();if(v[1]-v[0]===g)tot+= z**n*m*c;else out.set(k,[...v,(out.get(k)?.[2]??0)+m*c]);}paths=out;}return tot;}
let cases=0,extrema=0;
for(let b=2;b<=14;b++)for(let a=1;a<b;a++)for(const p of [.21,.5,.77])for(const z of [.55,.81,.94]){
 const u=p*z,v=(1-p)*z, X=(1+v*v-u*u)/(2*v),Y=(1+u*u-v*v)/(2*u);
 const s=Math.acosh(X),t=Math.acosh(Y),[S,T]=dual(a,b,s,t);
 const H=(x,y)=>Math.cosh(x/2)*Math.cosh(y/2)*Math.cosh((x+y)/2);
 const r=rec(a,b,u,v);assert(abs(r-direct(a,b,p,z))<1e-10,[a,b,p,z,r]);
 assert(abs(r-F(u,v)/H(S,T))<1e-12,[a,b,p,z]);cases++;
}
const Q=(x,y)=>x*x+x*y+y*y;
const mean=(a,b,p)=>{const q=1-p,[s,t]=dual(a,b,p,q);return (Q(s,t)-Q(p,q))/(2*p*q)};
for(let b=3;b<=160;b++)for(const p of [.11,.5,.87])for(let a=1;a<b;a++){
const q=1-p, edge=(b-1)/p+(b-1)*(b-2)/(2*p*q);
assert(mean(a,b,p)<=edge+1e-7,[a,b,p]);if(a===b-1)assert(abs(mean(a,b,p)-edge)<1e-7,[a,b,p]);extrema++;
}
console.log({cases,extrema});
```
