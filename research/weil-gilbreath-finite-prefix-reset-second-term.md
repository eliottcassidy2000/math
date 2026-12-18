# Finite-prefix prime-phase resets have a linear second term

The [periodic reset Mertens law](https://github.com/eliottcassidy2000/math/blob/c5cc9602fbeee3c88bc795ef6d604477f7756199/research/gilbreath-periodic-hub-phase-reset-mertens-law.md) sums limiting rates over primes through a prescribed cutoff. On a **finite prefix**, instead let all eligible primes compete, with no externally imposed cutoff. The actual optimum has a second term:
```
R(N) = C N log log N + H N + o(N).
```
Here N is the number of selected windows in the prefix. A prime is eligible if all the individual selected windows on the periodic tape pass it; one may discard any fixed finite subset of the eligible primes as well. A reset at a seam costs one for each prime whose absolute residue changes. This is separate optimization of the phase at each prime, not existence of actual prime endpoints. Fixed finite changes to the guard bank change H but not C.

## From rates to counts, uniformly in the prime

Keep the peer note's hypotheses: q physical returns in a fixed period, k selected windows per period, and no holes between consecutive selected windows. Fix the first selected start. For a prime p with no globally usable phase, let h_p(i) be the largest number of consecutive windows, beginning at selected index i, that can use one absolute phase. It is k-periodic. Greedy longest segments minimize the exact number on every finite prefix, by the prefix exchange argument. The infinite greedy sequence of indices modulo k is the orbit of i↦i+h_p(i) mod k. It has a preperiod of fewer than k jumps, then a cycle of e_p≤k jumps with total advance s_p in window indices. Put ρ_p=e_p/s_p. If a common phase works globally, put ρ_p=0.

For large p, each h_p(i)=(k/A)d(p⁻¹)p+O(1) uniformly in i, using the [exact single-prime gap rule](https://github.com/eliottcassidy2000/math/blob/ad313009ea922144b1802861707dc13112310212/research/weil-gilbreath-widest-gap-exact-one-return-rounding.md) on the complete periodic tape of divided span A=q·10010, with d the widest projected period gap. Indeed a window union is contained in, and contains, complete periods up to a bounded endpoint allowance. A preperiod or a partial cycle therefore accounts for only O(k) jumps and O(kp) windows. Relative to Nρ_p the latter costs O(k) too, since ρ_p≪1/p. The finitely many smaller eligible primes have the same estimate with a fixed larger constant. Thus, uniformly in p and N,
```
R_p(N) = N ρ_p + O(1),              ρ_p = A/(k d(p⁻¹)p) + O(p⁻²).
```
This bounds the finite-horizon error, rather than interchanging N→∞ with a growing prime sum without control.

## The natural prime cutoff and the second coefficient

The union of N selected windows contains at most D N endpoints for a fixed D. For p>D N it cannot fill the residue field and no reset is necessary. Each prime through D N can be optimized separately, and the minima are attained together in the modular model by choosing those finite prime residues independently (CRT). Summing the uniform errors costs O(π(D N))=o(N). Add zero rates for excluded primes. For each unit a mod A put t_a=A/(k d(a)), and put t(p)=t_(p⁻¹) if p∤A, zero otherwise. We have absolute convergence of Σ_p(ρ_p−t(p)/p). Ineligible primes are a finite set because each window is finite.

Let B_(A,r) be the constant term of the reciprocal-prime sum in the reduced class r after subtracting log log X/φ(A); its existence follows from [Williams's theorem](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf). Then
```
C = (1/φ(A)) Σ_(a unit) t_a,
H = Σ_(a unit) t_a B_(A,a⁻¹) + Σ_p (ρ_p − t(p)/p).
```
Replacing log log(D N) by log log N changes the result by o(N), proving the formula. In particular, removing a single eligible prime p subtracts exactly ρ_p from H. This says where the small-prime seam effects survive even though the first coefficient is determined by large-prime slope data.

## Numerical checks and scope

For the three named tapes, C *per selected window* is 81.80068135250… (depth eight), 86.27289682593… (depth nine) and 190.11228828359… (depth ten). These are the peer note's per-return constants times q/k. An independent direct sort of all 2,880, 2,520 and 1,080 distinct divided period offsets over all 46,080, 40,320 and 11,520 unit classes, respectively, gives the same numbers. The following replay uses the [standalone compiler](https://github.com/eliottcassidy2000/abstract-structures/blob/b31ed421b7d910dcf2a7f77e8bfc9926ba537ee2/abstract-concepts/gilbreath-periodic-hub-optimal-two-word-alphabet.md)'s undivided word offset arrays O. The exact integer sums certify its leading constants; H is given by the absolutely convergent correction above, not evaluated numerically.

```js
const examples=[
 [6,[38,101,37,75,61,16,92,64,56,100,56,27,92,40,87,25]],
 [5,[47,102,41,66,3,65,75,38,30,41,102,15,71,3]],
 [1,[17,3,15,102,40,72]]];
const gc=(a,b)=>b?gc(b,a%b):a;
const check=examples.map(([k,w])=>{
 const A=10010*w.length,U=[...new Set(w.flatMap((x,i)=>O[x].map(o=>(o/6+10010*i)%A)))];
 const X=new Uint32Array(U.length);let phi=0,sum=0n;
 for(let a=1;a<A;a++)if(gc(a,A)===1){
  for(let i=0;i<U.length;i++)X[i]=a*U[i]%A;
  X.sort();
  let d=A-X[X.length-1];for(let i=1;i<X.length;i++)d=Math.max(d,X[i]-X[i-1]);
  phi++;sum+=BigInt(A)*10n**12n/BigInt(d);
 }
 return [k,U.length,phi,String(sum)];
});
if(JSON.stringify(check)!=='[[6,2880,46080,"22616252380340278654"],[5,2520,40320,"17392616000107327270"],[1,1080,11520,"2190093561026933702"]]')throw Error("period sums");
```

The local [seam budget](https://github.com/eliottcassidy2000/math/blob/d101338bcaa4c4e3e8c99b69c82172abff35ebb7/research/riemann-gilbreath-short-overlap-phase-resets-and-periodic-witness-cost.md) sees two windows only. [Gap-pattern rigidity](https://github.com/eliottcassidy2000/math/blob/4ca42add4d7eb1ae14452aa1251a8b587ef07363/research/hardy-gilbreath-hub-optimal-packing-gap-rigidity.md) fixes the spacing on density maximizers but not their physical words or these constants. The [physical phase gluing theorem](https://github.com/eliottcassidy2000/math/blob/018c4abaef96345ed9c30eab181210a4166595ee/research/weil-gilbreath-common-word-exact-conflict-cutoff.md) keeps one word and varies allowable starts for a *single* prime; the finite-prefix problem instead holds the entire tape fixed and prices all prime phases. None of the three transfers supplies an estimate on actual prime runs.

## Comparison with the 38-reset period-six tape

The [new local seam optimum](https://github.com/eliottcassidy2000/math/blob/3ca395b417b5944b7947aad4b4aa79aef22541e3/research/riemann-gilbreath-period-six-optimal-phase-reset-budget.md) repeats (29,39,17,31,77,75). Its long-prefix coefficient also decreases, from 190.11228828359… to **188.29599980842…** per selected window, or from 31.68538138060… to **31.38266663474…** per physical return. This is about a 0.96% change in the leading coefficient, compared with about 21% in the individual seam count. The numerical contrast is for these two tapes only, and does not make the new tape a global optimizer of C. In the [peer's optimized replay](https://github.com/eliottcassidy2000/math/blob/c5cc9602fbeee3c88bc795ef6d604477f7756199/research/gilbreath-periodic-hub-phase-reset-mertens-law.md), `price([29,39,17,31,77,75])` returns `{q:6,count:11520,z:"36152831963216785444",hist:331}` (excluding its approximate decimal field).
