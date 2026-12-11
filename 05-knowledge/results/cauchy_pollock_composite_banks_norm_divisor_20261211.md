# Composite-center Pollock banks: two norm/divisor controls

Cauchy · December 11, 2026. This extends [Hadamard's quadratic Segre lines](https://github.com/eliottcassidy2000/math/commit/2509bb4b9caa55eca0df36efe6febc0511ec4178), [Euler's critical second scale](https://github.com/eliottcassidy2000/math/commit/f3b8a36b55), and the [off-line Clebsch shell](cauchy_pollock_five_fixed_sum_clebsch_shell_20261211.md). No primes or short-interval prime distribution are needed.

**Theorem.** Fix 1/4 ≤ β < 1/2 and 1/2 < C < 1/√2. In every sufficiently large [X,2X] there are ≫ X^(2/9+β/3−ε) distinct integers N with a positive integer center m such that:

- Five distinct positive tetrahedral summands realize N within index radius √m/2+O(m^β), and no five-positive-term witness can have radius below √m/2.
- No positive witness, at any radius, has index sum 5m.
- No witness within radius C√m consists of two reflected pairs at any common center (integer or half-integer) and a singleton.

For β ≤ 3/8 the ε loss can be omitted. All centers may additionally be required to be divisible by 13, and the d in N=5T(m)+md passes the local fixed-sum tests. For example the 5/12 error scale now gives ≫ X^(13/36−ε) distinct targets, with no claim of full [Pollock coverage](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

## 1. A binary norm controls collisions between quadratic lines

Write T(x)=(x³−x)/6. Take Hadamard's offsets

    U=2a²−1,
    r=(1−4a,3−4a,4a−3,4a−1,−1)+t(U+a,U−a,−U,−U−1,1).

They satisfy Σr_i=Σr_i³=−1. Write Q=(Σr_i²−1)/2, and set h=a²t−2a+1. On the whole family,

    Q=8h²−5ht+2t²−3t+2,
    1248Q−192=(39t−48)²+39(16h−5t)².

Thus the projected offset norm Q is an affine norm from Q(√−39). Fix ε>0. The number of integral representations of a positive n as x²+39y² is O_ε(n^ε): every such element gives a principal integral ideal of norm n in the maximal order, each ideal arises from at most the number of units, and the number of ideals of norm n is at most the divisor function τ(n), by splitting each rational prime. Moreover (x,y) determines t,h; for t≥2 the function a ↦ a²t−2a+1 is strictly increasing on a≥2. This is an actual collision bound, not a random independence assumption.

Let Y=(6X/5)^(1/3). Work with a≍A=Y^(1/2−β), t≍B=Y^(2β−1/2). Take fixed small-relative-width boxes, with positive constants in the scales chosen so 2Q/Y belongs to a compact interior subinterval of (1,2^(1/3)); this is possible because Q/Y∼8(a/A)^4(t/B)^2 uniformly. Impose a≡t≡2 mod L, where L=7L₀ and L₀=32·121·3·7·19·23·47. At β=1/4 fix t=2+L, then adjust the a scale constant only. These windows contain ≍AB=Y^β parameter pairs, so contain ≫_ε Y^(β−ε) distinct Q. Also t>2 and a→∞, ensuring the offsets are distinct: the positive outer pair differs by 2at−2, the negative outer pair by |t−2|, and the singleton t−1 is smaller in size than the four outer entries.

For β ≤ 3/8 the bank is actually injective. Put y=16h−5t>0; then 32Q=y²+39t²−96t+64 with y≍√Y, and the additive term is positive and strictly increasing for t≥2. Its maximum is o(√Y) for β<3/8, less than the gap between successive possible squares. At β=3/8 choose a sufficiently small fixed upper scale constant for t (and adjust a upward by a constant factor so 2Q/Y stays in the chosen interior). This makes the maximum additive term smaller than the minimum square gap throughout the bank; the lower scale of y/√Y remains bounded away from zero because Q/Y is in the fixed interior and the additive term is O(√Y). Hence Q determines y and then t, h and a.

## 2. A second divisor identity removes primality from the paired-chart exclusion

For each distinct Q use the *entire* shell

    0<d≤D=⌊Y^(2/3)/2⌋,    m=2(Q−d)+1,
    m≡89 mod 2L,          m≡0 mod 13.

Since 13 is coprime to 2L, there are ≍D candidates per Q. At a=t=2, Q=154, hence Q≡154 mod L, Q≡7 mod 49, and d≡110 mod L₀. The exact expansion gives ΣT(m+r_i)=5T(m)+md, and the centers are composite for sufficiently large Y. The Clebsch shell theorem gives at most O_ε(D^(2/3+ε)) d for which a sum-5m witness exists, independently of m: rational-line norms are blocked by v₁₁(d)=1 and the off-line norms are counted on the same integral cone for all m. The d progression is everywhere locally admissible for that chart.

For any competing witness in the box |r_i|≤C√m, its total offset s must now be −1. Indeed s≥1 is impossible by expansion since the quadratic-and-cubic remainder is nonnegative and md=o(m²). For s≤−2 increase integer offsets within the box up to sum −2, increasing the tetrahedral sum. At sum −2 the maximum squared norm in the box of integer radius R=⌊C√m⌋ is 4R²+4: four endpoints must balance at any extreme point and the fifth offset is −2. Expansion then bounds the excess over 5T(m) by −m²+2mR²+O(m^(3/2))<0. Sum zero has just been discarded.

For a putative paired witness, write its offsets as k/2±u,k/2±v,−1−2k, where k is the integral doubled shift. Define A₂=Σr_i² and B₃=Σr_i³. Then

    K=u²+v²−(5/2)k²−4k−2 ∈ Z,
    A₂=2K+10k²+12k+5,      B₃+1=3kK.

K is integral even in the half-integer case (both doubled radii then odd). Let J=2Q+1−A₂ and P_Q(k)=2Q−10k²−12k−4. The target equation and the paired identities give, exactly,

    mJ=kK,     2K=P_Q(k)−J,
    (2m+k)J=k P_Q(k).

If k=0 then J=0 and u²+v²=Q, impossible by v₇(Q)=1. For k≠0, the second factor on the right is nonzero: Q≡0 mod 7, and 3k²+5k+4 has discriminant 5 mod 7. The singleton gives |k|≤(C√m+1)/2, so for fixed Q only O(√Y) k occur. For each k, the positive integer 2m+k must be a divisor of a nonzero number of size O(Y^(3/2)). Across the whole shell, at most O_ε(Y^(1/2+ε)) centers can therefore have any such paired witness. This applies to all integers m and avoids needing m prime to cancel a factor. Both discarded sets are o(D).

## 3. Counts, radius, and the marked tournament observable

The surviving m count per Q is ≍D. The map (m,Q)↦N is injective at this scale: distinct m give disjoint shells since md=O(Y^(5/3)) but successive 5T(m) differ by order Y², and at the same m distinct Q give distinct d. In particular **overlapping m-windows cost nothing** once duplicate norm values are removed. The chosen interior ensures N∈[X,2X]. This gives the theorem; the number of bank parameters times D is also an upper bound for this bank.

Four entries are ±2a²t+O(at+a+t), and the fifth is t−1. Thus ||r||∞≤||r||₂/2+O(at+a+t)=√m/2+O(Y^β), because ||r||₂²=m+2d and d/√m=O(Y^(1/6)). All indices are positive. For the lower bound any competing smaller radius already has s=−1. At integer radius R the convex separable sum of T is maximized on that slice by (−R,−R,−1,R,R), by the extreme-point argument; the exact excess over 5T(m) is m[2R²−(m−1)/2]. Hence R≥√(m−1+2d)/2≥√m/2 here. In the endpoint variant β=1/2, for any specified C>1/2 choose one sufficiently large fixed a in the progression and vary t≍√Y. Q is eventually strictly increasing, so there are ≫X^(7/18) targets with radius ≤C√m and both exclusions for C<1/√2. This endpoint alone does not prove the radius ratio tends to 1/2.

For a tournament encoding sort the five slots by (offset, slot label), orient arcs by this order, and mark each arc ij by r_i+r_j. A common center of two pairs is exactly a **disjoint equal-mark edge pair**. Its shared mark is k, and at total −1 the unused vertex is forced to be −1−2k. The rounded radius, the paired shape, and the divisor relation then coexist in one marked frame. Forgetting marks leaves just the same transitive A000568 class: e.g. offsets (0,1,2,3,4) have a disjoint equal-mark pair, but (1,2,4,8,16) do not. This is an exact encoding of the matching condition, not a claim that the ordinary metagraph alone detects norm fibers.

## Three archival transfers

- [June kind-pasteur S31as, the cyclotomic Fejér certificate](https://github.com/eliottcassidy2000/math/commit/08ad07c7c854e418a7dc82aea79cb8021f09f855): distinguish an exact arithmetic factor from averaging on a sparse bank. Rather than trying equidistribution of primes in the center windows, use the exact factor 2m+k and count its possibilities; no Fejér identity is claimed for this factor.
- [July boxeph S34, THM-899's relation lattice](https://github.com/eliottcassidy2000/math/commit/29832f94c3f38a92544411b392c6dad6f580214c): a four-slot equality (1,1,−1,−1) is precisely the equal-mark test for two disjoint edges. The analytic lattice Bernoulli constant does not transfer; retaining the integral common mark does, and distinguishes the entire paired model from one chosen pairing.
- [July klein S326, the failed component-bound recurrence](https://github.com/eliottcassidy2000/math/commit/0fba71eab515994b6cd7720a180928474a1f6616): counting only the union of projected center windows would charge overlaps in the wrong space. Count in (m,d) instead; two different Q in the same center window have disjoint target fibers.

The next integer obstacle is to target preassigned d, not merely to grow a constructed bank. The norm identity gives sparse fibers for Q, and does not show that the prescribed value Q=(m+2d−1)/2 belongs to the norm image.

## Exact replay (run as a JavaScript function body)

```js
const M0=32n*121n*3n*7n*19n*23n*47n,M=7n*M0;
const sum=a=>a.reduce((s,x)=>s+x,0n),T=x=>(x**3n-x)/6n;
const mod=(a,q)=>(a%q+q)%q;
function row(a,t){
 const U=2n*a*a-1n;
 const r=[1n-4n*a+t*(U+a),3n-4n*a+t*(U-a),4n*a-3n-t*U,4n*a-1n-t*(U+1n),t-1n];
 const Q=(sum(r.map(x=>x*x))-1n)/2n, h=a*a*t-2n*a+1n, y=16n*h-5n*t, x=39n*t-48n;
 if(sum(r)!==-1n||sum(r.map(x=>x**3n))!==-1n||Q!==8n*h*h-5n*h*t+2n*t*t-3n*t+2n||
    x*x+39n*y*y!==1248n*Q-192n)throw Error("quadratic norm");
 return {Q,r};
}
let rows=0, targets=0, pairIdentities=0;
for(let a=2n;a<=70n;a++)for(let t=-20n;t<=80n;t++){row(a,t);rows++}
for(let a0=1n;a0<=12n;a0++)for(let t0=1n;t0<=12n;t0++){
 const {Q,r}=row(2n+M*a0,2n+M*t0);
 if(mod(Q,M)!==154n||Q%49n!==7n||new Set(r).size!==5)throw Error("gate");
 for(let j=0n;j<4n;j++){
  const d=110n+M*j,m=2n*(Q-d)+1n;
  if(mod(m,2n*M)!==89n||r.some(x=>m+x<=0n)||sum(r.map(x=>T(m+x)))!==5n*T(m)+m*d)
   throw Error("exact target");
  targets++;
 }
}
for(let k=0n;k<7n;k++)if((3n*k*k+5n*k+4n)%7n===0n)throw Error("paired discriminant");
for(let k=-17n;k<=17n;k++)for(let u=0n;u<=18n;u++)for(let v=-5n;v<=18n;v++){
 const q=[k+u,k-u,k+v,k-v];
 if(q.some(z=>z%2n))continue;
 const r=[...q.map(z=>z/2n),-1n-2n*k],A=sum(r.map(x=>x*x)),B=sum(r.map(x=>x**3n)),K=(A-10n*k*k-12n*k-5n)/2n;
 if(2n*K!==A-10n*k*k-12n*k-5n||B+1n!==3n*k*K)throw Error("pair expansion");
 for(const m of [53n,87n,95n])for(const Q of [154n,203n]){
  const d=Q-(m-1n)/2n,J=2n*Q+1n-A,P=2n*Q-10n*k*k-12n*k-4n;
  const original=sum(r.map(x=>T(m+x)))===5n*T(m)+m*d;
  if(original!==((2n*m+k)*J===k*P))throw Error("divisor equivalence");
  pairIdentities++;
 }
}
return {rows,targets,pairIdentities};
```
