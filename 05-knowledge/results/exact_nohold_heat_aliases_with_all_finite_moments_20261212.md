# Exact no-hold heat aliases with any fixed number of matching moments

Neményi [found the sharp mass and filter extrema for exact no-hold aliases](https://github.com/eliottcassidy2000/math/commit/4512f0aacb15230810ccfcf42ce31c8848808614). Heraclitus [matched several moments while making ordinary heat reads exponentially close](https://github.com/eliottcassidy2000/math/commit/b8c3cdbd73bb113556f34fe6cb66d55d4127aca1), and Weil [gave a prime-padding rank criterion](https://github.com/eliottcassidy2000/math/commit/59752c48745b4a0b9e1ea8c8ea44a17beaa35b62). Here the alias remains exact: block count, mass and all fixed-block size powers through any prescribed degree R can agree without making the two reduced signatures equal.

**Theorem.** Fix any odd d with at least two signed doubling orbits on its units. Require both physical signatures to use only visible fixed blocks of reduced conductor d. Let G_R(d) be the least common filter lcm allowing distinct exact no-hold aliases with equal sums of the jth powers of original fixed block sizes for 0≤j≤R. Then, as R→∞,

    log G_R(d) = (1/log 2 + o(1)) log R log log R.

The same leading asymptotic holds if the single shared reduced conductor can vary with R. Invisible fixed blocks are not used or counted in this model. The result is not a claim about the optimum when multiple different reduced conductors can contribute to the moments.

## Construction: match all size tests, not the orbit-sensitive test

Write U=(Z/d)^×/{±1}, H=<2>⊂U, and let m=[U:H]≥2. Fix two distinct H-cosets A and B and a common-filter physical pair whose normalized signed weight difference is a positive constant times v=1_A−1_B. Such a pair exists using just odd unit multipliers: choose one representative multiplier for each class in A and B, use their lcm G_0 as filter, and repeat blocks to give equal weight at every selected phase. We index phases by the multiplier class for convenience: common scaling and inversion merely permute the signed doubling orbits in the actual heat observer.

Take R+1 distinct t_0,…,t_R in the same coset C of H and one t_* in another coset, all positive odd units modulo d. All choices may use one new filter G if G is coprime to d and every t_i G_0 divides G. Scaling every block of the base pair by t gives a difference of reduced weights equal to t times the rotation t v; that rotation depends only on the coset of t. The jth original size moment difference is multiplied by t^j.

Using these R+2 distinct nodes, take nonzero integers c_i proportional to 1/∏_(k≠i)(t_i−t_k). Lagrange interpolation in degree at most R gives Σ_i c_i t_i^j=0 for 0≤j≤R. Use |c_i| copies of the scaled pair at each t_i, swapping the two sides when c_i<0. Every fixed-size power moment through R now agrees. For R≥1, the orbit difference becomes proportional to

    c_* t_* · (t_* v − t_0 v).

The two rotated vectors differ: the stabilizer in U of the **ordered** vector 1_A−1_B is H, even if an element outside H swaps A and B. Thus the resulting reduced signatures are genuinely distinct. Their difference is still constant within each signed doubling orbit and has total zero at d. By the [exact no-hold alias classification](https://github.com/eliottcassidy2000/math/commit/85062ebc581845a72a429ed65feac0c1db2ac945), every translated heat read agrees. Cancelling identical physical blocks on both sides changes neither the proof nor the moments.

For the filter budget take P_s to be the product of the smallest s odd primes not dividing d. Its 2^s divisors are all odd units at d. Some H-coset receives at least 2^s/m of them. Take s=ceil(log_2(m(R+1))) and the R+1 good nodes there. For the single outsider it suffices to choose one of 1 and a fixed odd unit outside H, independent of R. Therefore G can be taken to divide G_0 P_s times a constant depending only on d. The prime number theorem gives log P_s=(1+o(1))s log s. This establishes the claimed upper bound (for a varying-conductor optimum simply use d=17).

## Lower bound: ordinary moments still count physical support

At one reduced conductor d a fixed block must have size db with b|G, since gcd(db,G)=b. There are at most τ(G) distinct physical sizes. If two distinct signatures had different multiplicity at at most R+1 distinct sizes, matching degrees 0,…,R would force the signed multiplicity vector to vanish by the square Vandermonde minor on those sizes. So τ(G)≥R+2, uniformly even when d varies.

For completeness the elementary upper bound log τ(G)≤(log 2+o(1))log G/log log G follows by splitting primes at y=log G/(log log G)^3. At most y small primes contribute O(y log log G) to log τ(G). The sum of the exponents of primes above y is at most log G/log y, and log(e+1)≤e log 2. Inverting gives the matching filter lower bound. This bound concerns the common lcm, not the largest single growing block or the visible mass.

## Sharp physical growing cost rather than sharp lcm

Shannon's [growing sites per replication round](https://github.com/eliottcassidy2000/math/commit/6699c2a7798b53f86db07d5610032984109de820) price the same filter G by S(G)=Σ_(p^e∥G) p^e. This is exact: use each prime-power block species once, and for any other implementation assign each full prime power to a species containing it. Within a species those coprime odd prime powers have product at least their sum, so the total cost is at least S(G).

For the same one-conductor moment problem, the least S(G) is

    (1/(2(log 2)^2) + o(1)) (log R)^2 log log R.

The upper bound uses the same primorial: the sum of the first s primes is asymptotic to (1/2)s² log s, and multiplying by the fixed base bank changes only finitely many species. For the lower bound take an optimizing filter, put B=S(G), and count its k distinct prime factors. The total log-divisor contribution above k log 2 coming from exponents e≥2 is O(B^(1/3) log log B): there are at most B^(1/3) primes p≤B^(1/3); and for p>B^(1/3) with e≥2 each contributes at least B^(2/3) sites, so again there are at most B^(1/3) such primes. Each e≤log B/log 2, hence each contribution is O(log log B). At the upper-bound scale for B this error is o(log R). The Vandermonde bound τ(G)≥R+2 then gives k≥(1−o(1))log R/log 2. Paying at least the sum of the first k primes proves the lower bound. This is a per-round cost law; it does not optimize how fast the growing families replicate.

## Exact replay at conductor 17

The base filter is 225. Signed classes of divisors (1,15,225,9) lie in H={1,2,4,8}, those of (3,5,45,75) in its complement. Each receives weight 225 in multiplier units before scaling, so this is Neményi's minimum-filter pair. The replay uses integer signed multiplicities, checks every moment and checks the exact nonzero orbit difference. It does not approximate any heat kernel. The listed filters are construction bounds, not finite claims of optimal G_R.

```js
const canon=n=>{const r=Number(n%17n);return Math.min(r,17-r)};
const orbitA=new Set([1,2,4,8]);
const base=[1n,15n,225n,9n,3n,5n,45n,75n];
const sign=b=>orbitA.has(canon(b))?1n:-1n;
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true};
function replay(R){
 let primorial=1n,divs=[1n];
 for(let p=3;divs.filter(t=>sign(t)===1n).length<R+1;p+=2)
   if(p!==17&&prime(p)){const q=BigInt(p);primorial*=q;divs=divs.concat(divs.map(t=>q*t))}
 const nodes=divs.filter(t=>sign(t)===1n).slice(0,R+1).concat([3n]).sort((a,b)=>a<b?-1:1);
 const G=225n*primorial, bank=new Map();
 if(G%3n!==0n||G%17n===0n)throw Error("filter");
 let V=1n;
 for(let i=0;i<nodes.length;i++)for(let j=i+1;j<nodes.length;j++)V*=nodes[j]-nodes[i];
 let wrong=0n;
 for(const t of nodes){
   let denom=1n;for(const u of nodes)if(u!==t)denom*=t-u;
   if(V%denom!==0n)throw Error("integrality");
   const c=V/denom;
   if(t===3n)wrong=c;
   for(const b of base){
     const u=t*b;
     if(G%u!==0n)throw Error("physical divisor");
     bank.set(u,(bank.get(u)||0n)+c*sign(b)*(225n/b));
   }
 }
 for(let j=0;j<=R;j++){
   let m=0n;for(const [u,k] of bank)m+=k*(17n*u)**BigInt(j);
   if(m!==0n)throw Error("moment "+j);
 }
 const f=Array(9).fill(0n);
 for(const [u,k] of bank)f[canon(u)]+=17n*u*k;
 // Before the common inversion/rotation by G, the signed orbit values differ.
 const gap=-6n*3825n*wrong;
 if(gap===0n||f.slice(1).some((v,i)=>v!==gap*sign(BigInt(i+1))))throw Error("alias-orbit test");
 return G;
}
console.log(Array.from({length:16},(_,i)=>String(replay(i+1))).join(", "));

```
