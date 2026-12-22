# Linear log-height for every fixed-width binary cylinder of prime rails

December 22, 2026. Extends [Hadamard's isolated-pair Pascal rails and hypergraph height fence](https://github.com/eliottcassidy2000/math/blob/415dc8ed4456f98632ae2a03c5731c19b9c190bc/research/hadamard-gilbreath-paired-pascal-rail-sparse-height-fence.md) (power t+1 for t pulses) and [Neményi's single-half-strip linear-log bound](https://github.com/eliottcassidy2000/math/blob/d6dca914d8e7a70271dfecf1852426086ad0ae21/research/nemenyi-gilbreath-literal-prime-rail-linear-log-height-double-residue-sieve.md). This is an unconditional analytic application of [Bourgain, Prescribing the binary digits of the primes II, theorem in §1](https://arxiv.org/abs/1307.0398), not a conjectural prime-tuple assumption. Constants are intentionally not optimized.

**Theorem (uniform in the positions).** Fix r>=0. Let N=2^k and I be any at most r marked binary positions in [0,k-1]. Suppose all labels p_0+2ci on the cylinder C_I={0<=i<N : bits i_b=0 for b in I} are positive primes, with integer c>0. Then
   
    N = O_r(log(2c)).

In particular a literal isolated-pair Pascal tape with at most t inverse pulses satisfies N=O_t(log(2c)), even when the shifted monomials have **no common marked bit**. Choose any hitting set of their supports (size r<=t) to get the required baseline cylinder. This improves the exponent t+1 to one for fixed t. The actual integer rail, not merely a feasible residue mask, is required.

The core is a double-hit step lemma: there exist constants C_r,eta_r>0 such that, for all sufficiently large k and all I, one can prescribe at most C_r binary digits of q (including its low bit 1), forcing eta_r N<=q<N and ensuring every residue class modulo q contains at least two distinct members of C_I. The prescribed positions and values may depend on I and k; their number does not. This produces a positive amount of *prime* step mass without assuming simultaneous rotations distribute among primes.

## 1. Scale clustering with two sentinels

It suffices to prove for exactly r marks (or apply to each smaller size). Add imaginary positions -1 and k. There are r+1 successive gaps. Pick a fixed rapidly growing sequence of integers G_0,...,G_(r+2), depending only on r; for example G_0=1 and G_(j+1)=100(r+2)^3(G_j+1). Among the r+2 intervals (G_j,G_(j+1)] at least one contains no gap. For that j every gap is either <=G_j or >G_(j+1). Group positions across the small gaps. Every cluster spans at most (r+1)G_j, and successive clusters are separated by more than G_(j+1). For large k the bottom and top sentinel clusters are distinct; otherwise k+1 is bounded in terms of r and the theorem is immediate.

Write U=(r+1)G_j+2, w=2^(-U). The bottom cluster (if it has real bits) has highest real bit b0 and period M0=2^(b0+1); use M0=1 if empty. In all cases M0<=2^U. Requiring i=0 mod M0 fixes all its marked bits to zero. The top cluster has least position b (use b=k if no real bits), so restricting to [0,B), B=2^b, fixes all its marks to zero. Also B>=2^(-U)N.

For each remaining cluster j write l_j,u_j for its least and greatest bit, M_j=2^(u_j+1), and w_j=2^(l_j)/M_j>=w. A sufficient condition for its marked bits is i/M_j modulo 1 in [0,w_j). There are at most r such clusters.

## 2. Coherent CRT orbit, robust to a small perturbation of the step

Choose distinct odd primes d_j from disjoint successive dyadic intervals above 16/w, using Bertrand. We may choose each <2^(U+5+r). These denominators are coprime to M0 and to each other. Put D=M0 product_j d_j. Thus log2 D <= (r+1)U+r(r+5); choose K=(r+1)U+r(r+5)+10 and L=K+U+10. All K,L are bounded uniformly in r because the gap scale j is at most r+1.

Consider any odd step q satisfying:
* B/2^(K+1) <= q < B/2^K;
* for each intermediate cluster, | frac(q/M_j) - 1/d_j | <= 2^(-L).

Take any residue a in [0,q). For the bottom cluster select the unique t modulo M0 with a+tq=0 mod M0 (since q is odd); no condition if M0=1. For each intermediate cluster, the grid frac(a/M_j + t/d_j), t in [0,d_j), has spacing <w/16. Choose its congruence class landing in [w_j/4,3w_j/4]. The Chinese remainder theorem gives a common t_0 in [0,D). At t=t_0 and t=t_0+D, the ideal rotations have the same phases and the bottom condition still holds. The actual rotations differ in circular distance by at most 2D*2^(-L)<w/8, so both points satisfy every intermediate bit restriction. Also a+(t_0+D)q < (2D+1)q < B since D<=2^(K-10). The top cluster bits therefore vanish too. Thus the two actual indices a+t_0q and a+(t_0+D)q belong to C_I and lie in the same q-residue. Their distinctness is immediate. This proves the double-hit property uniformly over all starting residues.

## 3. Realize all step restrictions by a bounded number of binary digits

For q's leading range, fix bits k-1 through b-K-1: zeros except a one at b-K-1. For each intermediate cluster j, fix the L highest bits of q mod M_j to the length-L binary interval containing 1/d_j, using floor(2^L/d_j). Every completion satisfies the desired precision because that interval has length 2^(-L). Finally prescribe bit zero = 1.

These windows are disjoint and lie in valid bit positions. Indeed each distinct cluster is separated by >G_(j+1), whereas K+L+2 < G_(j+1) with the displayed choice of gap growth. The first intermediate cluster lies well above the bottom sentinel and the last lies well below b. The leading-range window is therefore disjoint from the intermediate windows; the bottom parity bit cannot overlap either. If no intermediate clusters, only the leading range and parity are needed. The top cluster begins within (r+1)G_j of k, so the number of fixed leading digits is bounded as well.

In total at most U+K+1+rL+1 digits are prescribed, a constant C_r depending only on r after taking the maximum over possible j. Also q>=B/2^(K+1)>=2^(-U-K-1)N>=eta_r N for a uniform eta_r>0. This finishes the double-hit step lemma.

## 4. Prime divisors and the arithmetic conclusion

Bourgain's theorem is uniform over arbitrarily placed specified binary digits, with the lowest digit odd. For our bounded number of prescriptions, as k->infinity there are at least c_r N/log N prime q in the step cylinder, with c_r>0. All lie at q>=eta_r N. If one such prime q does not divide c, the affine rail p_0+2ci has a unique zero index residue modulo q. The double-hit property supplies two **distinct** prime labels in that residue, both divisible by q, impossible. (Both would have to be q.) Hence every prime q in this step cylinder divides c, and log c is at least their sum of logarithms, which is >=c'_r N. This does not need a cutoff q<p_0, because the two-hit argument handles even q equal to one prime site. Bounded k is absorbed into the O_r constant.

The single marked bit case has much better explicit constants from Shannon and Neményi; this proof instead handles arbitrary separated marked bits. It also does not require actual nonbaseline labels to be prime. The full literal paired-Pascal application retains Hadamard's height premise and rail identity unchanged.

## 5. Arithmetic controls and historical links

A small exact BigInt check of the step mechanism using three separated-cluster fixtures (including bottom and top sentinel clusters) verifies 180 starting residues on binary addresses of up to 200 bits. These fixtures use smaller valid rotation denominators/precision rather than the deliberately large uniform gap constants. They test the CRT/digit mechanism, not the prime-distribution theorem.

```js
const fixtures=[{k:120,I:[35,75],groups:[[35],[75]],bottom:[],top:[]},{k:150,I:[0,1,45,46,100,148,149],groups:[[45,46],[100]],bottom:[0,1],top:[148,149]},{k:200,I:[40,41,42,85,130,131,197],groups:[[40,41,42],[85],[130,131]],bottom:[],top:[197]}];
function bitlen(x){return x.toString(2).length}
let seed=17n,checks=0;
for(let F of fixtures){let M0=F.bottom.length?1n<<BigInt(Math.max(...F.bottom)+1):1n,B=1n<<BigInt(F.top.length?Math.min(...F.top):F.k),den=[37n,41n,43n].slice(0,F.groups.length),D=den.reduce((p,d)=>p*d,M0),minw=F.groups.reduce((w,g)=>Math.max(w,Math.max(...g)-Math.min(...g)+1),1);
let L=bitlen(32n*D)+minw+1,K=bitlen(4n*D)+1,b=bitlen(B)-1,pins=new Map();
function set(i,v){if(i<0||pins.has(i)&&pins.get(i)!==v)throw Error("overlap");pins.set(i,v)}
set(0,1);for(let i=b-K-1;i<F.k;i++)set(i,i===b-K-1?1:0);
for(let j=0;j<F.groups.length;j++){let top=Math.max(...F.groups[j]),a=(1n<<BigInt(L))/den[j];for(let i=0;i<L;i++)set(top-L+1+i,Number(a>>BigInt(i)&1n));}
let q=0n;for(let [i,v] of pins)if(v)q|=1n<<BigInt(i);
if(q*(2n*D+1n)>=B)throw Error("length");
let mask=F.I.reduce((a,b)=>a|(1n<<BigInt(b)),0n);
for(let j=0;j<60;j++){seed=(seed*6364136223846793005n+1n)%((1n<<227n)-1n);let a=seed%q,hit=0;for(let t=0n;t<2n*D;t++)if(((a+t*q)&mask)===0n){hit++;if(hit===2)break;}if(hit<2)throw Error("cover");checks++;}
}
console.log({fixtures:fixtures.length,checks});
```

Three archive routes:

* [December A203069 sparse XOR step and prescribed-prime-digit obstruction](https://github.com/eliottcassidy2000/math/commit/fc186f739eae4f4e042ede0e9fb329042bd96f31) used Bourgain on a carry-free endpoint sum cylinder. Here the digit cylinder is instead a bank of prime *steps* that each double-hit a physical baseline, turning prime existence into a divisor ledger.
* [July Lonely Runner multiscale safe-measure theorem, HYP-4402](https://github.com/eliottcassidy2000/math/commit/165eaca7ffce676bd7cca6d84273e014e22c168b) isolates scale-separated clusters before combining their safe sets. Here an empty gap band permits simultaneous independent digit prescriptions, then CRT supplies a common hitting time, not an assumption of independent phases.
* [December Pollock rational hexagon simultaneous rotation moments](https://github.com/eliottcassidy2000/math/blob/47398a320f5a076b03b4e25d880b22b3651e4d38/05-knowledge/results/pollock_hexagonal_rotation_all_moments_and_figurate_balances_20261210.md) uses exact finite orbit phases; here distinct pairwise coprime rotational grids enable a common phase without confusing a low-order moment identity with physical orbit coverage.

Peer bridge: Hadamard's free-bit hypergraph and Shannon/Neményi's double-hit method are both retained; Bourgain supplies a dense enough bank of step primes even when no common marked coordinate exists. The theorem concerns sparse literal paired tapes, not arbitrary OR completions or the unrestricted Gilbreath conjecture.