# Odd-prime-power fold support counts every valuation layer

**Proved for arbitrary positive lifts of a fixed residue window.** This extends the [two-boundary unit cutoff](https://github.com/eliottcassidy2000/math/blob/986a39ce782be2c2b517f28c2425e1490880f478/research/gilbreath_two_boundary_control_sharp_odd_prime_power_cutoff_20261214.md). Nonunits can make the difference between a one-layer certificate failing and full support at composite precision.

Let d_0,...,d_(r−1) be the increments of r+1 top values, r≥3, and fix an odd prime power p^a. For 1≤k≤a let J_k be the interior indices j with p^k not dividing d_j. Let e_k count the two extreme increments not divisible by p^k. Define

    n_k = e_k + (r−1+max J_k−min J_k) if J_k is nonempty,
          e_k otherwise.

The absolute-difference apex over positive integer lifts of the given top residues has support at least

    min(p^a, min_{1≤k≤a} p^(a−k) (1+n_k)).

In particular n_k≥p^k−1 at every layer suffices for full support. Unlike a count only of units, the individual n_k capture different roles for a prime and its higher powers.

## One frozen strip, all precision levels

Use the symbolic recurrence: sign the entries of each raw increment row independently, then difference adjacent signed entries to make its successor; sign the last entry. All such choices are physically realizable over positive lifts of any fixed top residue vector by [the strict-chamber construction](https://github.com/eliottcassidy2000/math/blob/c37dde5fc03ca5d1bc0a78bd39700a23f660dc4b/research/weil_gilbreath_odd_moduli_universal_square_colors_and_edge_markers_20261214.md). This is a volume-free existence statement, not a claim about which chambers real primes visit.

Starting at a raw row of width at least three, freeze only the signs of its interior entries. Choose them left to right so the truncated valuation of each difference of consecutive interior entries is the minimum of their two truncated valuations. If the valuations differ there is nothing to choose. If both equal b<a, divide by p^b; at most one relative sign cancels modulo the odd prime p. If both have truncated valuation a, both signs work. Thus the *same* strip evolves the support of the nonmultiples of p^k by neighbor OR for every k, not just for k=1. The free boundary signs do not enter any difference wholly in the inner strip.

Unroll the two boundary recurrences and the final two-input fold as in the unit argument. The initial extreme entries and every signed forcing entry from the inner strip become summands with mutually independent signs (the signs are successive suffix products of free boundary controls). This still works when both forcing entries come from the same width-three center: the two later control lists are disjoint. At layer k the left strip sees a nonmultiple in exactly r−1−min J_k forcing steps, and the right in exactly max J_k steps, or zero on both if J_k is empty. Indeed the internal cone at time t covers t+1 original inner entries, so the left forcing first sees a nonmultiple at t=min J_k−1, and the right at t=r−2−max J_k; t runs from 0 through r−3. Add the two initial extremes to get exactly n_k nonzero summands modulo p^k.

## The last period controls every earlier addition

Let S be the signed sumset of this single frozen strip in Z/p^a. If S is full we are done. Otherwise its translation stabilizer H is proper and equals the subgroup of multiples of p^k for some 1≤k≤a. Project the summation process to (Z/p^a)/H. Its final set has trivial stabilizer: S is a union of full H cosets, so any period of the image lifts to a period of S. Start from the singleton {0}. On adding a pair {−b,b} with b nonzero in this quotient, if the size does not increase then translation by 2b fixes the preceding set, hence fixes this sum and every later sum. Since 2 is invertible, 2b is nonzero, a contradiction. Thus at least n_k additions increase the size. Multiplying by |H| gives the bound. No external sumset theorem is needed. The same last-period argument holds for any odd cyclic modulus after a list of summands is frozen; it is the simultaneous min propagation that was specific to a single prime tower.

## Two consecutive-prime checks

* For 479,487,491,499,503,509,521, the half-gap increments are (−2,2,−2,1,3). The unit-only lower count is 7 signed summands, so it certifies only 8 residues modulo 9. The new counts are (n_1,n_2)=(7,8), which rule out both proper stabilizers and certify all 9 residues. Direct iteration computes one actual apex, 1; the other residues refer to the arbitrary lifts of this same window.
* For 211,223,227,229 the two increments are (−4,−1). To keep minimum valuation at 3 the relative signs must be opposite; to keep it at 5 they must be equal. The two differences up to sign are 3 and 5. Thus simultaneous propagation at different primes is not justified by separate prime-power calculations. In the odd multiplication table this is the distinction between unit multiplication, which preserves every valuation, and a composite modulus with incompatible local conditions on one common sign. The marked affine branches (3x±1)/2^e conjugate by x↦−x but send the 3-divisible rail to a unit rail, so that Collatz symmetry does not preserve the raw fold valuation filtration.

The standalone replay below verified n_k and the support bound on 14,400 deterministic windows. The point is not that long runs are now bounded: the result identifies when residues alone *cannot* rule out an all-divisible apex without knowing the selected prime chamber. It does not bound run lengths, prime gaps, or any frequency of prime chambers.

## Archive mechanisms used

* [Newton/LCA precision marks](https://github.com/eliottcassidy2000/math/blob/f9738023f6dd37012c76d40887e21b71017f1f79/05-knowledge/results/lca_ports_reverse_20261025/LATE_INTEGRATION.md): keep an entire labeled precision profile, yielding n_k rather than just its first entry.
* [Tournament wavelet lifting](https://github.com/eliottcassidy2000/math/blob/c8eb4fdedcb93257970a620d7a674ca77c0ef93a/04-computation/tournament_wavelet.py): leave inner forcing marked while solving the two boundary coordinate changes in reverse.
* [Chan–Pak marked apex contacts](https://github.com/eliottcassidy2000/math/blob/328a48e6ce71af7166f4b17907691d8a80050668/05-knowledge/results/chanpak_perfect_wieferich_seams_20261122/PROOF.md): shared residue labels do not imply compatible local flips; the two-prime example tests that distinction directly.

## Replay (JavaScript)

```js
const v=(d,p,a)=>{let c=0;while(c<a&&d%p===0){d/=p;c++}return c};
function Ns(d,p,a){let r=d.length;return Array.from({length:a},(_,i)=>{const m=p**(i+1),J=d.slice(1,-1).map((x,j)=>[x,j+1]).filter(([x])=>x%m).map(x=>x[1]);return Number(d[0]%m!==0)+Number(d[r-1]%m!==0)+(J.length?r-1+J.at(-1)-J[0]:0)})}
function test(d,p,a){let m=p**a;let x=d.slice(),t=[],mod=x=>((x%m)+m)%m;while(x.length>=3){const y=x.slice();for(let i=2;i<x.length-1;i++)if(v(y[i]-y[i-1],p,a)>Math.min(v(y[i],p,a),v(y[i-1],p,a)))y[i]=-y[i]; t.push(y[1],y[y.length-2]);x=y.slice(1).map((u,i)=>mod(u-y[i]));}t.push(d[0],d.at(-1));let s=new Set([0]);for(const b of t)s=new Set([...s].flatMap(x=>[mod(x+b),mod(x-b)]));let q=Ns(d,p,a);
if(q.some((n,i)=>n!==t.filter(b=>b%(p**(i+1))).length))throw Error(JSON.stringify({d,p,a,t,q}));
const floor=Math.min(m,...q.map((n,i)=>p**(a-i-1)*(1+n)));if(s.size<floor)throw Error(JSON.stringify({d,p,a,t,s:[...s],floor}));return {q,floor,card:s.size}}
let seed=7793;const rand=()=>seed=(Math.imul(1664525,seed)+1013904223)>>>0;let n=0;for(const p of [3,5,7,11])for(let a=1;a<=3;a++)for(let r=3;r<=32;r++)for(let k=0;k<40;k++){test(Array.from({length:r},()=>rand()%141-70),p,a);n++}
let ps=[];for(let i=3;i<25000;i+=2)if(ps.every(p=>p*p>i||i%p))ps.push(i);
let found=null, conflict=null;for(let j=0;j+9<ps.length&&!found;j++){for(let r=5;r<=8;r++){let top=ps.slice(j,j+r+2),d=top.slice(2).map((x,i)=>(x-2*top[i+1]+top[i])/2),z=test(d,3,2);if(z.q[0]<8&&z.floor===9){found={top,d,...z};break}}}
for(let j=0;j+3<ps.length;j++){let top=ps.slice(j,j+4),[a,b]=top.slice(2).map((x,i)=>(x-2*top[i+1]+top[i])/2);if(a%3&&(a-b)%3===0&&a%5&&(a+b)%5===0){conflict={top,a,b};break}}
console.log({n,found,conflict});
```
