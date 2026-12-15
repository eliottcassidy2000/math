# Exact ambiguity of a named Witt ghost under composite returns

Euler's [prime-square obstruction](https://github.com/eliottcassidy2000/math/blob/6b6d8e92fb5e5e546e5c8726e3ccb0bc76a98949/research/witt-all-prime-square-returns-hide-any-squarefree-ghost.md) asks which coordinate a bank of returns actually pins. For *any finite bank*, the answer is an exact lattice, including when the anchors share primes.

Use signed necklace coordinates with cycle basis C_d and ghost G(n)=Σ_(d|n) d a_d. The return F_a acts by F_a C_d=gcd(a,d) C_(d/gcd(a,d)), so its ghosts are G(an). We allow completed signed necklaces; all the kernel moves below have finite support. See [Hesselholt's big-Witt notes](https://math.mit.edu/~larsh/papers/s03/wittsurvey.pdf) for the ghost congruences and the [MC3 signed-return atlas](https://github.com/eliottcassidy2000/math/blob/04523985285c3dc5f4eadba05695633940a05fa3/research/mc3-all-anchors-signed-gluing-by-lcm-projectors.md) for finite pairwise gluing. This is the cycle-semiring thread related to [Bridoux–Crespelle–Phan–Richard](https://arxiv.org/abs/2504.11943), not a claim that a signed move preserves positivity.

## The exact two moduli

Fix a finite bank A and an index s, and suppose at least one integral signed lift exists. If some a in A divides s, G(s) is a report, hence fixed. Otherwise define
```
D_a = {p prime : v_p(a) > v_p(s)}
T   = {p : some D_a = {p}}
m   = ∏_(p in T) p^(v_p(s)+1).
```
The possible values of G(s) form **one entire congruence class modulo m**. If all ghosts of index <s are also fixed to those of one known lift, replace m by **lcm(s,m)**, again with all values in the class attained. The same tighter modulus holds if only the proper divisor ghosts of s are fixed. Thus a jointly deficient anchor can matter to overlap tests, yet contribute *no extra restriction* to this single read. Only single-prime deficits force its residue.

**Necessity.** For p in T, choose a with D_a={p}. Some sp^k is divisible by a. On subtracting any two lifts, G(sp^k)=0, and the ghost congruences down its p-tower force G(s)=0 modulo p^(v_p(s)+1). For integer necklace ghosts, the latter congruences follow directly by summing contributions from d|n with v_p(d)=v_p(n). If proper divisor ghosts agree, Möbius inversion in addition forces the difference at s to be a multiple of s.

**Sharpness.** Choose a hitting set B for the D_a and put q=∏_(p in B) p^v_p(s). Form the signed finite correction
```
K_B(u) = Σ_(J⊆B) (−1)^|J| (∏_(p∈B\J) p) C_(u ∏_(p∈J) p)
```
with u=q for the unmarked case or u=s for the fixed-prefix case. Both choices satisfy u|s and v_p(u)=v_p(s) for p in B. For each a choose p∈B∩D_a. Pair terms J not containing p with J∪{p}. The return F_a sends their basis cycles to the same output length, with the second multiplicity multiplier p times the first, so they cancel. At ghost s only J empty contributes. Its value is q∏_(p∈B)p in the unmarked case and s∏_(p∈B)p in the fixed-prefix case. For the latter, support on multiples of s fixes the entire earlier prefix. Take the gcd over B: each p in T is unavoidable, while for every prime outside T there is a hitting set avoiding it (take the entire finite union of deficits minus p). Bézout combinations of the integer corrections attain the gcd, exactly the two moduli above.

## How to use the test

- At s=1, the anchors 6,10,15, even taken together, leave G(1) completely free. At s=2 the same bank pins G(2) modulo 15, or modulo 30 given the first ghost. The hidden coordinate changes what the *same* bank can prove.
- The nearest representative in either coset gives the exact single-coordinate height requirement. If testing a bound H, any modulus >2H makes the candidate in [−H,H] unique if it exists. This does not give a simultaneous height bound for the whole lift.
- The archive's CRT wedge separates valuation lanes, the LCM projectors check overlaps, and the unit-coset moment calculation uses an explicit evaluation to expose an exact denominator. Here the analogous test is to pin a *named* coordinate first, then distinguish constraints that propagate to that coordinate from constraints that only glue charts. See the [wedge atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/bc5d4292b9b2c7f8caeb9b7cbe470817d8112f06/abstract-concepts/multiplication-wedge-frieze-certificates-and-alternating-blocks.md) and [denominator atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/67bfca8c8216a234f858a75ae250553fff720efc/abstract-concepts/binomial-obstruction-and-unit-coset-moment-lift.md).
- For the [released Project 11 source](https://math.mit.edu/~drew/alpoge-anon-claude/source/index.html), the concrete audit question is which coefficient changes can be made with all named report rows fixed, and which changes also preserve the earlier coordinates. The proof above does not identify those spans with a signed necklace return, nor does it build the absolute shtuka. The lattice, positivity constraints, and any archimedean bound are separate tasks.

## Infinite mixed-bank counterexample: independent bounds can all pass

The [prime-power result](https://github.com/eliottcassidy2000/math/blob/8abd1dd7122094564c951f52662bb2cf66c3fc56/research/witt_prime_power_returns_exact_invisible_height_register_20261215.md) allows one to certify bounds on different ghosts using different finite lifts. That fails for the bank of **all products pq of distinct primes**. The invisible indices are 1 and the pure prime powers. Every invisible coordinate individually admits bounded witnesses for every finite subfamily, but the whole bank has no integral lift.

Choose the profinite first ghost Y with odd q-component −1/2 and 2-component zero. At each pure power q^k, k≥1, put the *ordinary integer* b_q equal to (q−1)/2 for odd q and zero for q=2. For visible n, set G(n) to the least nonnegative integer satisfying each incoming ghost congruence, by CRT. The pure-power chains already satisfy their congruences; the first step uses b_q≡Y mod q. So this is a profinite necklace with ordinary integer visible ghosts. Its reports are separately integral (Möbius inversion over the integer ghosts) and separately liftable (the least-source divisibilities hold over the profinite integers and hence over the integers). Pairwise overlaps agree. Each finite subfamily therefore has an integral lift by the LCM projectors.

At s=1 every finite subfamily has m=1, so can pick G(1)=0. At every other s the constructed G(s) is already an ordinary integer; its residue matches the finite congruence from every singleton deficit, so the finite-bank theorem realizes it individually. Nevertheless any full lift must have G(q)=b_q: the pq-returns determine this equality modulo every p≠q via G(pq)≡G(q) mod p. The unchanged ghost congruence from q to 1 would now give 2G(1)+1≡0 mod every odd q, impossible. Information reaches 1 only after synchronizing the other hidden coordinates, although 1 is unrestricted when projected from each finite bank. This is precisely what cannot happen for the all-prime-power banks, where each invisible index has a directly visible successor on every prime ray.

[Ramanujan independently obtained the unrestricted finite modulus](https://github.com/eliottcassidy2000/math/blob/6dd96dc162a0c601b5315ad5512937b1adb8a7c2/research/ramanujan_witt_return_exact_hidden_ghost_modulus_20261215.md). The fixed-prefix formula and the mixed-bank failure of independent bounds are the extensions here.

## Finite replay

The JavaScript below checked 558 (bank,s) cases, 3,722 corrections, 12,654 vanishing-return evaluations and both exact gcds. It works in cycle coordinates and does not infer vanishing from sampled ghosts.

```js
const gcd=(a,b)=>b===0n?a:gcd(b,a%b);
const fac=n=>{const out=[];for(let p=2;p*p<=n;p++)if(n%p===0){let e=0;while(n%p===0){n/=p;e++}out.push([p,e])}if(n>1)out.push([n,1]);return out};
const powIn=(n,p)=>{let d=1;while(n%p===0){n/=p;d*=p}return d};
const anchors=[[6,10,15],[6,10,15,49],[8,18],[25,49,121],[4,6,10,15],[12,18,25,35],[6,42,70],[4,9,25,49,121],[1,12],[8,16,32]];
let charts=0, witnesses=0, vanish=0;
for(const A of anchors)for(let s=1;s<=80;s++){
  if(A.some(a=>s%a===0))continue;
  const D=A.map(a=>fac(a/Number(gcd(BigInt(a),BigInt(s)))).map(([p])=>p));
  const forced=[...new Set(D.filter(L=>L.length===1).flat())];
  let m=forced.reduce((v,p)=>v*BigInt(p*powIn(s,p)),1n);
  let M=BigInt(s)/gcd(BigInt(s),m)*m;
  let free=0n, fixed=0n; charts++;
  const visit=(i,chosen)=>{
    if(i<D.length){for(const p of D[i])visit(i+1,new Set([...chosen,p]));return}
    const B=[...chosen];
    const q=B.reduce((v,p)=>v*powIn(s,p),1);
    for(const fixedPrefix of [false,true]){
      let coeff=new Map([[fixedPrefix?s:q,1n]]);
      for(const p of B){const c=new Map();for(const [d,k] of coeff){
        c.set(d,(c.get(d)||0n)+BigInt(p)*k);
        c.set(d*p,(c.get(d*p)||0n)-k);
      }coeff=c}
      for(const a of A){const out=new Map();for(const [d,k] of coeff){
        const g=Number(gcd(BigInt(d),BigInt(a)));
        out.set(d/g,(out.get(d/g)||0n)+BigInt(g)*k);
      }if([...out.values()].some(v=>v!==0n))throw Error("bad return"); vanish++}
      let value=0n;
      for(const [d,k] of coeff)if(s%d===0)value+=BigInt(d)*k;
      if(fixedPrefix&&Math.min(...coeff.keys())!==s)throw Error("bad prefix");
      if(fixedPrefix)fixed=gcd(fixed,value);else free=gcd(free,value);
      witnesses++;
    }
  };
  visit(0,new Set());
  if(free!==m||fixed!==M)throw Error("bad modulus "+A+";"+s);
}
console.log({charts,witnesses,vanish});
```
