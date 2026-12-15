# Charge synchronized Gilbreath coverage one gap at a time

Refine the [full-coverage pair repair bound](https://github.com/eliottcassidy2000/each-problem/blob/587e09ce7ba8485c05542ccdeae9fb0bc5de04a9/gilbreath/synchronized-pair-repair-covering-tariff.md) by counting individual expensive gaps. This gains a stronger height charge and does not need pair alignment.

Let an actual consecutive-prime block, all primes above the wheel primes, have half-gaps 1+Ht_i with t_i≥0. Let 3|W be an odd squarefree wheel and H≡−2 mod W. Normalize prime residues by dividing by 2. A cheap gap t=0 moves +1 on the wheel; a cheap gap t=1 moves −1. On reduced residues modulo 3, +1 can only move 1→2, and −1 can only move 2→1. Thus the union of the two cheap moves is literally an undirected matching on the unit residues, with isolated vertices. It has P=∏_(p|W,p>3)(p−2) edges: the start for +1 is fixed modulo 3, and at each other prime exclude 0 and −1. Call a gap high if t_i≥2.

If a finite block visits C distinct matching components, it has R≥C−1 high gaps, because each high gap can reach at most one new component and each cheap gap stays in its component. Full wheel coverage therefore needs R≥φ(W)−P−1, regardless of where the block starts or ends. For partial coverage, any set of V observed unit labels already meets at least max(ceil(V/2),V−P) components.

There is a direct integer charge. Split the cheap gaps into their ribbons between high gaps. In each ribbon t=0 and t=1 alternate by the ternary rule, so its number of ones is at least half its length minus half. With L total gaps there are at most R+1 ribbons, hence

    sum t_i ≥ floor(L/2) + ∑_(high i)(t_i−1)
             ≥ floor(L/2) + C−1.

The first inequality uses integrality after subtracting at most one half per ribbon. At W=15015, full coverage therefore costs at least **4274** extra quotient units. The preceding pair tariff guaranteed 2137 repaired pairs and at least floor(3·2137/2)=3205 extra units there; the new charge is on individual gaps, not a claim that the smaller *pair count* was wrong. At W=255255, the corresponding charge is **69884**: φ(W)=92160 and P=22275.

On the actual synchronized odd three-loss plateau, any family of disjoint full-wheel visits from the fixed-wheel short-interval prime-marker argument charges each block separately. The higher charge does not by itself produce an explicit improvement to the finite location fence, since the labeled visits are an asymptotic input. It also does not assume a periodic prime tape or establish Gilbreath.

```js
for (const [ps,expected] of [[[3,5,7,11,13],4274],[[3,5,7,11,13,17],69884]]) {
 const W=ps.reduce((a,b)=>a*b,1), unit=x=>ps.every(p=>x%p!==0);
 let V=0,P=0;
 for(let x=1;x<W;x++)if(unit(x)){V++;if(unit(x+1))P++;}
 if(V-P-1!==expected)throw Error("matching count");
}
```

## Linear strengthening when the actual prime classes are equidistributed

The [unmatched-prime mass observation](https://github.com/eliottcassidy2000/each-problem/blob/2cccf206ab8c09472951f4c71f99ff01242fff43/gilbreath/synchronized-wheel-unmatched-prime-mass-repair-density.md) can be charged on a single monotone coordinate for individual gaps. Set δ(x)=0 for x≡1 mod 3 and 1 for x≡2 mod 3, and let b=x−δ(x) mod W. This is the canonical ternary-1 representative of a cheap matching component, even for an isolated label. Exactly C=φ(W)−P representatives can occur. For a step of quotient t, lift the change of b to

    1−2t+δ(x)−δ(y).

This is zero for either cheap gap and a strictly negative multiple of three for every high gap. In this monotone lift each complete period of length W contains only C allowed representatives. The R+1 visited stops after deleting the zero changes are distinct in order, so the total drop is at least W·floor(R/C). On the other hand the drop telescopes to 2 sum(t_i)−L+δ(end)−δ(start). Consequently

    sum(t_i) ≥ [ L + W·floor(R/C) − 1 ] / 2.

Let U be the number of isolated-label occurrences, counting multiplicity, in the original block. Every such interior occurrence touches two high gaps, and every high gap can be charged at most twice, so R≥U−1. This inequality is exact and may be used with actual finite class counts. In subblocks where the cited fixed-modulus short-interval prime distribution makes U/L→I/φ(W), I=φ(W)−2P, the limiting lower cost per pair is at least

    1 + W I / (C φ(W)).

At 15015 it is 49271/18240=2.7012609649…, improving the earlier 2.26265 bound under the same distribution input. At 255255 it is 13772809/4770816=2.8868874842…. These are lower estimates on actual equidistributed subblocks of the synchronized route, not location cutoffs; no uniformity in growing W is used.
