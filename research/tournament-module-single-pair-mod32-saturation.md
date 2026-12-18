# Actual tournament pairs fill the mod-32 signature groups from size six on

The [mod-16 single-pair saturation](https://github.com/eliottcassidy2000/math/blob/314b270887b8dc039f27358e272654f010b7edbd/research/tournament-module-single-pair-mod16-saturation-and-mod128-witness.md) extends to 32, where the [two-probe theorem](https://github.com/eliottcassidy2000/math/blob/e4ad3dc5596d3c0577c2fcb162b885045b2208fd/research/tournament-module-mod32-two-reads-mod64-new-cycle-bit.md) still applies. Every generated fixed-size contextual signature modulo 32 is one difference of two tournaments once n≥6. The number is **64 at even sizes** and **128 at odd sizes**. Size five is far from saturation: only **35 of its 128** generated differences occur as actual pairs.

| Module order | Generated signatures | Actual single-pair signatures |
|---:|---:|---:|
| 1,2 | 1 | 1 |
| 3 | 16 | 3 |
| 4 | 16 | 5 |
| 5 | 128 | 35 |
| even ≥6 | 64 | 64 |
| odd ≥7 | 128 | 128 |

## Separate the two readings

Write Q(z) for the odd-cycle compression polynomial. Our coordinates are Q(1) and Q(2) modulo 32; Q(1)=P_1 and Q(2)=2P_1+2P_2. The difference coordinates are independent in the generated group by the [Smith factors](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tournament-module-probe-lattice-exact-smith-factors.md): the first is even, the second is divisible by 4 for odd order or 8 for even order.

**Calibrator.** All 16 odd residues of Q(1) can be calibrated at Q(2)=0 by transitive padding of these cores (listed in increasing odd residue order):
     
    [[1,0],[3,2],[4,4],[7,552],[5,8],[5,97],[5,68],[5,40],[6,16],[6,321],[7,198786],[6,385],[6,12866],[6,80],[6,8865],[6,1282]]

The core sizes are at most seven. Each used at size seven has even spanning-cycle count. Ordinal sum with extra transitive vertices multiplies Q(z) by the corresponding monomial; this does not change Q(1). At odd target size n=9, any size-seven core contributes Q(2)=16 times its spanning-cycle count, which is zero mod 32; smaller cores also give zero because of the extra factors of 2. At n≥10 every used core gives Q(2)=0 for the same monomial reason, using that nonleading coefficients are even.

**Reservoir.** At odd n≥9, take a five-vertex core A with a marked vertex v. Add a transitive tail of t=n−5 vertices: v beats the tail and the tail beats all other core vertices. Write H,U,V for the sums of the Hamilton path counts ending at v in the core with zero, one or two unmarked vertices omitted. Every cycle of length n or n−2 uses both the core and the tail, and visits the tail in one run, leaving a core path ending at v. Hence the two cycle counts are H and H·binom(t,2)+U·t+V. The packing polynomial gives
     
    Q(2)/4 ≡ H + 4(H·binom(t,2)+U·t+V) (mod 8).

The following pairs (core mask, marked vertex), ordered by desired residue 0 through 7, fill the reservoir uniformly. Only even t occurs here, so only two rows are needed:
     
    t≡0 mod 4: [[0,3],[0,0],[4,1],[32,0],[0,1],[4,0],[97,3],[258,0]]
    t≡2 mod 4: [[0,3],[4,0],[4,1],[258,0],[0,1],[0,0],[97,3],[32,0]]

All arithmetic depends only on t mod 4. At even n≥10 add a singleton in ordinal sum to the reservoir for n−1: it doubles Q(2), producing all four multiples of 8. Finally choose a calibrator whose first coordinate makes the reservoir-minus-calibrator difference equal to the desired first reading. This realizes the whole group by single pairs, not by sums of differences.

## Small census and reservoir verification

Use the directed-path subset recurrence and degree-sorted canonicalizer in the [mod-256 replay](https://github.com/eliottcassidy2000/math/blob/e4d133d982de290f616db9f2d94af1608137292c/research/tournament-module-mod256-spanning-cycle-lift.md). Extend the class loop to n=8 instead of 7, and replace its mod-128/mod-256 comparison by:
     
    const S=new Set(old.map(x=>{
      const [h,p]=profile(n,x);
      return 32*(h%32)+(2*h+2*p)%32;
    }));
    const D=new Set;
    for(const a of S)for(const b of S)
      D.add(32*(((a>>5)-(b>>5))&31)+(((a&31)-(b&31))&31));
    if(D.size!==[1,1,3,5,35,64,128,64][n-1])throw Error('mod 32 count');

This enumerates 6,880 canonical order-eight classes. To replay the reservoir table, build the marked five-core gadgets at t=4 and t=6, compute their first two path-cover counts by the same recurrence, and check that (2P_1+2P_2) mod 32 runs through 0,4,…,28. The verification uses the actual tournaments, and the formula above extends it to every larger t of the same residue. To replay the calibrators, check profile(n,mask)[0] modulo 32, plus zero spanning-cycle parity on the size-seven cores.

This concerns contextual Hamilton-path signatures at fixed module size; it does not prove a Rule 30 or Chan–Pak statement.
