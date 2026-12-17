# Exact binary ancestor weights for a Gilbreath plateau

## Consecutive primes: the sixteen 13s have a unique sparsest binary ancestor

[The published actual-prime census](https://github.com/eliottcassidy2000/math/blob/2758ec8d8e9e03670d844b5ec20521a2bb364256/research/littlewood-gilbreath-odd-divisibility-runs-actual-primes-1e9.md) found a zero followed by sixteen 13s at depth 127, with supporting primes from 464298727 through 464301349. Independent trial division and integer folding give the first 13-lattice row on this exact packet at depth 121. At depth 120 all 24 entries are 1 except at positions 8 and 16, where they are 14 (indices start at zero). Folding those two positive marks gives the four 13s at positions 7,8,15,16. The next six steps are exactly adjacent XOR on the bits obtained by dividing by 13. This particular plateau is made by only two exceptional cells on a constant background one step further back.

This binary precursor is the unique least-weight one even without the prime restriction. In general take a power of two h≥2, an integer m≥1, and let Δ be adjacent XOR. For the target of length mh+1 with a zero followed by mh ones, look h−2 steps back, at words of length (m+1)h−1. The unique least-weight ancestor has 2m marks: jh−1 and jh for j=1,…,m.

Indeed, over F₂, (1+X)^(h−2)=1+X²+...+X^(h−2). The stated ancestor gives zero in the first even window, and every subsequent window hits exactly one mark of its parity. Any difference K of two ancestors has Δ^(h−2)K=0. Comparing the windows at i and i+2 shows K_i=K_(i+h) wherever both fit. The first even and odd windows force the sum of each parity class of one period to vanish, and these two parity conditions suffice. Thus the preimage contains exactly 2^(h−2) words; its offsets from the displayed word are periodic flips with even numbers of flipped residues of each parity. Flipping residue h−1 changes weight by −m (all m occurrences are marks); flipping residue 0 changes weight by 1−m (m marks and one zero); every other residue costs m+1. The two discounted residues have opposite parity, and each used discount requires a different same-parity residue costing m+1. Every nonempty flip increases weight. The h=2 case has no nonempty legal flip.

On the actual packet h=8 and m=2, this explains the unique weight-four ancestor among 64 legal 23-bit ancestors. It does not force actual prime inputs to enter the appropriate lattice or bound long plateaus. It gives a concrete source pattern to count before asking for an estimate on the output.

```js
const packet=(lo,hi)=>{const p=[];for(let u=lo;u<=hi;u+=2){let ok=true;for(let d=3;d*d<=u;d+=2)if(u%d===0){ok=false;break}if(ok)p.push(u)}let a=p.slice(1).map((p1,i)=>(p1-p[i])/2),R=[a];while(a.length>1){a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));R.push(a)}return {p,R}};
const {R}=packet(464298727,464301349);
if(R[127].join()!==[0,...Array(16).fill(13)].join()||
 R[120].join()!==Array.from({length:24},(_,i)=>[8,16].includes(i)?14:1).join()||
 R[121].join()!==Array.from({length:23},(_,i)=>[7,8,15,16].includes(i)?13:0).join())throw Error("packet");
if(R.findIndex(r=>r.every(x=>x%13===0))!==121)throw Error("first mod-13 row");
```

## One step earlier, with a closed weight enumerator

The full width-h stencil Δ^(h−1) gives a cleaner extremal law one step earlier. On length (m+1)h the unique minimum has m marks at h,2h,…,mh. The first h-window has no marks and each later window has exactly one. The kernel is the set of h-periodic flips that have even weight on one period: subtract adjacent window sums for periodicity, and use the first window for even parity. Flipping residue 0 changes the precursor weight from m to 1 before touching the other residues. Every other flipped residue costs m+1. Thus the weight enumerator, with r=h−1, is

    z^m sum_{j even} binom(r,j) z^{(m+1)j}
    + z sum_{j odd} binom(r,j) z^{(m+1)j}.

The odd-parity bin costs at least m+2, so it cannot tie the minimum. At h=8,m=2 this gives the complete weight spectrum of the actual depth-120 packet after subtracting its baseline 1 and dividing by 13. This extends the [concurrent local sparse-ancestor replay](https://github.com/eliottcassidy2000/abstract-structures/blob/f95fdba98901ccaedfc3b2047ca58684dfe9edf0/research/gilbreath-actual-prime-plateau-sparse-inverse-weight-spectrum.md) to all dyadic widths and all plateau lengths that are a positive multiple of the width. Neither result asserts that these ancestors occur at other depths or prime locations.

Atlas comparison: [one-time Pascal lattice entry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-half-lattice-pascal-erasures.md) distinguishes an exact binary tail from any prior integer state; [pivot charging](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/adaptive-pivot-charging/README.md) suggests accounting separately for the discounted residue and its obligatory companions; [marked integral lattices](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) retains the height 13, which raw binary rank forgets. The [64-grid local physical bank exclusion](https://github.com/eliottcassidy2000/math/blob/299d14a62ea28789bafe4e51f7bd594a79fd19fa/research/ramanujan-lonely-runner-64-grid-two-error-27-bank-local-rigidity.md) has a matching independent exact replay but is a different support problem.
