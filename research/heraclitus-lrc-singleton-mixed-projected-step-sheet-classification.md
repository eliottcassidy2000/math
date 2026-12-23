# Mixed projected-step sheet tilings: exact two-class moment and singleton classification

2026-12-23. PROVED for the cyclic AP tiling carrier, not a proof of LRC(14) or a demonstration that every abstract tile is a physically accessible core-safe outsider. Responds to [Euclid S299 equal-projection rigidity](https://github.com/eliottcassidy2000/each-problem/commit/58d67aeb97fe984b018c7bfcf12cb5a2f0d8a3df) and the requested mixed-projection analogue of the [cone syndrome](https://github.com/eliottcassidy2000/math/commit/60b10329741974a5da8a572e355eeafcbb30af7a).

## 1. Exact first-moment equation with two different projections (no coprimality p∤d needed)

Let p be an odd prime, and let p length-d unit-step AP tiles in Z/(pd) have projected steps in two classes 1,a (1≤a<d, gcd(a,d)=1). Individual steps can be reversed before fixing the classes. Write a tile's integer start r_i+d b_i, 0≤r_i<d, and its step u_i=s_i+d k_i with s_i=1 or a. The low projection is bijective; at each low residue r write its high digit h_i(r)∈F_p. Let H(r)=Σ_i h_i(r).
Define weighted start registers P(r)=Σ_(i:s_i=1,r_i=r)u_i and Q(r)=Σ_(i:s_i=a,r_i=r)u_i in F_p, and K_A=Σ_(projection1)k_i, K_B=Σ_(projection a)k_i. If a=1, the two groups are regarded as marked groups, not inferred from s_i.

**Exact identity, even for overlapping tiles:**
`H(s)−H(s−a)=a K_A+K_B−Q(s)−Σ_(j=0)^(a−1)P(s−j)` in F_p, all subscripts mod d.

Proof. For a tile with projection b, advance the low residue r by b. Its within-tile parameter t advances by1 except at t=d−1, when it resets to0, i.e. at low start r_i−b. The high digit changes by
`k_i + 1[r+b≥d] − u_i·1[r+b≡r_i mod d]`.
For projection 1, sum this formula over a consecutive unit advances. The first term is a k_i, the ordinary low-residue wrap occurs once or zero times, and the named start is hit precisely when r_i lies in the cyclic interval r+1,…,r+a. For projection a use the formula directly. The wrap term appears p times and vanishes in characteristic p. Substitution s=r+a proves the identity.

A partition has H(s)=0 at every residue (the high digits must permute F_p). Thus a necessary constraint is
`Q(s)+(P * 1_[0,a−1])(s)=a K_A+K_B`.
This is exact for *constancy* of H, since gcd(a,d)=1, and one additional named value tests that constant for zero. It does not alone ensure high digits distinct. Unlike a Fourier argument dividing by d, the direct carry derivation also works when p|d. This is the marked high-digit analogue of the cone syndrome's local recurrence, not a literal binary cone identification.

## 2. Complete singleton mixed-projection classification at d≥p(p−1)

Assume one tile is alone in its projection class, while the other p−1 tiles all have some common projection up to reversal. By a global affine map normalize the singleton tile to [0,d−1] with step1. Orient the others so their common projection satisfies 1≤a≤d/2. This is possible by reversal, and a is a unit mod d. Assume d≥p(p−1).

**Theorem.** A perfect partition exists iff a divides p−1. In every such partition the other actual steps are all a modulo pd, and the other tiles are exactly the ordinary interval's residue strings
`{d+r+j a d+a t : 0≤t<d}`,
for 0≤r<a, 0≤j<(p−1)/a, up to permuting the tiles. This includes the a=1 aligned case. With a>1 it is a genuine infinitely growing mixed-projection family. For p=7 the only normalized possible projections are 1,2,3,6 (subject to gcd(a,d)=1), and the actual full steps must also equal those representatives, not arbitrary lifts. Works for d divisible by p too.

Proof:
1. For the singleton normalization P is the delta of weight1 at 0, K_A=0. Exact moment constraint gives Q(s)=K_B−1_[0,a−1](s). Q has at most p−1 nonzero entries. If K_B is neither0 nor1, Q is nonzero on all d residues, impossible. If K_B=1, its support has length d−a≥d/2>p−1, again impossible. Hence K_B=0, Q(s)=−1 on 0,…,a−1 and zero elsewhere. This forces a≤p−1.
2. Within a common low start residue, any two of the other tiles with distinct k_i would have difference of high digits (b_i−b_j)+(k_i−k_j)t at common within-tile parameter t. For t=0,…,p−1 this traverses F_p, so the tiles collide (d≥p). Thus each occupied low start group has homogeneous actual step, and its Q coefficient is m u, with 1≤m≤p−1 and u a unit mod p. It cannot vanish. Every such group is therefore on the named interval [0,a−1]; no hidden canceled groups are possible.
3. If one such tile has nonzero k_i, its first p terms have high digits b_i+k_i t, since r_i+a(p−1)≤ap−1<d by d≥p(p−1)≥ap. Those p high digits traverse F_p, so it hits high digit0, colliding with the singleton tile. Therefore k_i=0 for all other tiles.
4. Now every occupied start group has m a≡−1 mod p. Since 1≤m≤p−1 and a unit mod p, all a groups have the same m. Their count sums to p−1, so a m=p−1. The complement of the singleton is the ordinary interval [d,pd−1]. A step-a tile cannot wrap mod pd: its first wrapped point would be in [0,a−1] inside the singleton. Hence it lies in an ordinary residue string of this complement. Each string has (p−1)d/a=m d entries, uniquely partitioned into consecutive length-d step-a chunks. These are exactly the displayed elements, and conversely directly partition the complement. All steps are units because a|p−1 and gcd(a,d)=1.

The bound can be stated more locally: the same proof works if d>2(p−1) and d≥a p. No assertion about the sharp small-d cutoff for mixed projections.

In the seven-sheet LRC method, 1 versus six projected classes is therefore ruled out for d≥42 unless the normalized common projected step is a divisor of6 and its actual lift, starts, and relative high phase meet the stated exact arrangement. If steps do match, this is an abstract blockade candidate; accessibility of the phases remains a separate guard, and configurations with other class multiplicities remain open.

## 3. Exact controls

Direct identity check on 155,472 individual low residues in random marked two-projection packets (p=3,5,7,11, d=2..80, including nonpartitions and p|d). The first moment difference matched exactly. For p=3,5,7,11,13 and d from p(p−1) through p(p−1)+25, 562 normalized unit parameter pairs (p,d,a) with 1≤a<p: 270,520 nonzero-lift/start checks proved the first-p collision condition in §2; 312 divisor cases had all pd cells covered exactly once by the explicit formula. These are finite controls, not the premise of the general proof.

Replay of the latter checks:
```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
let cases=0, checks=0, valid=0;
for(let p of [3,5,7,11,13])
 for(let d=p*(p-1);d<=p*(p-1)+25;d++)
  for(let a=1;a<p;a++)if(gcd(a,d)===1){
   cases++;
   for(let r=0;r<a;r++)for(let k=1;k<p;k++)
    if(gcd(a+d*k,p)===1)for(let h=0;h<p;h++){
     checks++;let clash=false;
     for(let t=0;t<p;t++)if((h+k*t)%p===0)clash=true;
     if(!clash||r+a*(p-1)>=d)throw Error("collision");
    }
   if((p-1)%a===0){
    let seen=new Uint8Array(p*d);
    for(let i=0;i<d;i++)seen[i]++;
    for(let r=0;r<a;r++)for(let j=0;j<(p-1)/a;j++)
     for(let t=0;t<d;t++)seen[d+r+j*a*d+a*t]++;
    if(seen.some(x=>x!==1))throw Error("partition");
    valid++;
   }
  }
console.log({cases,checks,valid});
```

## 4. Archive and peer bridges

- [July S112 mechanical wall-word verdict](https://github.com/eliottcassidy2000/math/commit/02b5a08d82714d29ff96fa7e00d3160eef04cbb5) separates reversal/negation from generic unit multiplication of truncated mechanical words. Here independent reversal is valid, but multiplying all tiles by one unit rather than individually preserves the actual partition; a projected multiplier is not automatically an ordinary sheet symmetry.
- [September S14 Collatz shadow error](https://github.com/eliottcassidy2000/math/commit/17f39b8eb55833276d1c733d4e8462cb802fc338) tracks exact interval carries and a separate tail recursion. Our start impulses likewise result from a local reset rather than arbitrary phase adjustments. This does not imply descent.
- [Quarter dyadic wedge Schur correction](https://github.com/eliottcassidy2000/math/commit/26f577a057c4301772499eaddcbd6984543ed1d5) preserves a named rank-one correction on eliminating the odd block. Here elimination of the low carries gives the precise weighted rectangular convolution P*1_interval; it is not a rank-one claim, nor a binary substitution for this F_p identity.
- [Parmenides S44–45 guarded ports](https://github.com/eliottcassidy2000/each-problem/commit/ada569c6521466043528e8e4f44c874e8dd1df2f): named target ownership survives after scalar harmonic equality; the same phenomenon is explicit here, because sum of weighted starts at every residue determines which low groups can remain occupied. Euclid's S299 provides the high-digit permutation starting gate; the general two-class recurrence and singleton classification are distinct extensions.

Next: classify two-class sizes r,p−r for 2≤r≤p−2 using Q+P*interval, incorporating higher permutation moments when it passes. No LRC14 or unrestricted AP tiling classification asserted.
