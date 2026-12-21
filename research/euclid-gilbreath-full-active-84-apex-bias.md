# The 84-site four-shore cap survives every relevant active prime

Follow [Hadamard's 84-site cutoff](https://github.com/eliottcassidy2000/math/blob/1bfdb5066ff0a7a8588482c7b29fd1214ab85f0b/research/hadamard-gilbreath-four-shore-five-active-prime-cutoff.md) and [the initial apex distributions](https://github.com/eliottcassidy2000/math/blob/e1ef1142f0ddb77019d8783d741617d21722b154/research/euclid-gilbreath-four-shore-apex-weight-wheel.md). Adding all remaining relevant odd primes through 83, with each required not to divide the slope, does not reduce the extremal length of 84. It does strongly bias the apex in one pair of maximizing phases.

Five-prime slope/index phase | Original tapes | Through 17 | Through 19 | Through 23 and through 83 | Apex 0 / 1 among survivors
---|---:|---:|---:|---:|---:
2047 / 8834 and reflection | 5184 | 1616 | 1532 | 1500 | 1276 / 224
3412 / 6104 and reflection | 11664 | 884 | 628 | 604 | 310 / 294

Counts are marked tapes for each phase, **not** numbers weighted by the number of possible CRT slopes or starts. Reflection preserves the counts. Prime 17 destroys the specific original 2047 witness but not its phase family. This replacement survives every relevant prime:
```
310010213311223320010213311220021223320011223310010213311220011323310011220011223320
```
For each of 17,…,83 one certificate of an allowed local choice (prime:[slope,unused residue] for s*i+a_i) is
```
17:[4,6]  19:[1,13]  23:[4,21]  29:[5,1]  31:[1,24]  37:[1,21]  41:[1,10]  43:[1,0]  47:[1,4]  53:[1,1]  59:[1,6]  61:[1,0]  67:[1,0]  71:[1,16]  73:[1,0]  79:[1,0]  83:[1,4]
```
At the original five primes use the indicated slope and translate by the indicated cyclic index phase. Independent local slope and phase choices glue by CRT. Primes above 84 cannot be exhausted by 84 forms. After adding distinct composite guards at skipped odd sites, Dickson would give consecutive-prime attainment. No such actual 84-prime run is asserted.

## Replay

Enumerate binary-height tapes at each of the four maximizing slope/phase pairs already determined on the smaller wheel. One only needs the two nonreflected representatives. Test a given tape modulo p by looping through the p−1 nonzero slopes. It survives iff at least one such slope leaves an unused offset residue, giving a starting phase. No ordering information is collapsed when counting the apex: the exact submask test uses address i only when (i & 83) = i. As n=84, the affine baseline cancels in this parity, and the evolution from the literal binary third row remains literal XOR.

```js
const P=[3,5,7,11,13], ps=[17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83];
const test=(w,p)=>{for(let t=1;t<p;t++){let S=new Uint8Array(p),c=0;for(let i=0;i<w.length;i++){const v=(t*i+Number(w[i]))%p;if(!S[v]){S[v]=1;if(++c===p)break;}}if(c<p)return [t,S.indexOf(0)];}return null;};
for(const [t,st] of [[2047,8834],[3412,6104]]){
 let F=[["",0,0]];
 for(let i=0;i<84;i++){
  const B=[0,1,2,3].filter(d=>P.every(p=>(t*(st+i)+d)%p)),E=[];
  for(const [w,v,f] of F)for(const d of B){
   let a=v>>4,b=v>>2&3,c=v&3;
   let z=i<3?0:Math.abs(Math.abs(d-2*c+b)-Math.abs(c-2*b+a));
   if(z<=1)E.push([w+d,((v&15)<<2)+d,f^((i&83)===i?(d&1):0)]);
  }
  F=E;
 }
 F=F.filter(([w])=>new Set(w).size===4);
 console.log(t,st,F.length);
 for(const p of ps){F=F.filter(([w])=>test(w,p));console.log(p,F.length);}
 console.log([0,1].map(f=>F.filter(x=>x[2]===f).length));
}
```

## Why the 98-site four-prime apex was exactly balanced at each weight

There is a local involution, not just equality of two lists. At slope 34, phase index 478, enter the half-open six-site block [30,36) with last three labels 331 and leave it with last three labels 331. These states are forced on every full valid tape: compute reachable last-three states left to right, then delete states with no valid continuation in a right-to-left pass. The block's legal words pair as follows:
```
001331 ↔ 122331   weight 2
101331 ↔ 002331   weight 4
121331 ↔ 132331   weight 4
```
In each pair the exit state and produced third-row weight are the same, but the parity contribution at the two apex marks 32 and 33 flips. All labels still occur outside this block (e.g. the forced triples on its two sides contain them). The replacement therefore flips the apex without changing weight or affecting any constraints outside the block. This explains the exact unweighted and weight-by-weight balance without enumerating 53 million tapes. It is a local symmetry of the four-prime model, not a symmetry of the fully active 84-site ensemble.

## Exact least slope, with both apices at one starting phase

The least positive fully active slope over **all** 84-site extremizers is **882473**, with 240 tapes (120 of each apex). In its maximizing smaller-wheel phase, two full-wheel tapes differ only in their first label:
```
023322113322110013322120022113312010013322110023323110022113312010023322110022010013   apex 0
013322113322110013322120022113312010013322110023323110022113312010023322110022010013   apex 1
```
Their third-row weights are 32 and 34; just two third-row cells change. The pair can use the **same** starting phase on all primes through 83. There are 546099840000 such phases modulo 267064515689275851355624017992790, counting odd phases. One explicit representative is 195026578170900010101742445693333. The joint unused-residue counts below are for the union of the two half-offset sets; phases for the actual odd start are twice the negatives of those residues.
```
3:1  5:1  7:1  11:1  13:1  17:1  19:1  23:1  29:2  31:5  37:1  41:5  43:6  47:5  53:1  59:10  61:9  67:17  71:22  73:16  79:26  83:26
```
Both apices attained at one wheel phase is conditional prime information, not an 84-prime witness.

Minimality check: use all four unreflected/reflected phase classes in the earlier enumeration, retaining each actual label string. For each tape, form the sets of permitted nonzero residues of s modulo 17, 19, and 23 by the local unused-residue test already in the replay. Join each three-way choice by CRT to its smaller-wheel residue s mod 15015. This gives only **88** possible classes modulo 111546435 across all tapes. In increasing order compare the least positive representatives at each class with the remaining primes; the first success is 882473. The same bound can be checked without CRT compression: enumerate s=b+15015j up to 882473 for b in {2047,3412,11603,12968}, and replace the local slope-existence test by the single test at s mod p, rejecting if it is zero. No smaller class is allowed by the five-prime width bound. In the reflected cases, reverse each tape and reflect the phase index j to −j−83. To verify the shared phase count, check each prime using the union of the two offsets and multiply those counts by CRT; the oddness condition contributes one lift modulo 2.
