# Sharp low-tilt exponent ratios at nullity three and four

[Hadamard's nullity-two proof](https://github.com/eliottcassidy2000/abstract-structures/blob/f7da66db84e3265e851287952d951197ccd39755/research/parity-holder-nullity-two-sharp-exponent-gap.md) groups parity-check columns before charging the cheapest word d. Continuing that argument, the sharp supremum of d/beta is **2 at distinct-type nullity three**, and the sharp maximum is **11/5 at nullity four**. At nullity four the Hamming code attains the maximum. All quantities compare exponents of abstract positive sign-code certificates, not fixed Liouville.

## Reduction to the singleton check types

Merge parallel generator columns, remove zero generator columns, and work with the resulting code C and q-row parity-check matrix. Normalize d=1. For a shortening to an actual set S of m coordinates let q'≤q be the rank of its check matrix and j=m−q' its dependency dimension. Zero check columns cost at least one apiece. If a nonzero check type occurs t≥2 times, every pair of that type is a word, so summing the pair inequalities gives total cost at least t/2.

For the s singleton nonzero types, let R be the matroid of their named check labels. Every nonempty zero-sum selection of singleton labels costs at least one. Any fractional packing of such selections, with total use of each label at most one, lower-bounds the total singleton cost by the packing mass. In particular a bound gamma(s−rank R) there implies a(S)≥gamma j whenever gamma≤1/2, since rank R≤q'. Thus it remains to price simple subsets of F₂^q with no zero labels, not arbitrary many physical columns.

## Nullity three

For singleton labels of rank at most two, the only possible dependence is the triple of distinct nonzero types, which costs at least one. At rank three, s≤5 requires at most one unit of cost by any dependence, since (s−3)/2≤1. For s=6 the four surviving Fano lines use every point twice, giving a packing of mass two by weighting each line 1/2. For s=7 the seven lines each at weight 1/3 give mass 7/3. Thus gamma=1/2 works.

For a coupled example approaching the bound, take check-type counts m,3,3,2,2 on e1,e2,e3,e2+e3,e1+e2 respectively, m≥3, with unit costs. The kernel has minimum word cost two, rank m+7 and total cost m+10, so d/beta≥2(m+7)/(m+10). Every nonzero parity-check word has weight at least three, so the generator columns of the kernel really are nonzero and distinct: a zero or parallel generator column would give a parity-check word of weight one or two. The two shared-label ternary circuits already couple the five check types.

## Nullity four

Use gamma=5/11. For s≤8 the singleton shortening dimension j_0=s−rank R is at most four: rank at most three has at most seven distinct labels, and the smaller ranks obey the same bound. If j_0>0, averaging its nonzero words gives mass 2−2^(1−j_0), which is at least (5/11)j_0; in packing language every label has exactly 2^(j_0−1) uses across the nonzero words on their union. For s≥9 the rank is four. The following exact finite certificate gives fractional packings of mass at least (5/11)(s−4) for all 17 such GL(4,2) orbits. It verifies the certificate using only integers, without depending on how the packings were found.

Take all 15 distinct nonzero check labels at unit costs. This is the binary Hamming code with rank 11, least word weight three, and total cost 15. The full set gives d/beta≥3·11/15=11/5, and the proved cost bound gives equality. Its generator really is simplified: the dual simplex has minimum weight eight.

```js
const certificate=[[511,2,[[385,2],[42,1],[52,1],[82,1],[76,1]]],[959,2,[[25,1],[42,1],[52,1],[322,1],[193,1],[388,1]]],[1019,4,[[193,2],[322,2],[22,1],[42,1],[60,1],[49,1],[420,1],[408,1],[13,1]]],[1023,4,[[385,1],[42,1],[52,1],[642,2],[82,1],[480,1],[76,1],[772,2],[25,2],[97,1]]],[2041,4,[[97,1],[300,3],[7,1],[25,1],[210,3],[385,1]]],[2043,2,[[322,1],[642,1],[600,1],[49,1],[420,1],[13,1]]],[2047,4,[[1282,1],[42,1],[1156,3],[642,1],[82,1],[816,1],[840,1],[772,1],[25,2],[97,2]]],[3007,3,[[25,1],[42,1],[52,1],[584,1],[322,1],[193,1],[388,1],[656,1],[800,1],[7,1]]],[3038,1,[[194,1],[292,1],[25,1]]],[3039,4,[[25,1],[50,3],[7,1],[584,3],[388,3],[193,1],[801,1]]],[3071,6,[[7,1],[42,1],[52,1],[642,2],[82,2],[1296,2],[1160,4],[772,4],[25,1],[97,4]]],[4091,2,[[769,1],[408,1],[642,1],[49,1],[42,1],[1092,2]]],[4095,2,[[1282,1],[2184,2],[82,1],[772,1],[52,1],[97,1],[1537,1]]],[8190,1,[[38,1],[641,1],[1296,1],[2120,1]]],[8191,6,[[1282,4],[2592,4],[4240,5],[2184,1],[2320,1],[76,4],[4360,1],[97,2],[1537,2],[7,2]]],[16383,6,[[2592,1],[4240,2],[8712,2],[82,2],[2320,1],[52,1],[772,1],[4360,4],[8352,4],[1537,2],[7,4],[3136,4]]],[32767,1,[[8712,1],[2320,1],[5152,1],[16576,1],[7,1]]]];
const maps=[];
for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(i!==j){
  const perm=Array.from({length:15},(_,k)=>((k+1)^((((k+1)>>j)&1)<<i))-1);
  const A=new Uint16Array(32768);
  for(let m=1;m<32768;m++){const b=m&-m; A[m]=A[m^b]|(1<<perm[31-Math.clz32(b)]);}
  maps.push(A);
}
function count(m){let c=0;for(;m;m&=m-1)c++;return c;}
const seen=new Uint8Array(32768),T=new Map(certificate.map(([m,s,c])=>[m,[s,c]]));
let orbits=0,checked=0;
for(let m=1;m<32768;m++)if(!seen[m]){
  seen[m]=1;const a=[m];orbits++;
  for(let j=0;j<a.length;j++)for(const M of maps){const z=M[a[j]];if(!seen[z]){seen[z]=1;a.push(z);}}
  const n=count(m);if(n<9)continue;
  const [den,words]=T.get(m),types=Array.from({length:15},(_,k)=>k+1).filter(k=>m>>(k-1)&1);
  let total=0;const used=new Uint16Array(n);
  for(let [w,u] of words){
    if(!w||w>=1<<n||u<=0)throw Error('bad word');
    let base=0;
    for(let j=0;j<n;j++)if(w>>j&1){base^=types[j];used[j]+=u;}
    if(base)throw Error('not a dependency');
    total+=u;
  }
  if(used.some(v=>v>den)||11*total<5*(n-4)*den)throw Error('capacity');
  checked++;
}
if(orbits!==45||checked!==17||T.size!==17)throw Error('incomplete');
console.log([orbits,checked]);
```

The orbit generators in the replay add any one coordinate of a label to another. They generate GL(4,2), since row swaps are products of three such additions and Gaussian elimination needs no other nontrivial operation over F₂. Each certificate word is indexed by the increasing physical labels of the representative; its numerator contributes to the packing capacity of each used label. The displayed induction over all masks verifies coverage and the required mass.

## Archive contrasts

- [Golay’s 23-cell centroid chart](https://github.com/eliottcassidy2000/math/blob/237f83452c9d0b7423996eb2b4014772ce6742b8/05-knowledge/results/hadamard_golay_centroid_full_linear_stabilizer_20261212.md) reconstructs the actual coordinate action rather than just quoting an orbit count. The orbit reduction here likewise supplies explicit transformations and named packing certificates.
- [The geometric Hamming-six runner crosscheck](https://github.com/eliottcassidy2000/math/blob/237f83452c9d0b7423996eb2b4014772ce6742b8/04-computation/lrc13_scale_three_hamming_six_depth_two_geometry_cache_crosscheck_codex_S16.py) checks an exact bounded geometry separately from its discovery computation. The integer packing replay here has the same distinction.
- [The affine Pascal marked Tutte decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/f9f24241b355e98b291c351cfa5f10b6c0651ee6/research/reflected-pascal-affine-marked-tutte-decoder.md) charges actual named supports spanning a target. Here actual zero-sum sets, not just rank profiles, are what make a fractional certificate valid.

This sharpens the relative-exponent benchmark without proving the actual prime-side cancellation.
