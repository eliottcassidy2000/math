# Order 16 has the full online surcharge, despite exactly one subfield type of cheap clean cover

December 22. Complements [Hadamard's saturated multiplier-orbit census](https://github.com/eliottcassidy2000/math/blob/5811161b3f69c6204196d18bc36a0060921d3c55/research/hadamard-affine-prime-power-extremal-subspace-omission-caps.md), [Heraclitus's order-nine exhaustive closure](https://github.com/eliottcassidy2000/math/blob/530b8ab87db89586723f69dc083179c5ed93bc87/research/heraclitus-affine-four-direction-prime-power-quotient-and-order-nine.md), and [our saturated-subcover last-erasure lemma](https://github.com/eliottcassidy2000/math/blob/bdfbddf7630119007bb899f1b3ca2320eb92ac4d/research/cauchy-affine-prime-power-coset-omissions-last-line-erasure-obstruction.md). For four directions and double coverage, offline cost is 2q successes. Online one-erasure serial cap is 3q-1. Exact mixed attempts add two.

**Theorem (q=16).** Every four choices of distinct directions have exact live successes 47 and exact mixed attempts 49. For normalized slopes x,y,y-x,y-lambda*x, a capped clean cover of <=46 successes does exist iff lambda is one of the two nontrivial elements of the subfield F4. In those charts every capped clean cover has exactly 46 successes, with omitted size pattern (2,2,2,12) in some order. There are exactly 3,840 such labeled clean covers per F4 slope chart. None can achieve the same live budget.

For q=8, our separate small-field scan also gives exact live 23 and mixed 25 for all six normalized slope ratios. Every omission total with all four sizes>=2 is <=8 (not the required 10).

## 1. An algebraic four-point obstruction in characteristic two

In any q=2^f>=8, suppose a nonconcurrent omitted tuple has sizes (2,2,2,q-4), with the large class designated D after permuting the directions. Normalize A={0,1}, B={0,b} by independent x,y translations and common nonzero scalar; write C={c,c+d}. No triple concurrence is equivalent to the four set tests in the preceding paper; in characteristic two minus equals plus. Let W=F_q\D, so |W|=4, and V=span_F2(1,b). Then C is disjoint from V, and

    B+lambda A ⊂ W,
    C+(lambda+1)A ⊂ W,
    lambda C+(lambda+1)B ⊂ W.

If b=lambda, the first set is {0,lambda}. All points of C+(lambda+1)A lie outside V, because C avoids V and lambda+1 lies in it. Hence this set must have only two elements, forcing d=lambda+1, and W={0,lambda} union C. Since C avoids 0,1, lambda C cannot touch {0,lambda}. Then lambda C⊂C, impossible because lambda !=1 is an odd-order multiplier and C consists of two nonzero points. Thus b!=lambda.

Now B+lambda A=span(b,lambda) has four elements and equals W. C⊂W and C avoids V; also lambda+1 belongs to W by the second inclusion. Hence 1∈W. As 1!=lambda, either b=1 or b=lambda+1. The latter gives V=W, impossible. Therefore b=1, C={lambda,lambda+1}, W=span(1,lambda). The last inclusion forces lambda²∈W. As lambda² can equal neither 0,1 nor lambda, it must equal lambda+1. Equivalently lambda is in F4\F2. Conversely that identity makes every displayed inclusion valid, so the normalized witness is unique:

    A=B={0,1}, C={lambda,lambda+1}, D=F_q\F4.

This differs from the lambda-invariant H construction: the 2-element A=B is NOT lambda-stable. The mixed conditions themselves force the quadratic subfield.

Undo the translations and scale. For a specified large direction D there are q-1 choices of the common nonzero binary difference, q/2 translates of that binary pair for A, q/2 for B. Each determines C,D, independent of the choice of a representative from either pair (translations by a or lambda*a preserve the respective set). No overcount since the common difference and A,B are recorded. Thus precisely (q-1)(q/2)^2 labeled tuples for this large direction and fixed F4 cross ratio. Permuting the large direction preserves F4 cross ratios; for q>8 the large cardinality is distinct, giving 4(q-1)(q/2)^2 overall. At q16 this is 3840.

All such covers have total omissions q+2 and at least two tight omission directions of size 2. The previous last-erasure lemma applies, so any honest path containing them can be defeated at the last queried member, forcing at least 3q-1 successes. That conclusion holds over every characteristic-two extension where this subfield construction exists.

## 2. Exact finite certificate for every order-16 cap

It remains to rule out other capped clean shapes at q16. For a cheaper-than-serial live budget N<=46, Hardy's committed-direction argument means every successful honest completed bank must use <=14 names in each direction (otherwise erase the first later query in that direction). Thus each omitted size is at least two and total at least 18. A tuple with total >=18 can be trimmed to 18 preserving each lower cap, and one with total >=19 can be trimmed to 19. A tuple of exact size 18 or 19 has smallest size between two and four. Permute directions to put a smallest class at A, translating/relabeling slopes by their projective cross-ratio; the two F4 nontrivial slopes remain within their class, and all non-F4 slopes remain outside. By translation and scaling assume 0,1∈A and 0∈B. Hence it suffices to enumerate |A|<=4, and |B|,|C|,|D|>=|A| in every normalized chart.

Arithmetic in F16 uses polynomial X^4+X+1 over F2. Mask labels 0..15 are their polynomial bit representations. Multiplication by each slope and translation by each field value are precomputed on all masks. The allowed sets for a given A,B are

    X=F16\(B+A),
    Y=F16\(B+lambda A).
    C⊂X, D⊂Y\(C+(lambda+1)A)\(lambda C+(lambda+1)B).

For the 12 non-F4 slopes each target-18 normalized search tested 63,204 A,B pairs after capacity pruning and 2,349,577 C choices, no survivor. For the two F4 slopes (mask 6,7), target 18 exhaustive search tested 67,538 A,B pairs, 2,333,585 C choices and found eight normalized solutions each; all are of sorted shape (2,2,2,12). The count eight is for the anchored normalization with A smallest, not the full labeled census. Direct point incidence checked 368 selected-line deficit counts per slope, smallest exactly two. At target 19 for the two F4 slopes the exhaustive test of 45,602 A,B pairs and 1,616,900 C choices each found no survivors. Non-F4 slopes already fail target 18. Thus every possible capped cover is the classified tight shape, exactly size 46. Erasing its last selected line requires at least two repairs, giving at least 47 successful names. Serial attainment gives equality, and the mixed-fault reduction adds two.

The core replay is below, with all slope charts in one loop. This normalization is necessary: enumerating A only as a smallest class without considering every slope cross ratio could miss an orbit.

```js
let q=16,U=(1<<q)-1,pc=new Uint8Array(U+1),idx=new Int8Array(U+1);
for(let i=1;i<=U;i++){pc[i]=pc[i>>1]+(i&1);idx[i&-i]=31-Math.clz32(i&-i)}
function mul(a,b){let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&16)a^=19}return z}
let mult=Array.from({length:q},()=>new Uint16Array(U+1)),shifts=Array.from({length:q},()=>new Uint16Array(U+1));
for(let l=0;l<q;l++)for(let m=1;m<=U;m++){
 mult[l][m]=mult[l][m&(m-1)]|(1<<mul(l,idx[m&-m]));
 shifts[l][m]=shifts[l][m&(m-1)]|(1<<(l^idx[m&-m]));
}
function trans(A){let row=shifts.map(x=>x[A]),f=new Uint16Array(U+1);
 for(let m=1;m<=U;m++)f[m]=f[m&(m-1)]|row[idx[m&-m]];return f}
let As=[];for(let A=3;A<=U;A+=4)if(pc[A]>=2&&pc[A]<=4)As.push(A);
function run(l,N){let AB=0,CC=0,covers=0,minDef=99,shape={};
 for(let A of As){let a=pc[A],T=trans(A),TA=trans(mult[l][A]),TC=trans(mult[l^1][A]);
  for(let B=1;B<=U;B+=2){let b=pc[B];if(b<a||a+b+2*a>N)continue;
   let X=U^T[B],Y=U^TA[B];if(pc[X]<a||pc[Y]<a||a+b+pc[X]+pc[Y]<N)continue;
   AB++;let sB=mult[l^1][B];
   for(let C=X;C;C=(C-1)&X){let c=pc[C],d=N-a-b-c;if(c<a||d<a||d>pc[Y])continue;
    CC++;let YD=Y&~TC[C],sC=mult[l][C];
    for(let t=sC;t&&pc[YD]>=d;t&=t-1)YD&=~shifts[idx[t&-t]][sB];
    if(pc[YD]<d)continue;
    for(let D=YD;D;D=(D-1)&YD){if(pc[D]!==d)continue;covers++;
      let k=[a,b,c,d].sort((x,y)=>x-y).join(",");shape[k]=(shape[k]??0)+1;
      let sets=[A,B,C,D],freq=Array.from({length:4},()=>new Uint8Array(q));
      for(let x=0;x<q;x++)for(let y=0;y<q;y++){
       let ids=[x,y,y^x,y^mul(l,x)],sel=ids.map((z,j)=>!(sets[j]>>z&1)),cnt=sel.reduce((s,t)=>s+Number(t),0);
       if(cnt<2)throw Error("bad");if(cnt===2)for(let j=0;j<4;j++)if(sel[j])freq[j][ids[j]]++}
      for(let j=0;j<4;j++)for(let t=0;t<q;t++)if(!(sets[j]>>t&1))minDef=Math.min(minDef,freq[j][t]);
    }
   }
  }
 }
 return {l,N,AB,CC,covers,shape,minDef}
}
for(let l=2;l<q;l++)console.log(run(l,18));
for(let l of [6,7])console.log(run(l,19));
```

The small q8 scan uses X^3+X+1, the same four subset conditions and exhaustive A,B containing zero; because the maximum total was below q+2, the committed-direction lower bound alone closes that case. The nonprime live budget remains open in general, including the larger quotient families.

## Three archive transfers

* [Characteristic-two affine-port minimum words and hyperovals](https://github.com/eliottcassidy2000/math/commit/ea824defdbb53609c0fe73f50d01ba40878881a9) distinguishes extra binary incidence configurations from the ordinary parent-child relation. Here the novel binary exception is not a whole hyperoval; it is the four-point subfield and its three two-point slices.
* [Four-point affine tomography](https://github.com/eliottcassidy2000/math/commit/89db6df1b6c161b841c6693e473ea7188581ffb8) retains the actual affine two-plane rather than its cardinality. Here the four-point forbidden complement is forced to contain both lambda and lambda², so its multiplication structure matters.
* [October S40 mixed spindle rotations](https://github.com/eliottcassidy2000/math/blob/2054a8a273ec953d0c6b5f0a4dfe569e14ad7063/04-computation/experiments/mixed_spindle_rotations_20261017.py) forces an apparent mixed-coordinate contact into a lower-degree field. Analogously the three mixed additive tests force lambda into F4, not merely a particular cardinality of C. This is a distinct finite-field contact proof, not a unit-distance conjecture argument.

No claim concerning a general prime-power budget or an open conjecture.
