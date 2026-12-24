# The first six-run renewal program outside the existing phase cutoff has 42 variable letters

Continues [the five-run Tschakaloff/rank obstruction](https://github.com/eliottcassidy2000/each-problem/commit/7d1ed187d1333760be5cc61199b4ac7c486c7b88), [renewing pair machine](https://github.com/eliottcassidy2000/each-problem/commit/19626e9c4f0cb7b3759a4b79231cf9b51fb379ff), and [summable debt](https://github.com/eliottcassidy2000/each-problem/commit/d5666f808225a7807fb5ae804307c6d93bc99a4a). This is a candidate grammar with a finite physical realization of every prefix; it is not a construction of an infinite ordinary positive source.

## A six-phase program with no parallel response directions

On renewal letter E let a_E=9*3^weight(E), b_E=(16,18,16,18,15,15,13,9) in binary order; the actual registers obey 128u'=a_E u-b_E, 128H'=a_E H+5. Their fixed points are z_E=(-b_E,5)/(128-a_E).

For circuit index m>=1 take the following pure growing runs in order:
    111^(19m), 001^m, 011^m, 111^(19m), 101^m, 110^m.
The six wrap-adjacent fixed-point differences, each multiplied by its two coordinate denominators, are
    (2979,-1080), (-972,270), (-2493,810),
    (2148,-810), (94,0), (-1918,810).
Every pair has nonzero determinant. The six distinct suffix-slope classes therefore have no coefficient cancellation and no rational linear functional can kill two at once: it can reduce six phases to five, not four. The variable-run totals are P=294 bit steps and A=205 odd steps, giving gamma=1-294 log2/(205 log3)=0.0951544... > (11-sqrt101)/10. Thus the cited five-phase independence threshold after rank reduction does not apply. This does not show rationality of the resulting 2-adic seed.

In fact 42 is the minimum variable-letter total within the six-run pure model that escapes this exact parallel-chord/rank argument and the known gamma criterion. Three or more 111 runs among six nonzero cyclic differences must have a single-letter separator between two of them; the two corresponding chords are parallel, allowing the rank argument to reduce to four phases. With two 111 runs and no parallel chord, their four neighbor letters must be distinct, so at most three are weight2 and at least one is weight<=1. Consequently the deficiency of the total odd-step coefficient from 5 times total letter count is at least 5. If just one 111 occurs, at least two of the other five runs have weight<=1; otherwise four weight2 runs in a five-letter path have two horizontal chords, which are parallel because all weight2 fixed points have the same H-coordinate. Deficiency is then >=7. Extra contracting multiplicity never decreases either deficiency. For total L<=41, gamma<=1-7L log2/((5L-5)log3)<=0.094616, strictly below (11-sqrt101)/10. Zero 111 letters cannot expand. The displayed 42-letter coefficients have deficiency exactly5, meet the nonparallel condition, and pass beyond this threshold. The minimization is only for evading these existing sufficient exclusion tests, not for a genuine counterexample.

## Summable positive-gap growth debt (uniform <1)

Each half-circuit consists of 19m copies of the expanding letter 111 followed by two contracting runs of length m. Their net products are respectively (3^102/2^147)^m and (3^103/2^147)^m, both greater than 16^m. Within a half, the partial products first increase, then decrease to a value still >16^m. Let G_i be the cumulative product of all letter slopes from the beginning to i. The exact negative-intercept debt is sum_i b_i/(128G_i). For half-circuit number h, its starting product is at least 16^(h-1), its ending product at least16^h; m<=h. Expansion slope r=243/128 and intercept b=9 give total expansion debt at most 9/(128(r-1))*sum_{h>=1}16^(-(h-1)) = (9/115)*(16/15). The contraction tails have at most 2h letters with b<=18 and G_i>=16^h, contributing at most (36/128)*sum h/16^h=(36/128)*(16/225). Total <1. Thus if the compatible infinite 2-adic gap address were an ordinary integer u0>=1, every subsequent gap would be positive, and the height-debt obstruction would not stop it.

The run lengths grow linearly and successive circuit lengths have ratio ->1, so the [single-run exponential growth fence](https://github.com/eliottcassidy2000/each-problem/commit/03eb434f2edf0e55822ad3f0c416cb395543b57b) also does not address this construction. Both remaining issues are about the actual same finite source, not the trend of formal multipliers.

## Exact finite physical source construction

The gap-only letter inverse of u'=a_E floor(u/128)+b'_E on its named residue r_E is obtained modulo powers of128 by inverting the odd a_E. For a full finite word of L letters there is exactly one allowed u mod128^L. Similarly the concatenated actual first parity word 00 E 11 fixes x mod2^(7L). Choose positive lifts; if required also choose x in its class modulo3 so that H=(x+36u+4)/12 is initially integral (possible because the parity modulus is prime to3). Then literal x and y=x+32u+3 realize the whole finite renewal word. The construction does not give a bounded common x,u as the number of circuits grows.

For one through four full circuits the direct BigInt replay gives:
| circuits | letters | chosen x bit length (H integral) | u representative bit length | final u bit length |
|---:|---:|---:|---:|---:|
|1|42|296|294|325|
|2|126|883|882|975|
|3|252|1765|1764|1950|
|4|420|2939|2940|3250|

For reproducibility:
```js
let rows=[[16,9,1,96],[86,27,18,112],[48,27,10,72],[114,81,72,120],[29,27,6,116],[95,81,60,36],[125,81,79,108],[19,243,36,124]];
let ids=[7,1,3,7,5,6],ks=[19,1,1,19,1,1];
function inv(a,m){let [r,s,x,y]=[a,m,1n,0n];while(s){let q=r/s;[r,s]=[s,r-q*s];[x,y]=[y,x-q*y]}return(x%m+m)%m}
const T=x=>x&1n?(3n*x+1n)/2n:x/2n;
for(let N=1;N<=4;N++){
 let E=[];for(let m=1;m<=N;m++)for(let i=0;i<6;i++)for(let j=0;j<ks[i]*m;j++)E.push(ids[i]);
 let u=0n,mod=1n;
 for(let j=E.length-1;j>=0;j--){let [r,A,b]=rows[E[j]].map(BigInt),t=mod===1n?0n:((u-b)*inv(A,mod)%mod+mod)%mod;u=r+128n*t;mod*=128n}
 let w=E.map(e=>"00"+e.toString(2).padStart(3,"0")+"11").join(""),C=0n,A=1n;
 for(let i=0;i<w.length;i++){let e=BigInt(w[i]);C=3n**e*C+e*2n**BigInt(i);A*=3n**e}
 let x=(-C*inv(A,mod)%mod+mod)%mod;while((x+36n*u+4n)%12n!==0n)x+=mod;
 let a=x,b=x+32n*u+3n,v=u;
 for(let e of E){let [r,AA,bb,res]=rows[e].map(BigInt);if(a%128n!==res||v%128n!==r)throw Error("precondition");
  for(let j=0;j<7;j++){a=T(a);b=T(b)}
  v=AA*(v/128n)+bb;if(b-a!==32n*v+3n||a<=0n||v<=0n)throw Error("postcondition");
 }
 console.log(E.length,x.toString(2).length,u.toString(2).length,v.toString(2).length)
}
```

Archive lenses: [prime-exponent registers](https://github.com/eliottcassidy2000/math/commit/cd2be2de34ac23d8435848b09ad6ff0871e46eb0), [three-strand Pascal/Baer chart](https://github.com/eliottcassidy2000/math/commit/213abb58b3d710bbc6766e0fc6f3518c33cc74aa), [fixed-scale block gluing](https://github.com/eliottcassidy2000/math/commit/444d973236074a9ca44879f567fb2a388061ed39), and [nested nonabsorbing gates](https://github.com/eliottcassidy2000/math/blob/c9e00274a8976c24b146286856780b515ac03da2/research/ramanujan-collatz-nested-minus-basin-gates-third-cycle-and-loop-fence.md). The 42 here is an exact boundary of one proof model, not a numerological connection to every other 42. Next: a stronger simultaneous approximation theorem or a genuine source certificate is needed; so far the actual integers chosen for different finite prefixes grow. No Collatz counterexample, divergence proof, or universal-machine assertion.
