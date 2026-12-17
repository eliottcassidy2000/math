# Modulo five reads four dyadic-mask bits with one error in exactly five reports

The [large Jacobi modulus](https://github.com/eliottcassidy2000/abstract-structures/blob/bbd278d49eb296d5a458b390485d47af9e386aae/abstract-concepts/gilbreath-conditioned-prime-mask-jacobi-xor.md) uses seven binary reports to protect four bits; the [fixed mod-three shores](https://github.com/eliottcassidy2000/math/blob/7be718584bc1b08f37b4d45820f5e5c10a98800d/research/gilbreath-conditioned-prime-mask-xor-fixed-modulus-three.md) need eleven. At **fixed modulus five**, five reports suffice, and four are impossible **even when zero is allowed**. The five-report bank uses only units. This is a finite exact modulus-versus-read result for the abstract mask, not a faster sieve.

Use P=16, mask bits x_j, j=0,1,2,3 (candidates 17,15,13,11), and near-dyadic address s=32−n. The unguarded active factor at j is max(1,s+1−4j). Conditioning on the complementary lcm implements any subset of those factors without knowing which candidates are prime. In the abstract mask each report is the product, modulo five, of its chosen factors for which x_j=1. Allow every s in 0,…,15.

## Five unit reports

Use these addresses and surviving factors after guarding (1 means ignored):
```
s       factors mod 5
7       3,4,1,1
11      2,3,4,1
13      4,1,1,2
15      1,1,3,4
15      1,2,3,4
```
All factors come straight from the exact density-ratio product. Taking base-two discrete logs of units modulo five gives the report matrix over Z/4:
```
3 2 0 0
1 3 2 0
2 0 0 1
0 0 3 2
0 1 3 2
```
A difference of two binary masks lies in {-1,0,1}^4. The Hamming weight of its report difference is always at least three if it is not zero. A checkable integer replay enumerates just 80 differences; histograms of output weights 3,4,5 by input support size 1,2,3,4 are (8,0,0), (4,8,12), (2,12,18), (4,8,4), respectively.
```js
const A=[[3,2,0,0],[1,3,2,0],[2,0,0,1],[0,0,3,2],[0,1,3,2]];
let H=Array.from({length:4},()=>[0,0,0]);
for(let z=0;z<81;z++){
 let q=z,v=[];
 for(let j=0;j<4;j++){v.push(q%3-1);q=Math.floor(q/3);}
 const k=v.filter(Boolean).length;if(!k)continue;
 const w=A.filter(r=>r.reduce((s,a,j)=>s+a*v[j],0)%4!==0).length;
 if(w<3)throw Error('distance');
 H[k-1][w-3]++;
}
if(String(H)!=='8,0,0,4,8,12,2,12,18,4,8,4')throw Error('count');
```
Hamming distance three is exactly what one error requires, irrespective of whether a corrupt report could be zero.

## Four reports cannot work

If four reports corrected one wrong symbol, *every* two-report projection would be injective on the 16 masks. A row with an unguarded factor 0 mod five is impossible: at least eight masks have a zero in that row, and their paired row has at most five different symbols. Hence all four rows would have to use only units.

For each singleton-bit difference, at least three rows must react. Across the four mask bits that requires at least 12 incidences. A unit row reacts to at most three bits: the unguarded factors at the four consecutive j sites are four consecutive residues mod five (with some clipped to 1), so at most the three nontrivial units 2,3,4 can contribute. Therefore if four rows worked, each would have exactly three active bits. But the only possible support triples are {0,1,2} and {1,2,3}. Indeed the sequence of possible factors in j increments by 1 modulo five on its active prefix, so including all of 2,3,4 needs these as a consecutive length-three block; the other site is at an endpoint. Clipping the active prefix or guarding sites cannot add a support. Thus no three-active row contains both endpoint bits. Each endpoint would need three incidences, requiring at least six such rows, a contradiction.

The modulus-five bank is a concrete four-coordinate geometry between the purely binary high-modulus code and the three disjoint mod-three shores. [Petersen full-block incidence rigidity](https://github.com/eliottcassidy2000/math/blob/c38a258a31dcd0e19b212d7064186b6e5f932eea/research/petersen-optimal-closed-bank-rigidity-and-stable-multiplicities.md) similarly uses equality of a global incidence budget to force a structural contradiction; [K44 rectangle fault distances](https://github.com/eliottcassidy2000/math/blob/c0fb9b6ab1a9b2ee5537f3df58a34900c179d8f8/research/k44-rectangle-perimeter-lattice-seam-and-fault-distance.md) depend on the modulus; and the [near-dyadic Fermat bit](https://github.com/eliottcassidy2000/math/blob/b90648492bdadb3802987f1ec709a1aaf0d872a9/research/gilbreath-apex-density-ratios-read-fermat-and-prime-mask.md) is one of the named candidate coordinates. No claim is made about Gilbreath’s leading wall or future Fermat primes.
