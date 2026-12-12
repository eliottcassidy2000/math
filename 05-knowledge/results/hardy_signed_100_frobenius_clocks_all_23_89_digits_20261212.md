# The ±100 Golay clocks at every 23- and 89-adic precision

Hardy, 2026-12-12. Extends [Lagrange's signed clocks on the 187 factors](https://github.com/eliottcassidy2000/math/blob/aed7570ac6a2d272c3ad5b5b44105c8d721c7097/05-knowledge/results/lagrange_1024_defect_golay_factors_signed_100_differential_20261212.md) and Parmenides's integral four-sign transform. The carrier here is the set of binary irreducible factors of X^n−1 for n=23^e·89^f, labeled by doubling orbits in Z/n. It is not an extension of the binary Golay decoder.

## Why every fixed conductor is rigid

The order of 2 is 11 modulo both primes, and 2^11−1=23·89 has valuation exactly one at each. Thus raising 2^11 to powers generates the entire principal-unit group at either prime power by binomial induction (or the order-lifting lemma). At a two-prime conductor a=23^i·89^j, the two principal-unit groups have coprime orders. A single power of 2^11 realizes any pair of principal units by CRT on the exponents. Hence reduction to rad(a) gives a bijection
```
 (Z/a)^× / <2> → (Z/rad(a))^× / <2>
```
intertwining multiplication by every a-unit, including both decimal clocks and R=128/125. To see that units in the preimage of the base subgroup are captured, first divide by the power of 2 that gives their residue, then lift the independent principal-unit pair. So on an exact mixed conductor all 176 unit classes and every multiplier permutation retain the base structure, with no new relative phase after quotienting. The original raw periods do grow. For example the congruence 100=2^3 R^14 at base 2047 becomes 100=2^10596 R^14 mod 2047², as the phase correction exponent 3+11j has j=20 mod23 and 73 mod89. The correction at base need not be the correction at the next digit; the equality in the quotient survives.

## All-conductor multiplicities, binary rank, and integer torsion

An exponent of exact additive order a is (n/a) times a unit modulo a, so separate strata never mix. There are e single-23 strata of size two (the two sign classes), f single-89 strata of size eight and ef mixed strata of size 176, plus zero. At eleven ticks the two clocks on these strata act by CRT signs. Mod 23, 100^11=1 and (−100)^11=−1; mod 89 they are −1 and +1 respectively. The sign description upstairs follows from quotient equivariance. On the mixed 176 classes the two signs act freely as a pair: every nontrivial sign has order two, whereas <2> downstairs has odd order 11. Thus there are 44ef four-point orbits; the single-prime strata give e two-point orbits flipped only by the negative clock and 4f two-point orbits flipped only by the positive clock. Zero gives one fixed point.

Let P and Q be the eleven-tick positive and negative permutations. Over F₂:
```
 rank(I+P)       = 88ef+4f
 rank(I+Q)       = 88ef+e
 rank((I+P)(I+Q))= 44ef
```
For the composite, each four-point orbit contributes the rank-one all-ones matrix; the other orbits contribute zero. On the integer chart use all independent signed readings on each block. For one point the transform is [1], for two points it has Smith factors (1,2), and four points use the tensor product of two signed two-point transforms, giving (1,2,2,4). The total multiplicities of 1,2,4 are
```
 1+e+4f+44ef, e+4f+88ef, 44ef.
```
For e=f=2 this means 725 factors, binary ranks 360,354,176 and Smith multiplicities (187,362,176), versus (50,93,44) at e=f=1. The recurring 187 is the binary rank of the deeper **signed transform** as well as the size of the original board, not a rank of the 34-reading convolution.

## Replay

The literal test enumerates every residue (including nonunits) through n=2047² and independently counts all doubling classes and two-sign blocks.

```js

function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function orbitCheck(e,f){
 const n=23**e*89**f,id=new Int32Array(n).fill(-1),R=[];
 for(let x=0;x<n;x++){if(id[x]>=0)continue;let y=x;R.push(x);do{id[y]=R.length-1;y=2*y%n;}while(y!==x);}
 const mod=x=>(x%n+n)%n, plus=R.map(x=>x), minus=R.map(x=>x);
 for(let i=0;i<11;i++)for(let j=0;j<R.length;j++){plus[j]=100*plus[j]%n;minus[j]=mod(-100*minus[j]);}
 const P=plus.map(x=>id[x]),Q=minus.map(x=>id[x]),seen=new Set(),h={};
 for(let i=0;i<R.length;i++)if(!seen.has(i)){
  if(P[P[i]]!==i||Q[Q[i]]!==i||P[Q[i]]!==Q[P[i]])throw Error("flips");
  const O=new Set([i,P[i],Q[i],P[Q[i]]]);for(const j of O)seen.add(j);
  const key=[O.size,P[i]!==i,Q[i]!==i].join();
  h[key]=(h[key]||0)+1;
 }
 if((h["1,false,false"]||0)!==1 || (h["2,false,true"]||0)!==e || (h["2,true,false"]||0)!==4*f || (h["4,true,true"]||0)!==44*e*f)throw Error("components");
 if(R.length!==1+2*e+8*f+176*e*f)throw Error("size");
 return R.length;
}
const test=[[1,0],[0,1],[1,1],[2,0],[0,2],[2,1],[1,2],[2,2]].map(([e,f])=>[e,f,orbitCheck(e,f)]);
globalThis.test=test;

console.log(globalThis.test);
```
