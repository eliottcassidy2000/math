# A repeatable marked Chan–Pak fan, and its exact ternary correction

Extend [the persistent three-port fan](https://github.com/eliottcassidy2000/math/blob/982aa4ff7dd88790aaad96ab0bf1cd4edc1aa95c/session197/shared-three-port-fan/PROOF.md), where a fixed +4 gate works once but fails on literal repetition. Retain the same three old ports and repeat exactly that physical gate, without changing the old chain length m≥1. Every newborn w loses only to core vertices 1 and 4 and beats every other old vertex. All newborns form a transitive chain in reverse creation order. Their incidences with the old five-vertex core are identical. The new vertices beat the outer fan, so the fan identity continues to hold. This is an all-order correction to the gate, not a universal radix grammar.

After j≥0 gate applications, let H_j be the fan count and q=2^m. Its exact value is
```
H_j = (13+18q)·0^j_* + (43+54q)·1^j_* + (39+45q)·2^j_* + (8+8q)·3^j_*,
```
where k^j_* is the number of onto maps from a j-element set to k labeled slots, with 0^0_*=1 and 0^j_*=0 for j>0. In particular, for j≥1,
```
H_j = (8+8q)3^j + (15+21q)2^j − (11+12q).
H_(j+1) − 3H_j = −(15+21q)2^j + (22+24q),   j≥1.
```
The first extension is indeed H_1=3H_0+4, but every subsequent extension pays a strictly negative carry whose magnitude grows. At m=1 this gives 49,151,409 as before, and now determines all later rungs. The doubled and constant registers are the exact data that the first scalar output discards.

**Proof.** Delete the newborn chain from a core Hamilton path, leaving a permutation of the original five vertices. At each of its six gaps mark whether a nonempty newborn run was there. Test two original vertices directly if the gap is empty; when populated, an original predecessor must be 1 or 4, and an original successor must be outside {1,4}. The same rule works for the rooted ordered two-path covers with possibly empty first slot; the second slot is nonempty and starts at old vertex 2, so it cannot have a newborn run in its initial gap. Once the populated gaps are chosen, each newborn chooses one gap, every populated gap must be hit, and the order within a gap is forced. Enumerating only the old permutations and marked gap sets gives the numbers of templates, listed by number of populated gaps k:
```
k    core Hamilton paths     rooted ordered covers
0          13                         18
1          43                         54
2          39                         45
3           8                          8
```
No other k is possible: an occupied gap must use one of the two distinguished predecessors or the initial gap of the first slot. The fan identity is H=h+qR. This yields the claimed formula by inclusion-exclusion for onto maps. All graphs in the family are strong, since the original core is strong, each newborn has in- and out-neighbors there, and the original fan returns through vertex 2.

```js
const C=[26,16,3,6,12];
function perm(A){if(!A.length)return [[]];return A.flatMap(v=>perm(A.filter(x=>x!==v)).map(w=>[v,...w]));}
function counts(){let H=Array(6).fill(0),R=H.slice();const all=perm([0,1,2,3,4]);function valid(P,m){for(let i=0;i<=P.length;i++){let s=(m>>i)&1;if(s){if(i>0&&!(18>>P[i-1]&1))return false;if(i<P.length&&(18>>P[i]&1))return false;}else if(i>0&&i<P.length&&!(C[P[i-1]]>>P[i]&1))return false;}return true;}
const pop=x=>x.toString(2).replaceAll('0','').length;for(let P of all){for(let z=0;z<64;z++)if(valid(P,z))H[pop(z)]++;for(let k=0;k<5;k++){let U=P.slice(0,k),V=P.slice(k);if(V[0]!==2)continue;for(let u=0;u<1<<(U.length+1);u++)if(valid(U,u))for(let v=0;v<1<<(V.length+1);v+=2)if(valid(V,v))R[pop(u)+pop(v)]++;}}return {H,R};}
const {H,R}=counts();
if(String(H)!=="13,43,39,8,0,0"||String(R)!=="18,54,45,8,0,0")throw Error("template count");
```
This identifies a closed three-mode count register for one persistent word. To obtain a Chan–Pak radix proof one would still need a physical word that cancels or transports the growing carry while maintaining a returning interface. No such word is asserted here.
