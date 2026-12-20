# Outside columns on the seven-query spine are a local Fano test

The [two-lie penultimate gate](https://github.com/eliottcassidy2000/math/blob/9a4f65bc8785e48e831f0c6465bd7125816bdcf6/research/shannon-gilbreath-pascal-two-lies-full-eight-spares-penultimate-gate.md) starts from 13 marked Hamming banks up to coordinate permutations. Its 11,187 admissible eight-outsider multisets have a simple description and an exact formula at every outsider count s:

    7 C(s+4,4) + 6 C(s+5,5).

For each bank C:F2^4→F2^7, the permitted columns always include exactly the five codewords C(0),C(e1),…,C(e4). Seven of the thirteen banks have no others. The remaining six have one extra column C(u)+e_i, described by a local Fano rule below. After the one-column test, **every** multiset of the permitted types is valid; there is no two- or three-outsider compatibility surcharge.

## The local rule

The perfect Hamming code gives a unique representation of every putative outsider column as C(u)+e_i (allow i=none). A bad alternative turning on only that outsider is allowed to retain at most two original ones; relative to the marked reference, its named deletion set x has weight ≥2. When wt(u)≥2, take x=u to violate distance three. Thus u is zero or a named singleton. For zero offset the other x give nonzero codewords with weight ≥3, so all five baseline types are valid.

When i is a real coordinate, a difference codeword can drop below three only if it has weight three and contains i. Weight-three Hamming words are the lines in the Fano plane of the seven syndrome columns. Therefore the extra column is legal exactly if the three named messages z at lines through i all satisfy wt(u+z)≤1. This is the explicitly marked rule: all three line messages lie in the one-ball about u. It is not only a count of Fano lines.

For multiple outsiders take their column sum. With two active outsiders the deletion set has weight ≥3; with three it has weight 4. If all columns are baseline types, the sum is C(v) with wt(v) at most the number of outsiders, hence cannot cancel a legal deletion set. If the extra column occurs twice its offset cancels and the same argument applies. The remaining finite cases (one or three copies giving an odd offset) are covered by the short bank audit below. Four or more outsiders cannot occur in a bad word of weight ≤3. This explains why admissibility is independent of s even when the full penultimate no-go analysis prices labelled masks.

## Small replay and counts

Take the 13 distinct B representatives from the linked code. Replace its column-multiset search with:
```js
const pop=x=>x?1+pop(x&(x-1)):0;
let counts={5:0,6:0};
for(const B of banks){
 const C=Array.from({length:16},(_,x)=>B.reduce((v,q,i)=>v|((pop(q&x)%2)<<i),0));
 const valid=(v,k)=>C.every((c,x)=>pop(x)<=k||pop(c^v)>=3);
 const V=[0,1,2,4,8].map(x=>C[x]);
 for(const u of [0,1,2,4,8])for(let i=0;i<7;i++){
  const f=1<<i;
  const byLines=C.every((c,z)=>pop(c)!==3||!(c&f)||pop(u^z)<=1);
  const v=C[u]^f;
  if(byLines!==valid(v,1))throw Error("local Fano rule");
  if(byLines)V.push(v);
 }
 if(V.length<5||V.length>6)throw Error("outsider types");
 for(let a=0;a<V.length;a++)for(let b=a;b<V.length;b++){
  if(!valid(V[a]^V[b],2))throw Error("pair surcharge");
  for(let c=b;c<V.length;c++)if(!valid(V[a]^V[b]^V[c],3))throw Error("triple surcharge");
 }
 counts[V.length]++;
}
if(counts[5]!==7||counts[6]!==6)throw Error("type counts");
```
A multiset of s outsiders from f types contributes C(s+f−1,f−1), giving the stated formula and 11187 at s=8. This counts admissible honest spines, not winning strategies; the terminal and penultimate gates still act on the labelled physical query inventory. It applies to arbitrary pooled linear queries via the invertible Pascal transform.
