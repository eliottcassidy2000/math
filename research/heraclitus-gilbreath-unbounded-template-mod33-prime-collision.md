# A whole modulus family behind the six-gap unsigned Gilbreath collision

The [mod-8 and mod-12 actual-prime examples](https://github.com/eliottcassidy2000/math/blob/5dfdeb02cd1acda4cf42b22d13eb54527762200c/research/gilbreath-prime-half-gap-edit-full-residue-collision.md) distinguish an unsigned first left zero from even a complete modular triangle. The modulus-eight example is one member of an all-modulus symbolic family, with a new **modulus 33** actual-prime instance.

Use base (3,4,2,3,3,4). For any integer m≥1 set A=(3,4+m,2,3,3,4) and B=(3,4,2,3,3,4+m). These have identical span and multiset. The two unsigned difference triangles have rows:
```
depth     A                         B
1         m+1,m+2,1,0,1             1,2,1,0,m+1
2         1,m+1,1,1                 1,1,1,m+1
3         m,m,0                     0,0,m
4         0,m                       0,m
5         m                         m
```
Consequently every corresponding entry is congruent modulo m and the first left zeros are at depths 4 and 3. The late edited index 5 is outside both cones. The common whole-triangle modulus is **exactly m**: the difference between the second entries of the original tape is m.

## Actual prime windows

The template with m=33 has the following consecutive-prime certificates; the base also occurs with no edit.
```
base: 12473 12479 12487 12491 12497 12503 12511
A:    101544917 101544923 101544997 101545001 101545007 101545013 101545021
B:    76063913 76063919 76063927 76063931 76063937 76063943 76064017
```
The A and B spans are both 104. Other verified moduli in this template include 21 and 23. This is an exhibited obstruction, not a maximum across arbitrary shapes or larger windows.

## Exact wheel screen and what remains

The prime-offset sets are A': (0,6,14+2m,18+2m,24+2m,30+2m,38+2m) and B': (0,6,14,18,24,30,38+2m). Both are admissible precisely when m≠1 mod 3 and m≠2 mod 5. For modulus 3, B's first six offsets leave just residue 1 unfilled; the last fills it iff m≡1. The two-element set of tail residues in A together with its first two zeros cannot fill all three unless those residues are 1 and 2, which again needs m≡1. For modulus 5, B's first six leave just 2, filled iff m≡2; A's first two occupy 0 and 1. Its tail residues before translation are {4,3,4,0,3}, just three distinct residues, so adding {0,1} fills the wheel only if the translated set is {2,3,4}, which occurs iff m≡2. Parity is automatic. Modulo 7, both offset sets have a repeated pair regardless of m (24 and 38 in A are shifted together, while 0 and 14 in B are unshifted). Larger primes cannot be covered by seven offsets. The base is admissible as m=0.

This screen is necessary for windows starting above 7, not sufficient unconditionally. For each fixed admissible m the prime-tuple conjecture would give actual occurrences of all three tapes. To insist on *consecutiveness*, assign every omitted even offset its own fresh prime larger than the span, combine those divisibility marks by CRT, and apply the prime-tuple conjecture to the displayed offsets in that progression. The required forms are coprime to the marking primes and retain their original admissibility at all other primes. Odd offsets between large odd endpoints are automatically composite. Thus arbitrarily large moduli are conditionally realized (e.g. consider m divisible by 15). No conclusion about the prime-2 boundary or an unconditional unbounded-modulus claim follows.

```js
const P=[[12473,12479,12487,12491,12497,12503,12511],
[101544917,101544923,101544997,101545001,101545007,101545013,101545021],
[76063913,76063919,76063927,76063931,76063937,76063943,76064017]];
const prime=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true;};
const tapes=P.map(p=>{if(Array.from({length:p.at(-1)-p[0]+1},(_,i)=>i+p[0]).filter(prime).join()!==p.join())throw Error("prime window");return p.slice(1).map((v,i)=>(v-p[i])/2);});
const tri=a=>{const out=[a];while(a.length>1){a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));out.push(a);}return out;};
const [A,B]=tapes.slice(1).map(tri);
if(A.some((r,d)=>r.some((v,j)=>(v-B[d][j])%33!==0))||A.findIndex(r=>r[0]===0)!==4||B.findIndex(r=>r[0]===0)!==3)throw Error("triangle");
console.log(tapes);
```
