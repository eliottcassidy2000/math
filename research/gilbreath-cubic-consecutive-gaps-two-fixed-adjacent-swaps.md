# Two fixed adjacent swaps clear the cubic consecutive-gap defect

For cubic binomial first jets at centers 0,D,2D+1, the [cyclic Smith calculation](https://github.com/eliottcassidy2000/math/blob/2504f1527447ae4c9730e158e071c074077090ff/research/gilbreath-three-slab-cubic-newton-smith-cleanup.md) leaves an abstract generator, and the [eight-flip result](https://github.com/eliottcassidy2000/math/blob/08451b3b896b2643dbd314cd86162c73554cad95/research/gilbreath-consecutive-gap-smith-physical-eight-flip-generator.md) gives one generator using two other slabs. If it is acceptable to have *two* generators, the same first slab suffices for every D: reserve the disjoint adjacent exchanges **2→3 and 4→5**. They use four physical positions. They span the missing quotient over the integers, not with one use each. For D≥6 these slots are separate from the other centers' adjacent exchanges and can also coexist with 0→1.

An adjacent exchange starting at x has first-jet column E(x)=(1,x,binom(x,2)). For the three-center bank plus E(2), the remaining index is exactly
```
3^[D=2 mod 3] · 5^[D=2 mod 5].
```
So in exactly 8/15 of spacings the *single* swap 2→3 already generates the defect. In the remaining cases E(4) always finishes it.

**Proof.** The three-column determinant at a,b,c is (b−a)(c−a)(c−b)/2. The initial index is D(D+1)(2D+1)/2. Two of the new minors, up to sign, are D(D−2) and (2D+1)(2D−1). The odd primes dividing the initial index occur in exactly one of D,D+1,2D+1. If they divide D, the second minor clears them; if they divide D+1, the first can retain only 3; if they divide 2D+1, the first can retain only 5. At the exceptional congruences all four minors are divisible by the indicated prime, since the augmented columns use only two residues modulo that prime. The valuations are exactly one: min(v3(D+1),v3(D−2))=1 in the 3-case; min(v5(2D+1),v5(D−2))=1 in the 5-case. For the 2-part, D≡1,2 mod 4 already makes the initial index odd. When D≡0 mod 4 the minor on 0,2D+1,2 is odd; when D≡3 mod 4 the minor on 0,D,2 is odd. Finally E(0),E(2),E(4) alone have determinant 8, which clears the surviving odd factor(s).

No **one fixed adjacent exchange** works for all large D. For offset s other than 0,−1, choose any odd prime dividing 2s+1 and take 2D+1≡0 mod that prime. Then s≡D and the augmented first-jet bank still has just two residues there. Offset 0 is already a center; offset −1 fails whenever D≡−1 modulo an odd prime. Thus the two-swap count is sharp under the fixed-address condition. Changing the swap with D or allowing a more complicated single stencil is a different budget.

```js
const g=(a,b)=>b?g(b,a%b):Math.abs(a);
const det=(a,b,c)=>(b-a)*(c-a)*(c-b)/2;
function index(A){let t=0;for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)
 for(let k=j+1;k<A.length;k++)t=g(t,det(A[i],A[j],A[k]));return t;}
for(let D=1;D<=4000;D++){
 const A=[0,D,2*D+1],want=(D%3===2?3:1)*(D%5===2?5:1);
 if(index([...A,2])!==want||index([...A,2,4])!==1)throw [D,want];
}
```

This supplies fixed distinct addresses for a physical sign test but does not bound the coefficients of an arbitrary integer correction.
