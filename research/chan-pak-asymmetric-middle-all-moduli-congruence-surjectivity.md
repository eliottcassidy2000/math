# Every admissible congruence class contains a strong tournament path count

For every positive modulus N and every a for which the class a mod N contains an odd integer, there is a **strong tournament** with full Hamiltonian-path count congruent to a mod N. This extends [the dyadic construction](https://github.com/eliottcassidy2000/math/blob/3e37afd7104f2c48052e97b1bc971afae4e8dd0b/research/chan-pak-asymmetric-middle-gluing-and-marked-three-count-recursion.md), using the same asymmetric gluing, and it also handles simultaneous odd and dyadic requirements. It is not exact integer coverage.

## Odd steering, preserving the dyadic count

Write N=2^r M, M odd. Use the marked counts (h,k,e) from the earlier note. A guard is D^L with L a positive multiple of the order of 2 modulo M and L≥r (when M=1 take any L≥max(1,r)). It kills e, makes k a multiple of 2^r, and leaves h unchanged and k unchanged modulo M. Working on the e=0 state and tracking the first two coordinates mod M, D and guarded C give respectively the matrices
```
D = [[1,0],[0,2]],   A = [[1,2],[2,2]].
```
For the latter put a guard before and after C. Include a guard at the start and immediately before the final B. Then every change of h by 2k is zero mod 2^r. Both matrices are invertible mod M, so inverse letters can be realized by positive powers in the finite matrix group. The final B makes the output strong whenever the old mark reaches the whole board, and resets k=h exactly.

In rational matrices let d=D^(-1), a=A^(-1), with products written in matrix order. The exact word
```
P = D D a D A A d a = [[−2, 9/2],[0,−2]]
```
gives DPD^(-1)P^(-1)=[[1,9/8],[0,1]]. Transposition reverses words and fixes A,D, so its lower triangular transpose is available too. Powers therefore give all elementary shears by parameters in 9·(Z/MZ).

Suppose the initial pair (h,k) is primitive modulo M, meaning it is not simultaneously zero modulo any prime divisor of M. If 3|M, first work modulo 9: A,D act transitively on the 72 primitive pairs modulo 9. For a desired final residue a, use some word sending the current pair modulo 9 to (a−2,1). This small exact check is reproduced below; even when 3 divides M only once, a primitive pair lifts to a primitive pair modulo 9 and the chosen word still works after reduction. If 3∤M there is no mod-9 constraint. Next use a lower shear by a multiple of 9 to make k a unit at every prime divisor p≠3: if h=0 mod p then k is already a unit; otherwise choose the shear parameter to avoid the single forbidden value mod p, simultaneously by CRT. This leaves the required mod-9 pair unchanged when relevant. Finally use an upper shear by a multiple of 9 so h+2k equals a mod M. Since k is a unit, this is solvable: the only restriction is the already correct residue of h+2k modulo gcd(9,M). Apply the guarded B. We have steered h mod M without changing h mod 2^r, and the new mark has k=h.

```js
const N=9, Q=[[1,2]], S=new Set(["1,2"]);
for(let i=0;i<Q.length;i++){
 const [h,k]=Q[i];
 for(const v of [[h,2*k%N],[(h+2*k)%N,(2*h+2*k)%N]]){
   if(!S.has(v.join())){S.add(v.join());Q.push(v)}
 }
}
if(S.size!==72||Q.some(([h,k])=>h%3===0&&k%3===0))throw Error("mod 9");
```

## Combining both requirements without losing primitivity

From the singleton, the words BC, DDBC, DC, DBC give respectively (h,k)=(9,11),(27,35),(5,6),(15,19) with h≡1,3,5,7 mod 8. All pairs are primitive over every odd modulus. Choose the appropriate word, then use the guarded steering above to fix the desired odd residue, ending in the reset state k=h. If r≤3 this completes the construction.

To toggle bit j≥3 without changing the residue mod M, construct a **scalar word** first on state (1,1,1). The word D^(j−1)C produces (h,k)=(1+2^j,2+2^j), a primitive pair because these are consecutive. Apply guarded steering with target 1 mod M, retaining the dyadic h exactly modulo 2^r, and ending with B. Thus this positive word multiplies any reset state by a scalar m_j≡1+2^j mod 2^r and m_j≡1 mod M. Indeed the first D kills e, and all the operations are homogeneous linear maps on the three counts, so when applied to (h,h,e) the rest of the word scales by h. Traverse j=3,…,r−1 and use the scalar word exactly when that bit needs flipping. It preserves lower bits and the already correct odd residue. The marked reachability invariant of B,C,D proves the final tournament is strong.

The construction proves no finite congruence filter on H alone distinguishes any of the Chan–Pak gaps from realizable counts. The words only steer residues, and can produce counts much larger than a. This does not bound the largest exceptional integer.

Archive parallels: [the finite automorphism loop retract](https://github.com/eliottcassidy2000/math/blob/3e0623e56f136ff0f37728b4561f2cfc7c8fe65a/research/collatz-automorphism-loop-stable-retract-and-affine-obstructions.md) emphasizes that a reversible quotient does not make the original maps reversible; [the guarded Zeckendorf compiler](https://github.com/eliottcassidy2000/math/commit/fff9930459e1c9ab223e63611e0635954f6c2209) suggests separating two registers before transporting them; [the nested-mirror dyadic clock](https://github.com/eliottcassidy2000/math/blob/37c00fc719d0d4eb12cd15b468c2d913f88102e5/research/gauss-chan-pak-odd-nested-all-dyadic-residues.md) provides a different dyadic-only construction with fixed literal mirror count.
