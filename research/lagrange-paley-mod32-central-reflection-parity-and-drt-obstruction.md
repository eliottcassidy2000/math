# Paley mod-32 parity for every centrally symmetric frame

[The canonical extension-cell reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/4609467960d7b0b74994b4f308c0266875737d1a/abstract-concepts/paley-mod32-one-canonical-tournament-cell.md) asks for the parity of the number N of exterior vertices with one specific arc pattern from four anchors. I prove that parity for every frame of the form {c−u,c+u,c−v,c+v}, with the four anchors distinct, over any odd prime-power field q≡3 mod 4. This proves the affine mod-32 predictor on those frames, not on arbitrary frames. In the other direction I exhibit a doubly regular tournament of prime order **31** violating the same canonical parity: degree and common-neighbor parameters alone are not a proof of the general Paley assertion.

## Reflection and its only possible exceptional point

Let ρ(x)=2c−x. It reverses every Paley arc, so the anchored tournament must be transitive or of the strong type with degrees (1,1,2,2); the source-plus-cycle and sink-plus-cycle types are not self-converse. Let M be the set of anchors that must point to the exterior vertex for the canonical pattern.

- In the transitive case M is the set of even-outdegree anchors. Reflection takes degree r to 3−r, and therefore takes M to its complement.
- In the strong case write H→H' for the two degree-two anchors and L for the degree-one anchor H beats. Write R for the other degree-one anchor. The arcs are H→H', H→L, H'→L, H'→R, L→R, R→H. The only low anchor that beats a high one is R; an anti-automorphism must take H to R, R to H, H' to L, and L to H'. So again M={H,L} goes to its complement.

It follows that reflection preserves the chosen extension cell, because it both reverses all arcs and exchanges the two groups of anchors. Every exterior point other than c is paired. In either of the two reflected anchor pairs, the winner has character χ(2) toward the center: the character of its difference to the center is χ(2) times that of the difference to the other anchor, and the latter is +1. The loser has the opposite character.

In a transitive frame the two pair winners have degrees 3 and 2, so the canonical pattern requires distinct signs at the two winners. The center has the same sign at both and does not count. In the strong case the pair winners are R and H', both outside M. The center belongs to the cell exactly when χ(2)=−1, equivalently q≡3 mod 8. Thus N is even in the transitive case and has the conjectured parity in the strong case.

## How many frames are covered?

A four-set of this form has a unique center: two center reflections would give invariance under a nonzero translation, whose odd prime order cannot divide four. Thus the number is q·binom((q−1)/2,2), exactly a fraction **3/(q−2)** of all unordered four-sets when q≥7.

For a given center, translate it to zero and write u,v for the winners in the two pairs, so χ(u)=χ(v)=−χ(2). The frame is transitive exactly when χ(u+v)=−1: inspect the four cross arcs, which are determined by χ(v−u) and χ(v+u). Equivalently χ(1+r)=χ(2) for r=v/u a square other than 0,1. Over these r the sum of χ(1+r) is −1−χ(2), using the elementary quadratic sum Σ_r χ(r(r+1))=−1. Dividing the resulting ordered count by two gives the per-center counts

    transitive: (q−1)(q−5−2χ(2))/16,
    strong:     (q−1)(q−1+2χ(2))/16.

## Same tournament parameters are not enough

Take the order-four skew Hadamard matrix with rows (1,1,1,1), (−1,1,1,−1), (−1,−1,1,1), (−1,1,−1,1). Apply three iterations of

    H -> [[H,H], [−Hᵀ,Hᵀ]].

The resulting matrix of order 32 is skew Hadamard by block multiplication. Conjugate by the diagonal of first-row signs and delete row and column zero. Orient an arc where the off-diagonal sign is positive. The resulting 31-vertex tournament has every outdegree 15 and every pair has seven common outneighbors, as in Paley(31). Yet in the transitive frame (0,9,10,15) of this tournament (vertices numbered from zero after deletion), the degrees are (1,0,2,3) and the canonical pattern is realized by exactly **22,23,27**, an odd number. Thus a proof using only the common doubly regular tournament parameters, without arithmetic or additional structure, cannot establish the Paley assertion. This is not a counterexample in the actual Paley tournament.

~~~js
function doub(H){const n=H.length;return Array.from({length:2*n},(_,i)=>Array.from({length:2*n},(_,j)=>i<n?H[i][j%n]:(j<n?-1:1)*H[j%n][i-n]));}
function tour(H){const n=H.length;return Array.from({length:n-1},(_,i)=>Array.from({length:n-1},(_,j)=>i!==j&&H[0][i+1]*H[i+1][j+1]*H[0][j+1]===1?1:0));}
const H=[[1,1,1,1],[-1,1,1,-1],[-1,-1,1,1],[-1,1,-1,1]];
const A=tour(doub(doub(doub(H))));
for(let i=0;i<31;i++){
 if(A[i].reduce((a,b)=>a+b,0)!==15)throw Error("degree");
 for(let j=i+1;j<31;j++)if(A[i][j]+A[j][i]!==1||
    A[i].reduce((a,b,k)=>a+b*A[j][k],0)!==7)throw Error("common");
}
const S=[0,9,10,15],d=S.map(i=>S.reduce((a,j)=>a+A[i][j],0));
const W=A.flatMap((_,x)=>!S.includes(x)&&S.every((i,j)=>A[i][x]===+(d[j]%2===0))?[x]:[]);
if(String(d)!=="1,0,2,3"||String(W)!=="22,23,27")throw Error("parity witness");
~~~

The main unresolved step is to replace central reflection on the remaining fraction of frames, or to find a non-reflection parity argument specific to the Paley character.
