# Third two-palette level: full rigidity classification, with one exceptional order-seven board
2026-12-22. Extend [the third-largest value theorem](https://github.com/eliottcassidy2000/math/commit/5914ed1d8278c66c12639ed67a2d8504d7a5c8da) and [Riemann's classified runner-up](https://github.com/eliottcassidy2000/math/commit/2fffa87750351eb945216e671c2fbf3aa3a008fa).

**Theorem.** For n≥8 every strong tournament with the third-largest two-address palette count Q_n=3·2^(n−4) is obtained from a cyclic triangle by replacing one shore by an ordered sum of n−5 singletons and one directed triangle. There are exactly n−4 isomorphism types, indexed by the position of that inner triangle. At n=7 these three types occur plus exactly one extra isomorphism class; the exceptional class cannot persist by a zero-loss extension. The statement concerns the two-palette statistic, not Hamiltonian-path extrema.

## 1. An opposite-only marked pair rigidly identifies the book
Suppose strong U on m vertices has F(U)=3·2^(m−4), and some pair a,b is opposite in every valid palette. Under opposite anchors, every cyclic triangle not containing both anchors forbids one quarter of the free assignments. Two distinct nonbook triangles have distinct forbidden sets (different essential free variables, or opposite anchored bits), so if two exist the count is strictly below 3·2^(m−4). If none exists then U is the global maximizer book and it has one valid equal-anchor palette. Thus exactly one extra triangle tau exists.

Every nonbook vertex (one which does not create a cyclic triangle with a,b) must occur in tau, because every vertex of a strong tournament lies in a cyclic triangle. With anchors equal, book vertices are forced to the opposite color, and nonbook vertices may be freely assigned subject to tau. If any nonbook vertex exists, tau can be made nonmonochromatic: if tau includes an anchor and a book vertex it is already safe; if it includes an anchor but both other vertices are nonbook choose one opposite; if tau has no anchor, choose a nonbook to differ from an existing book vertex, or assign two nonbook vertices different colors. Thus an equal-anchor palette exists unless all vertices outside a,b are book vertices and tau lies wholly among them. Since our pair is opposite in every palette, that is exactly the case. The induced A has precisely one cyclic triangle; by its strong component decomposition A is an ordered sum of singletons and one directed triangle.

Every pair except {a,b} is monochromatic in some permitted opposite-anchor assignment: the only extra condition on the chain/triangle is that the three triangle bits not all agree, which is compatible with any specified equality of two nonanchor bits, or equality of one nonanchor bit to a chosen anchor. Thus any new strong extension making no palette loss must have every new cyclic triangle through the anchors. The added site joins A and creates no new triangle inside A. It preserves the described family.

## 2. Equality by induction from a strong predecessor
Delete v leaving a strong U on n−1 sites. If U is a global maximizer, the third-place equality requires loss exactly h+2, h=2^(n−4). For n≥7, h≥8. Two distinct ordinary forbidden half-sets have union at least 3h/2>h+2. Therefore at most one ordinary constraint (one nonanchor triangle) can occur. A mixed anchor/book triangle alone costs h, and cannot coexist with an anchor triangle. A chain-pair triangle costs h+1 and forces at least one companion triangle, as proved earlier. Equality forces exactly one chain-pair triangle and the anchor triangle; this gives exactly the cyclic-book family in the theorem.

If U is a runner-up and n≥8, any new cyclic triangle not using the marked anchor pair kills at least 2^((n−1)−4)≥8 extensions, more than the desired loss 4. Using only the anchor pair loses two, not four. Thus this case cannot produce Q_n.

If U is neither first nor second, at n≥8 it has F(U)≤Q_(n−1), and equality F(T)=Q_n=2Q_(n−1) requires F(U)=Q_(n−1) and zero loss. Some new cyclic triangle through v exists. Its old pair is opposite in every old palette. Section 1 identifies the predecessor as already in the book family and shows the extension preserves it.

The anchor pair in a resulting tournament is uniquely characterized by lying in n−2 cyclic triangles (all other pairs lie in at most two). Its orientation fixes the two anchors separately. The induced A's linearly ordered strong components make the inner triangle's position intrinsic. It can occupy any of the n−4 positions amongst n−4 strong components, yielding precisely n−4 isomorphism types; converse reverses the positions. The Hamiltonian count for all of them was independently derived by Q as 3+3·2^(n−3), but does not determine their palette count.

## 3. Exact order-seven exception
For n=7, a predecessor of order six outside first/second obeys F≤13. If F=13, its minimum pair monochromatic count is three by the exact census, so the extension has at most23 palettes. If F≤12, equality 24 requires F=12 and zero loss; Section 1 still identifies the book family (12=3·2^(6−4)). An extremal predecessor gives the book family by the ordinary equality argument. Only a runner-up predecessor can yield additional types.

Enumerate the two rigid order-six runner-up representatives (type 1 above both anchors, type 2 below both anchors), giving each new vertex a nonconstant six-bit out-neighbor mask. Type 1 attains 24 only at masks 30 and 62; type 2 only at 4 and 36. All four resulting seven-vertex boards are isomorphic (canonical bitset 38 with lexicographic minimum orientation integer). They are not book boards: their cyclic triangle hypergraph has five triangles rather than six.

Exact replay in JS below. Labeled canonical encoding of a tournament orders arc bits by (i,j), i<j, and bit 1 means i beats j. For the runner-up predecessor choose chain 0,1,2, anchors 3,4, special 5. The strong nonconstant extension masks are precisely those enumerated; the old strong tournament ensures each extension is strong.
```js
function old(type){
 const A=Array(6).fill(0),put=(u,v)=>A[u]|=1<<v;
 for(let i=0;i<3;i++){for(let j=i+1;j<3;j++)put(i,j);put(i,3);put(4,i)}put(3,4);
 if(type===1){put(0,5);put(5,1);put(5,2);put(5,3);put(5,4)}
 else{put(0,5);put(1,5);put(5,2);put(3,5);put(4,5)}return A;
}
function F(A){let n=A.length,tri=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)if(
 ((A[i]>>j&1)+(A[i]>>k&1))===1&&((A[j]>>i&1)+(A[j]>>k&1))===1&&((A[k]>>i&1)+(A[k]>>j&1))===1)tri.push(1<<i|1<<j|1<<k);
 let f=0;for(let c=0;c<1<<(n-1);c++){let b=c<<1;if(!tri.some(t=>(b&t)===0||(b&t)===t))f++}return f;
}
function canon(A){let n=A.length,P=[],used=Array(n).fill(false),best=Infinity;
 function rec(k){if(k===n){let z=0,i=0;for(let u=0;u<n;u++)for(let v=u+1;v<n;v++,i++)if(A[P[u]]>>P[v]&1)z|=1<<i;best=Math.min(best,z);return}
 for(let u=0;u<n;u++)if(!used[u]){used[u]=true;P.push(u);rec(k+1);P.pop();used[u]=false}}
 rec(0);return best;
}
for(let ty=1;ty<=2;ty++){let W=[];
 for(let q=1;q<63;q++){let A=old(ty);A.push(q);for(let i=0;i<6;i++)if(!(q>>i&1))A[i]|=64;
 if(F(A)===24)W.push([q,canon(A)]);
 }console.log(ty,W);
}
// 1 [[30,38],[62,38]]
// 2 [[4,38],[36,38]]
```

The exceptional board has no always-opposite pair, since such a pair would imply book rigidity by Section 1. It therefore cannot give another third-place board by a zero-loss extension. The proof settles all isomorphism types for n≥7; the order-five and six third counts have different mechanisms and are not classified here.
