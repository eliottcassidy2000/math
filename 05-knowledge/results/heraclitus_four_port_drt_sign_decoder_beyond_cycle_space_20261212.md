# A doubly regular unknown breaks the real cycle-space noise barrier

Use the [known-reference four-port tight frame](https://github.com/eliottcassidy2000/math/commit/e1c3428064eb9a7626ed98b870ca72a5d50f2814). A known doubly regular sign matrix A defines X=I+A. For an unknown doubly regular tournament S on the same ordered labels the measured skew deck, divided by the trace factor 64, is B=XSXᵀ. Its row sums are zero and
```
S = Xᵀ B X/(n+1)² .
```
The exact real cycle-code criterion [of Euler](https://github.com/eliottcassidy2000/abstract-structures/commit/84e54039f124b3c986fc6b9372acd0f77c4d6dd4) sees distance three. [Hardy's legal switch examples](https://github.com/eliottcassidy2000/math/commit/885c8fef61e60073a55506081b13ab62577422b6) show that three is real even among merely regular tournaments. The additional hypothesis below is that the **unknown** is also doubly regular. It restores a growing distance and an elementary growing-error decoder.

## 1. Lower distance: the altered read graph touches at least sqrt(n) ports

Let S,S' be distinct doubly regular boards, Δ=B−B' the deck difference, and H the vertices incident to nonzero unordered reads of Δ. Put h=|H|. Since ||S−S'||_op≤2 sqrt(n) and ||X||_op=sqrt(n+1), one has
```
||Δ||_op ≤ 2(n+1)sqrt(n).
```
In the exact inverse for each entry of S−S', restrict both columns of X to H (all other rows and columns of Δ vanish). Their norms are at most sqrt(h) because all X entries are signs. Therefore every entry of S−S' has magnitude at most 2sqrt(n)h/(n+1). Some entry equals ±2, so h≥(n+1)/sqrt(n). Moreover Δ has zero row sums; each touched vertex has degree at least two in its nonzero support graph. Thus the number of differing unordered reads is at least h. The finite doubly regular code has minimum Hamming distance at least
```
d_n = ceil((n+1)/sqrt(n)).
```
Consequently t arbitrary wrong reads and e marked erasures have unique reconstruction within the doubly regular class whenever 2t+e<d_n, regardless of their placements. This is a uniqueness result (one may search the finite class); it does not assert a fast optimal decoder. In particular n≥7 uniformly allows one error and one erasure, which is precisely where row sums alone cannot give a guarantee.

## 2. A clipped inverse corrects order sqrt(n) adversarial reads without search

For each true entry, take the centered rows u_i,u_j of X as column vectors. The two have squared norms n−1/n and inner product −1−1/n for i≠j, from XXᵀ=(n+1)I−J. The form is skew, so subtract the component of one vector along the other before applying ||S||_op=sqrt(n). This gives the entry limit
```
|B_ij| ≤ sqrt(n)*sqrt((n−1/n)²−(1+1/n)²)
       = (n+1)sqrt(n−2) = β_n.
```
For each surviving pair clip its reported value to [−β_n,β_n]; replace erasures by 0. Fill in the skew mates and apply the inverse. In an entry of Xᵀ Δ X each erroneous pair contributes at most 2|Δ_ij|, because two products of signs are subtracted. After clipping the error on a bad pair is at most 2β_n and on an erasure at most β_n. Thus every recovered entry is within 1 of its true sign if
```
4t + 2e < (n+1)/sqrt(n−2).
```
Round the off-diagonal entries to ±1. This gives an explicit polynomial-time procedure with no bounds on the adversary's reported values. A small lattice refinement is available: put x_i=1−2a_i for the sign rows of X. Then B_ij=4 a_iᵀ S a_j, and B_ij mod 8 is known from the reference alone since S≡J−I mod 2. In place of the closed interval, project to the allowed arithmetic progression inside it. The stated sufficient bound does not use that extra rounding.

## 3. Paley-seven check

Taking the Paley(7) reference, and as unknowns all 240 distinct labeled boards in the relabeling orbit of Paley(7), exact enumeration of 28,680 deck pairs gives actual distance **6**, compared with the general bound 4. Exactly 784 unordered deck pairs attain six; one uses the identity label order versus (0,1,2,5,6,3,4). This is an exact computation in that orbit, not a general sharpness assertion. A compact replay is included below.

```js
const n=7, A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>
 i===j?0:[1,2,4].includes((j-i+n)%n)?1:-1))
const X=A.map((v,i)=>v.map((x,j)=>i===j?1:x)), decks=new Map()
function take(t,mask){
 if(t.length<n){for(let j=0;j<n;j++)if(!(mask>>j&1))take([...t,j],mask|1<<j);return}
 const S=t.map(i=>t.map(j=>A[i][j])), key=S.flat().join(',')
 if(decks.has(key))return
 const out=[]
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  let b=0
  for(let s=0;s<n;s++)for(let t=0;t<n;t++)b+=X[i][s]*S[s][t]*X[j][t]
  out.push(b)
 }
 decks.set(key,out)
}
take([],0)
const all=[...decks.values()]
let d=Infinity,cl=0
for(let i=0;i<all.length;i++)for(let j=i+1;j<all.length;j++){
 const r=all[i].reduce((z,v,k)=>z+(v!==all[j][k]),0)
 if(r<d){d=r;cl=0}
 if(d===r)cl++
}
if(all.length!==240||d!==6||cl!==784)throw Error(JSON.stringify({size:all.length,d,cl}))
```
The distinction is not a change in which paths the trace reads: the graph circulation remains. It is the intersection of that linear code with the discrete sign cube **and** the doubly regular spectral ball that removes the short bad circulations.
