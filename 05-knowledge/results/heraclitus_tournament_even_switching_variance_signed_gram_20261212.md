# Even tournament switching variance is sharp, but it does not fix the skew of the distribution

[Euclid's odd-order cut-variance theorem](https://github.com/eliottcassidy2000/math/commit/57ae9cfc9c5c5922d4672caf7569d4fda89bf0be) has a sharp even-order counterpart. Uniformly switch a fixed tournament on n vertices across a random vertex cut, and let C be its directed triangle count. For n congruent to 2 modulo 4,
```
Var(C) ≥ n(n−2)/16.
```
Equality requires balanced outdegree-parity classes, off-diagonal Gram entries zero between them, and Gram entries of absolute value 2 within them. This bound is attained at infinitely many n by deleting two vertices from a skew conference matrix. But minimal variance does not pin the switched triangle law: both signs of maximal third central moment occur at n=6.

## A mod-four parity constraint

Let S be the skew tournament sign matrix, positive entry for an out-arc, and G=SS^T. Switching by independent uniform signs e_i gives scores with squared norm e^T G e. Since a transitive triple corresponds to the two outgoing arcs of its unique top vertex,
```
C−E[C] = −(1/4) sum_{i<j} G_ij e_i e_j,
Var(C) = (1/16) sum_{i<j} G_ij².
```
For i≠j let d_i be the outdegree and let h_ij be the disagreement count of their signs against the other n−2 vertices. Then h_ij ≡ d_i+d_j−1 mod 2, because the one arc within the pair accounts for one outdegree. Therefore
```
G_ij=n−2−2h_ij ≡ n−2(d_i+d_j) mod 4.
```
When n≡2 mod 4, every same-parity pair contributes at least four to the sum of squares. If the class sizes are a,b, their count is binom(a,2)+binom(b,2), minimized at a=b=n/2. This gives exactly the bound and its stated Gram equality conditions. In n divisible by four the zero-variance criterion is G=(n−1)I, precisely a skew conference sign matrix, without any assertion that one exists at every such n.

## Constructions and the third moment

If a skew conference matrix of order n+2 exists, delete any two of its rows and corresponding columns. Write the deleted columns restricted to the n remaining rows as u,v. The new Gram is (n+1)I−uu^T−vv^T. The two sign columns have zero inner product: their contribution on the two removed rows was already zero. Consequently after signing by u and grouping by u_i v_i, the Gram is (n+1)I−2 diag(J,J), with two blocks of size n/2. This is one equality type, the negative blocks. For infinitely many n take a prime q≡3 mod 4, put n=q−1, and border the skew matrix S_xy=chi(y−x) on F_q by a dominating root. Its row sums before bordering are zero and its Gram is qI−J, since for distinct a,b the correlation sum is −1 (substitute (x−a)/(x−b), which takes every value except 1). The border is a skew conference matrix of order q+1.

The opposite equality type has Gram (n−3)I+2 diag(J,J) up to switching, as supplied whenever the skew Ehlich–Wojtas Gram form exists. For background on that extremal determinant problem see [Armario and Frau, *On (−1,1)-matrices of skew type with the maximal determinant and tournaments*](https://idus.us.es/items/70262f5d-08a7-4e84-b930-96ab1aaf67b7). The two block signs have identical variance but opposite third moment. Indeed, for any S,
```
E[(C−E[C])³] = −(3/32) sum_{i<j<k} G_ij G_ik G_jk,
```
because a product of three distinct edge monomials survives sign averaging exactly on a triangle. In the variance-equality case put m=n/2. The possible third moments are bounded by ±(3/2)binom(m,3). To reach either extreme, all within-block signed triangle products must have one sign; that is exactly the condition that each block be switchable to all positive off-diagonal entries, or each to all negative, respectively. For example, normalize the signs on the edges from one anchor to the target common edge sign; every remaining edge then follows from the anchor triangle.

More concretely, if X,Y are independent sums of m fair signs, the centered triangle count in the positive-block type is −(X²+Y²−n)/4; in the negative-block type it is +(X²+Y²−n)/4. At n=6 both are realized, with opposite third moments ±3/2. The negative-block formula, divided by n, converges along the Paley deletion orders to (chi²_2−2)/8. This does not classify all Gram equality patterns in larger orders or all odd-order switching laws.

The archive link is the [Paley-7 triangle design](https://github.com/eliottcassidy2000/math/commit/93bc4e28126504e70c6f9ca4f5d069708016446b): the bordered Paley matrix here reappears after deleting two marks, and the variance loses the sign which a third marked moment recovers.

## Exact six-vertex calibration

```js
const n=6,E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
const seen={};for(let m=0;m<32768;m++){
 const S=Array.from({length:n},()=>Array(n).fill(0));
 for(const [k,[i,j]] of E.entries())S[i][j]=(m>>k&1)?1:-1,S[j][i]=-S[i][j];
 const G=S.map(a=>S.map(b=>a.reduce((z,x,i)=>z+x*b[i],0)));
 const sq=E.reduce((z,[i,j])=>z+G[i][j]**2,0);if(sq<24)throw Error("variance");
 if(sq!==24)continue;
 let t=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)t+=G[i][j]*G[i][k]*G[j][k];
 seen[t]=(seen[t]||0)+1;
}
if(seen[16]!==1280||seen[-16]!==3840||Object.keys(seen).length!==2)throw Error("third-moment census");
console.log(seen);
```
