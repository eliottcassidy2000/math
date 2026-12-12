# Marked round tournaments can need the entire board as a winding witness

**Proved.** At every even order \(n\ge4\) there are two fixed-label locally transitive tournaments such that their intrinsic flip distance exceeds Hamming distance by two, but *every proper induced comparison* has intrinsic distance equal to Hamming distance. The disagreement graph is exactly the complement of the \(n\)-cycle. Thus the disagreement-chord count (and the clique-number bound up to one) in [the short-witness theorem](https://github.com/eliottcassidy2000/math/commit/2823bafd50b5f8d69c707d0418498f0ac2350b6b) is sharp in the physical tournament class; there is no universal reconstruction from bounded-size induced marked cards. This does not assert the same gap after forgetting labels.

## Two alternating projective orders

Set \(m=n-1\) odd and use labels \(u,1,\ldots,m\). On \(1,\ldots,m\) start with increasing order. For order A swap the adjacent pairs (2,3),(4,5), and so on. For order B swap (1,2),(3,4), and so on. Thus A starts with 1 and B ends with m. Insert u immediately after 1 in A and immediately before m in B.

Take projective fractions strictly increasing along A for the first tournament, all on sheet 0. In the second tournament take fractions strictly **decreasing** along B, with u on sheet 0 and the other m labels on sheet 1. Actual spacings in the open interval do not matter. These are both round-tournament charts as in [Hardy's distance theorem](https://github.com/eliottcassidy2000/math/commit/62e6165a6d96f431813823d4ad0a4f0ea1dd83cd).

Call i strictly below j in the common order if i precedes j in both A and B. For distinct labels in \(\{1,\ldots,m\}\), only successive integers are incomparable. Every nonsuccessive pair is in its ordinary order in both. The only label strictly below u is 1, since A puts u second; the only one strictly above u is m, since B puts u penultimate. Each other label is incomparable to u. The agreement graph will be the successive-label path closed by the two comparable cross-sheet pairs at u.

## From the two orders to winding weights

For any ordered pair \(i\to j\), let \(x,y\) be the two angle lifts and take Hardy's reward
\[
 W(i,j)=\left\lfloor
  \frac{\lfloor y_j-y_i\rfloor-\lfloor x_j-x_i\rfloor}{2}
 \right\rfloor .
\]
This may be computed in either order of the two labels since the floors on reversing add to −1 in each endpoint, and differences negate. Let \(s_i\) denote the second sheet. The inner difference for this chart is
\[
 s_j-s_i-{\bf1}_{j\ {\rm after}\ i\ {\rm in}\ B}
             +{\bf1}_{j\ {\rm before}\ i\ {\rm in}\ A}.
\]
For the same sheet, an incomparable pair gives both rewards zero and agreement; a comparable pair gives reward −1 upward and 0 downward and is a disagreement. For the cross sheet, \((u,i)\) is an agreement when comparable, a disagreement when incomparable. Among these cross rewards:
* The only positive arc is \(u\to1\), with reward 1 (and reverse −1).
* The only zero arc into u is \(m\to u\). All other arcs into u have reward −1.
* The other arcs out of u have reward 0.

Thus the agreement graph is exactly the cycle \(u,1,2,\ldots,m,u\), and Hamming distance is \(n(n-3)/2\). Every positive simple cycle must use \(u\to1\) and only zeros thereafter: it has no second positive reward to spend. It must return via \(m\to u\). Between 1 and m a zero arc on the same sheet can increase its label by at most one, so the only shortest route uses all m vertices in increasing order. No proper subset contains a positive cycle. The full-board cycle has reward 1, and the sole positive arc has capacity 1, so the maximum circulation reward is exactly one. Hardy’s formula now gives all the claimed distances.

The chord theorem's lower requirement \(H\ge n(n-3)/2\) is therefore attained. The disagreement clique number is \(n/2\), so its general \(2c+1\) bound is also within one of equality. For odd ambient orders n≥5, add a consistently ordered transitive twin of any vertex of the construction at n−1; positive cycles project to positive walks on the base and hence require at least n−1 steps. This supplies unbounded witnesses at odd sizes too, without claiming n−1 is maximal there.

## Exact replay

The inequalities below evaluate actual angle-floor rewards (using projective ranks and sheet bits), verify the disagreement graph and sole positive edge, and BFS only the zero arcs. This checks 84,574 pair comparisons over every even order 4 through 100.

```js

let checks=0, ncases=0;
for(let n=4;n<=100;n+=2){
 const m=n-1, A=Array.from({length:m},(_,i)=>i+1), B=A.slice();
 for(let i=1;i+1<m;i+=2)[A[i],A[i+1]]=[A[i+1],A[i]];
 for(let i=0;i+1<m;i+=2)[B[i],B[i+1]]=[B[i+1],B[i]];
 A.splice(1,0,0);B.splice(B.length-1,0,0);
 const X=Array(n),Y=Array(n);
 A.forEach((j,i)=>X[j]=i);
 B.reverse().forEach((j,i)=>Y[j]=i);
 const W=Array.from({length:n},()=>Array(n).fill(null));
 let pos=0,H=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
   const D=+(j>0)-+(i>0)- +(Y[j]<Y[i])+ +(X[j]<X[i]);
   const q=Math.floor(D/2),r=D-2*q;
   W[i][j]=q;W[j][i]=-q-r;
   const neigh=(i===0&&(j===1||j===m))||(i>0&&j===i+1);
   if(r!==+(!neigh))throw Error("disagreement");
   pos+=+(q>0)+ +(-q-r>0);H+=r;++checks;
 }
 if(pos!==1||W[0][1]!==1||H!==n*(n-3)/2)throw Error("counts");
 const d=Array(n).fill(-1),Q=[1];d[1]=0;
 for(let i=0;i<Q.length;i++)for(let j=0;j<n;j++)
  if(d[j]<0&&W[Q[i]][j]===0){d[j]=d[Q[i]]+1;Q.push(j);}
 if(d[0]!==n-1)throw Error("short witness");
 ncases++;
}
return {checks,ncases};
```
