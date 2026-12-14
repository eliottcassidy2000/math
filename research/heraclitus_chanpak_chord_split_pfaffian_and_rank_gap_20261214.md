# Complementary chord splits: a Pfaffian test and an eight-chord rank obstruction

Continue [Euler's interlace criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/95d5746657b1fefdb3786524a9ce6f20d33795aa/cards/marked-ray-escape/chanpak-two-packet-transposition-interlace.md) for transposition-only switches between two marked closing packets. Fix the supplied circular order and draw the available transpositions as chords. Write A for their binary crossing matrix. A successful split colors the chords into S and its complement so **both induced principal matrices are nonsingular**. Here is a randomized polynomial-time decision test for arbitrary such chord boards, plus an explicit obstruction to replacing the principal tests by ordinary row independence.

## One polynomial for all choices of colors

Put D=diag(x₁,…,xₙ) and work in characteristic two. Then
```
Pf(A + D A D) = Σ_S Pf(A[S]) Pf(A[S^c]) ∏_(i∈S) x_i .
```
Indeed each Pfaffian matching term selects on each edge either its constant contribution or its x_i x_j contribution. The endpoints of the latter edges are exactly S. The remaining edges match the complement. The Pfaffian of an empty matrix is one and that of an odd-sized matrix is zero. Thus there is a successful split **iff this multilinear polynomial is not identically zero**.

To test it, choose each x_i independently and uniformly from F_(2^m) and compute the determinant of A+DAD. This determinant is the square of the Pfaffian, so it is nonzero precisely when the evaluated Pfaffian is nonzero. A nonzero determinant certifies existence without a false positive. If a split exists, the degree-n bound gives probability of a missed detection at most n/2^m per trial. Taking 2^m>2n and repeating gives one-sided error exponentially small in the number of trials, with ordinary cubic-size linear algebra per trial. This is a decision test, not an algorithm here for recovering a split or a deterministic zero certificate. The algebra works for any symmetric zero-diagonal binary matrix; the chord interpretation is what turns it into the marked packet question.

## Matching and row-matroid checks still miss an obstruction

Take the circular double-occurrence word, with chord labels 0 to 7,
```
5 4 1 3 2 4 0 6 2 1 3 6 7 5 7 0.
```
Its crossing graph consists of a K_(3,3) with parts {0,4,6} and {1,2,3}, one extra edge 1–3 in the second part, and a pendant two-edge path 0–5–7. It has six perfect matchings. The row sets {0,1,2,4} and {3,5,6,7} are each independent in the **full** crossing matrix of rank six.

Nevertheless the split is impossible. Chords 5 and 7 must be given the same color: otherwise the group of 7 has a zero row. Even when they are together, 5–7 is forced in that group's matchings. After removing that edge, each remaining color group must have equally many vertices from the two parts. The extra second-part edge cannot be used in any such matching, because the first part is independent and every one of its vertices must be paired across. If a group has s vertices on each side, its matching count is s!. This is odd only when s≤1. The two groups cannot cover the three vertices in the first part.

The replay enumerates all pairings of up to twelve chord endpoints and finds no smaller circle graph having a perfect matching and a partition into two independent full row sets while failing both principal tests. At six chords, 35 of the 10,395 pairings have a perfect matching but no principal split, and all 35 already fail the row-set test. This example distinguishes the **two independent row sets** relaxation, not merely the existence of an unmarked perfect matching.

No ordinary Chan–Pak path total, new closing matrix of an actual tournament, or prime wall follows from the chord decision result.

```js

function adj(W,n){
  const B=Array.from({length:n},()=>[]);
  W.forEach((u,i)=>B[u].push(i));
  return B.map(([a,b],i)=>B.reduce((s,[c,d],j)=>s|(((a<c&&c<b)!==(a<d&&d<b))?1<<j:0),0));
}
function rank(A,S,T){let k=0,R=Array(A.length).fill(0);for(let i=0;i<A.length;i++)if(S>>i&1){
 let x=A[i]&T;while(x){let j=31-Math.clz32(x);if(R[j])x^=R[j];else{R[j]=x;k++;break;}}}return k;}
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
function solve(A){
 const full=(1<<A.length)-1;let m=Array(full+1).fill(0);m[0]=1;
 for(let S=1;S<=full;S++){
 if(pc(S)&1)continue;
 const i=S&-S,R=S^i,X=R&A[31-Math.clz32(i)];for(let t=X;t;t&=t-1)m[S]+=m[R^(t&-t)];}
 let P=false,rows=false;
 for(let S=0;S<=full;S++){let t=S^full;
 if((m[S]&1)&&(m[t]&1))P=true;
 if(!rows&&rank(A,S,full)===pc(S)&&rank(A,t,full)===pc(t))rows=true;}
 return [m[full],P,rows];
}
function sweep(n){
 const W=Array(2*n).fill(-1),H={};let ex=null;
 function go(j){const i=W.indexOf(-1);if(i<0){const A=adj(W,n),a=solve(A),tag=a.map((x,i)=>i?+x:!!x).join();H[tag]=(H[tag]||0)+1;if(a[0]&&!a[1]&&a[2]&&!ex)ex={W:W.slice(),A,a};return;}
  W[i]=j;for(let k=i+1;k<W.length;k++)if(W[k]===-1){W[k]=j;go(j+1);W[k]=-1;}W[i]=-1;
 }go(0);return {n,H,ex};
}

const W=[5,4,1,3,2,4,0,6,2,1,3,6,7,5,7,0];
const A=adj(W,8),full=255,S=(1<<0)|(1<<1)|(1<<2)|(1<<4);
const [m,good,partition]=solve(A);
if(m!==6||good||!partition||rank(A,S,full)!==4||rank(A,S^full,full)!==4)
 throw Error("rank counterexample");
const census=[2,4,6].map(sweep);
if(census.some(q=>q.ex)||census[2].H["true,0,0"]!==35)throw Error("minimum");

```
