# Two tight Petersen seams and a tetrahedral parity law

In a uniform spanning tree of the nine-clock exchange graph KG(6,2), let X_i count the edges crossing the shore of duads containing label i. Put Y_i=14−X_i. Each tree edge leaves exactly one unused duad, so Y_i counts unused duads containing i. Call a seam tight when X_i≤6, equivalently its Petersen complement has at most two components. The [two-seam identity](https://github.com/eliottcassidy2000/math/blob/c75293ee8debf6684e2acea5d4bf824f33b4f726/research/paley-nine-joint-petersen-seams-and-fus-matching-chart.md) forces two tight seams to have X_i=X_j=6. The [integer support](https://github.com/eliottcassidy2000/math/blob/50db8b537a08e9bb54441b57de7f3535c440b65b/research/paley-nine-six-petersen-seam-exact-integer-support.md) excludes three.

**Theorem.** Conditional on a specified tight pair, the parities on the other four labels are uniform over the eight even words. This remains true after fixing the ordered routing choice of the two double attachments described below. Conditional on exactly two tight seams, the best guess of their names from *all six noiseless parities*, under the uniform-tree law, succeeds with probability exactly 31/120.

## The four-label routing law

Write R for the four labels outside the tight pair {i,j}. The equality case has all three core matching edges, no cross-wing edge, and the duad ij as a leaf. Contract the core matching edges and remove the leaf. The remaining graph is K_(3,8). Its three core vertices are canonically the three perfect matchings of the tetrahedron on R. Let F_c be the partner involution of matching c.

Each four-vertex wing contributes total degree five: its seam count is one for the leaf plus its wing degrees. Thus precisely one vertex in each wing is doubled, and the other six wing vertices have one attachment. Choose the labels p,q of the two doubled vertices uniformly and independently in R. Each doubled vertex omits one core vertex; the ordered pair of omitted matchings (s,t) is uniform over distinct choices. Indeed, the two double attachments on the three core vertices give a connected tree precisely when they are different pairs. Each of the six single attachments chooses a core vertex independently and uniformly. Finally the leaf chooses one of the six original core vertices, contributing a uniform pair of marks in R independently. This parametrizes the 4²·6·3⁶·6=419,904 trees bijectively.

At a wing vertex with label a, the edge to matching c contributes one residual mark, F_c(a): the chosen original core duad is the edge of matching c *not* containing a. The three contracted core edges contribute no marks in R. Including the two marks from the leaf there are twelve residual marks. This gives the full conditional joint law by independent choices in the routing description, not by multiplying four marginals.

## Why parity is exactly flat

Test a binary character, giving label a a sign ε(a) in {±1}. The expectation of the product of the twelve marks' signs is the character coefficient. The empty and full characters are 1. A singleton or triple character vanishes because the independent leaf pair has as many positive as negative products.

For a two-label character, half the signs are negative. At a singleton attachment from a, the expected sign is −ε(a)/3, since the three F_c(a) exhaust the other labels. At a doubled vertex p omitting s, its two marks' product is ε(p)ε(F_s(p)), since the product of the signs on all four labels is 1. The same holds at q omitting t. The product of the six singleton expectations is 3⁻⁶ ε(p)ε(q), since each of the four labels originally occurs twice across the wings. Multiplying cancels ε(p)ε(q). For fixed (s,t), averaging the remaining ε(F_s(p))ε(F_t(q)) gives zero because p,q are independent uniform and F_s,F_t are permutations. Thus all nontrivial characters on the even subspace vanish.

The named parities of the tight pair itself are both zero. A parity word of weight w=0,2,4 therefore leaves exactly C(6−w,2) possible pairs, and they are equiprobable: the prior pair is uniform and every compatible word has likelihood 1/8. The weight has probabilities 1/8,6/8,1/8, respectively, giving (1/8)/15+(6/8)/6+1/8=31/120. Even a noiseless reader cannot remove this ambiguity by redundantly rereading parities.

As a separate unconditional check, there are respectively 240271920, 240273216, 240269409, and 240260580 trees at *each specified word* of weight 0,2,4,6. This follows by evaluating the signed matrix-tree determinant on a character with k negative labels. For k=0 through 6 the determinants are 7688671875, 30375, −10125, −81, −10125, 30375, 7688671875. Inversion divides the signed sum over the 64 characters by 64. The rare two-seam count in each specified word is instead 52488·C(6−w,2). In particular every word of weight 0,2,4 also occurs outside the two-tight event. This last conclusion does not require any comparison of noisy read counts.

## Replay (Node.js)

```js
const F=[[1,0,3,2],[2,3,0,1],[3,2,1,0]];
const A=new Map(), B=new Map(), C=new Map(), parity=new Map();
function add(m,k) {m.set(k,(m.get(k)||0)+1);}
for(let p=0;p<4;p++)for(let q=0;q<4;q++)
for(let s=0;s<3;s++)for(let t=0;t<3;t++)if(s!==t){
 const y=[0,0,0,0], R=[];
 for(let c=0;c<3;c++){if(c!==s)y[F[c][p]]++; if(c!==t)y[F[c][q]]++;}
 for(let i=0;i<4;i++){if(i!==p)R.push(i);if(i!==q)R.push(i);}
 function run(k){
  if(k<R.length){ for(let j=0;j<3;j++){let d=F[j][R[k]];y[d]++;run(k+1);y[d]--;}return;}
  for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){
   y[i]++;y[j]++;
   add(A,y.join());add(B,[...y].sort((a,b)=>b-a).join());add(C,y[0]);
   const v=y.reduce((s,x,i)=>s+((x%2)<<i),0);add(parity,v);
   y[i]--;y[j]--;
  }
 }
 run(0);
}
if ([...A.values()].reduce((a,b)=>a+b,0)!==419904||A.size!==297||B.size!==21) throw Error("conditional support");
if (parity.size!==8||[...parity].some(([x,n])=>n!==52488||x.toString(2).replace(/0/g,"").length%2)) throw Error("conditional parity");
function pop(x){let n=0;for(;x;x&=x-1)n++;return n}
function det(A){
 let d=1n,sign=1n,n=A.length;
 for(let k=0;k<n-1;k++){
  let j=k;while(j<n&&!A[j][k])j++;if(j===n)return 0n;
  if(j!==k){[A[j],A[k]]=[A[k],A[j]];sign=-sign}
  let f=A[k][k];for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++)A[i][j]=(f*A[i][j]-A[i][k]*A[k][j])/d;
  for(let i=k+1;i<n;i++)A[i][k]=0n;d=f;
 }
 return sign*A[n-1][n-1]
}
const V=Array.from({length:64},(_,i)=>i).filter(x=>pop(x)===2);
const H=Array.from({length:64},(_,a)=>{
 let L=Array.from({length:14},()=>Array(14).fill(0n));
 for(let i=0;i<15;i++)for(let j=i+1;j<15;j++)if(!(V[i]&V[j])){
  let w=pop(a&(63^V[i]^V[j]))%2?-1n:1n;
  if(i<14)L[i][i]+=w;if(j<14){L[j][j]+=w;L[i][j]-=w;L[j][i]-=w}
 }
 return det(L)
});
const T=Array.from({length:64},(_,x)=>H.reduce((s,h,a)=>s+(pop(x&a)%2?-h:h),0n)/64n);
const expected={0:240271920n,2:240273216n,4:240269409n,6:240260580n};
if (!T.every((n,x)=>n===(expected[pop(x)]??0n))) throw Error("unconditional counts");
console.log("419904 trees, 297 named residual counts, eight equiprobable conditional parities");
```

The three routes here are literal perfect matchings of a tetrahedron, compatible with the [geometry/duality distinction in the atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/curvature-and-duality/README.md). Unlike the [missing-color Petersen edge-read model](https://github.com/eliottcassidy2000/math/blob/6ff6b14caed36f5aab2ad1f581892c807253ffb1/research/moore-triangle-petersen-odd-cycle-fault-reading-tariff.md), the queries are aggregate seam parities. A three-direction stencil can mix those checks perfectly without making them identify the hidden pair. No transfer to physical Collatz cells or to a Moore graph of degree 57 is asserted.
