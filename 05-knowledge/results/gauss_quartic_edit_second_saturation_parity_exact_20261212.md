# The quartic edit profile at exactly two saturated stars

Let s be minimum arc edits modulo switching and global reversal, h=floor((n−1)/2), and B=s(n−3)(n−s−1). [Hadamard's previous band](https://github.com/eliottcassidy2000/math/commit/ad74b8b52f69a6162ea33dacfbd25424b92b7c0a) stops at s=2h−1. At **s=2h, h≥400**, the exact minimum is
```
               B+2(n−1)h(h−2) + {
                  4h                  (n=2h+2),
                  2(n−1)(h−3)         (n=2h+1).
               }
```
In even order equality is a disjoint union of two h-stars. In odd order equality is one h-star plus a triangle-capped (h−1)-star, entirely inside its leaf set or entirely outside it. The odd branch is not a numeric accident: the cheaper looking pair of h-stars is not a *minimum* switching representative.

## An unsaturated hub cannot attain the new minimum

Let D be maximum degree. A minimal support has D≤h. If D≤2h/3, [Hadamard's fractional edge assignment](https://github.com/eliottcassidy2000/math/commit/ad74b8b52f69a6162ea33dacfbd25424b92b7c0a) yields U≥4h²/3+h−2h√h>h²+h for the disjoint-pair count. The sparse ledger w_4≥B+2(n−5)U then exceeds even the larger proposed odd-order bound, since (n−1)/(n−5)≤h/(h−2).

If 2h/3<D<h, set x=h−D and let H be the r=h+x-edge residual after deleting the hub. Normalize the increment w_4−B by 2(n−1). The [actual hub ledger](https://github.com/eliottcassidy2000/math/commit/4c9d7ab7fbf043ce0711d1f72f138e6289353d0f) makes the margin over h(h−2) at least
```
−x(x+2) + (1−2/h) U_H.
```
We need this to exceed h−3. If the maximum residual degree E≤h/2, the fractional estimate gives U_H≥h(h/4−√(2h/3))≥h²/5, which pays the margin. Otherwise use U_H≥(r−E)(E−2), concave for E between h/2 and D. At h/2 it is at least h²/4−h. At D it is 2x(D−2), giving normalized margin
```
x(2h−3x−10+(4x+8)/h).
```
For x≥2 this is greater than 2(h−10)>h−3; for x=1 it is also greater than h−3. These bounds cover every unsaturated hub. Thus both parities force a saturated hub.

## The residual star and the missing odd gauge

Delete the h-edge star at a saturated hub and write N for its leaves. The residual H has h edges. Its excess over B+2(n−1)h(h−2) is
```
2(n−5)U_H + 4(P_H−2C_H+L) + 2(n+1−2h)b + 4(n−1−2h)c,
```
where b,c count crossing and exterior residual edges, and L counts residual two-edge paths with one end in N.

If H is not a star, the first two terms are at least 2(n−1)(h−3), with equality exactly the (h−1)-star plus one edge joining two of its leaves. To see it: for residual maximum degree at most h/3 use U_H≥h²/6; between h/3 and h−2 use the concave lower bound (h−E)(E−2), at least 2(h−4)>[(n−1)/(n−5)](h−3). At E=h−1 there is one additional edge. The hub ledger explicitly shows its minimum is an inside edge, with both crossing and exterior strictly more expensive (the hub has degree h−1, not h).

If H is a star, its center must lie outside N; otherwise its degree in the original support would be h+1. Thus its centers form a nonadjacent two-set meeting every support edge.
- In **even order** this is allowed. Here c=h−b and L=b(h−b), so the excess is 4h+2b+4b(h−b), uniquely minimized by b=0. This is the disjoint pair. Its representative is minimal because singleton switches do not help and every size-two cut has size 2s.
- In **odd order** this shape is never allowed at edit radius s=2h. The cut switching both hubs has size 4h−2 and contains all 2h support edges, so it reduces the support by two. The best allowed residual therefore is the nonstar extremizer. Its placement must have b=0 and L=0, so connectedness puts it wholly in N or wholly outside N. Both fit on h vertices in this parity, and the exterior cost is zero. The resulting support contains a triangle, hence cannot lie wholly in any two-vertex cut, and such a cut cannot reduce it. Larger nontrivial cuts and complemented cuts already have size at least 2s. Thus both constructed supports really are minimal representatives.

These checks explain why extending the old formula by just fitting a second star gets the odd case wrong by a quadratic amount.

## Replay

Fifteen explicit extremizers and 512,766 unsaturated endpoint checks, with a direct two-vertex switching control for the false odd witness.

```js
const need=(ok,s)=>{if(!ok)throw Error(s)};
const R=n=>Array.from({length:n},(_,i)=>i),C2=n=>n*(n-1)/2;
function weight(n,E){
 const A=R(n).map(()=>new Uint8Array(n)), d=R(n).map(()=>0), Q=R(n).map(()=>new Uint16Array(n));
 for(const [u,v]of E){A[u][v]=A[v][u]=1;d[u]++;d[v]++}
 for(let v=0;v<n;v++){const L=R(n).filter(i=>A[v][i]);for(let j=0;j<L.length;j++)for(let k=j+1;k<L.length;k++)Q[L[j]][L[k]]++}
 const U=C2(E.length)-d.reduce((s,x)=>s+C2(x),0);
 let P=0,C=0;for(const [u,v]of E)P+=(d[u]-1)*(d[v]-1)-Q[Math.min(u,v)][Math.max(u,v)];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)C+=C2(Q[i][j]);
 return E.length*(n-3)*(n-E.length-1)+2*(n-5)*U+4*(P-C);
}
let witnesses=0,checks=0;
for(const h of [8,15,26,100,400]){
 const inner=R(h).map(j=>[0,j+1]), ext=h+1, s=2*h;
 for(const n of [2*h+1,2*h+2]){
  const base=s*(n-3)*(n-s-1)+2*(n-1)*h*(h-2);
  if(n%2===0){
   const E=[...inner,...R(h).map(j=>[ext,ext+j+1])];
   need(weight(n,E)===base+4*h,"even disjoint stars");witnesses++;
  }else{
   for(const a of [1,ext]){
    const H=R(h-1).map(j=>[a,a+j+1]);H.push([a+1,a+2]);
    need(weight(n,[...inner,...H])===base+4*h*(h-3),"odd triangle cap");witnesses++;
   }
   const crossed=[...inner,...R(h-1).map(j=>[ext,ext+j+1]),[1,ext]];
   need(weight(n,crossed)===base+4*h,"apparent but nonminimal odd packet");
   const cut=(i,j)=>(i===0||i===ext)!==(j===0||j===ext);
   let cap=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)cap+=+cut(i,j);
   need(crossed.filter(([i,j])=>cut(i,j)).length===2*h&&cap===4*h-2,"two-vertex switch removes two");
  }
 }
}
for(let h=400;h<=1800;h++)for(let x=1;3*x<h;x++){
 const u=x*(x+2),r=h+x;
 for(const E of [h/2,h-x]){
  const pay=(1-2/h)*(r-E)*(E-2);
  need(pay-u>h-3,"unsaturated end of residual concavity");
 }
 checks++;
}
console.log({witnesses,checks});
```
