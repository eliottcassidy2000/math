# A shared ternary edge has two sign classes with different Smith profiles

[Sharing a whole face](hardy_ternary_shared_face_breaks_factor_nine_20261211.md) can suppress the factor of nine. Sharing less need not do so. Here two tetrahedral constraints share the two literal colors x,y, with one private free color each, z,w. Their apices are

    a=x+y+z,       b=x+εy+w,       ε=+1 or −1 over F₃.

These are the two types up to separate signed color relabelings consistent on the shared edge: normalize the first equation, then rescale the second apex and its private color to fix its x coefficient. The relative sign on y remains. All reads below can span both tetrahedra; they pin any indicated number of the six named ports. Banks are arbitrary histograms on the 81 states, not product histograms.

**Result.** Two-port read rank is 57 in the aligned type and 61 in the twisted type. Three-port reads have rank 81 in both. At three reads the aligned case still has a factor of nine, whereas the twisted case has only factors of three. Full Smith quotient:

| Relative signs | Read order | Units | Factors 3 | Factors 9 | Free rank |
|---|---:|---:|---:|---:|---:|
| Aligned | 2 | 45 | 9 | 3 | 24 |
| Twisted | 2 | 46 | 12 | 3 | 20 |
| Aligned | 3 | 76 | 4 | 1 | 0 |
| Twisted | 3 | 76 | 5 | 0 | 0 |

The rational rank formulas below are proved directly; the Smith counts are finite exact certificates with a standard Fourier exclusion of other primes.

## Why four frequencies differ

For pinning linear forms, the Fourier frequencies read are the vectors in the linear span of the pinned forms. Inside each tetrahedron the two-port reads fill the whole associated three-dimensional frequency hyperplane. Indeed the three coordinate-pair planes cover frequencies with a zero component. A frequency with all three entries nonzero over F₃ has two equal entries, so it is a combination of the all-ones apex and the remaining coordinate. In the twisted tetrahedron make the indicated sign change first. The two hyperplanes together have 27+27−9=45 frequencies.

Fix now a nonzero z frequency k and nonzero w frequency l. A crossing two-port read must use one port from {z,a} and one from {w,b}. The remaining two-dimensional frequency on the shared edge is precisely one of

    0, k(1,1), l(1,ε), k(1,1)+l(1,ε).

For alignment this set has three points on one line. For twisting it has four distinct points. There are four choices of (k,l), giving 45+4·3 or 45+4·4. A third read on y allows any second shared frequency coordinate. In either sign class the set of first coordinates, {0,k,l,k+l}, is all of F₃. This proves complete three-read rational coverage.

## Exact integral certificate

There can be no torsion away from 3. Over Z[ω,1/3], where ω is a primitive cube root, the Fourier transform on the state space is invertible, and the span of all fiber indicators for any fixed choice of ports becomes the coordinate span of its frequencies. Their union is a direct summand. The base change is faithfully flat over Z[1/3], so any prime-to-3 torsion would remain visible.

The following exact replay performs minimum-valuation pivoting modulo 27 and again modulo 81 on the raw 81-column incidence matrix. At a pivot of v₃=e, all remaining entries are divisible by 3^e. Dividing only the elimination congruence by that power gives an invertible leading unit modulo the reduced modulus and legal integer row operations on the original matrix. The row clears its column below; column operations clear the rest of its row without changing the residual block. At both moduli the number of nonzero pivots is the rational rank just proved. This rules out any hidden factors divisible by 27; the residual dimensions are free.

```js
const mod=(x,q=3)=>(x%q+q)%q;
const vec=(n,d)=>Array.from({length:d},(_,i)=>Math.floor(n/3**i)%3);
const V=Array.from({length:81},(_,n)=>vec(n,4));
const key=v=>v.reduce((s,x,i)=>s+x*3**i,0);
const dot=(a,b)=>mod(a.reduce((s,t,i)=>s+t*b[i],0));
const base=[[1,0,0,0],[0,1,0,0],[0,0,1,0],[1,1,1,0],[0,0,0,1]];
function choose(F,d){if(!d)return [[]];return F.flatMap((f,i)=>choose(F.slice(i+1),d-1).map(z=>[f,...z]));}
function data(F,d){
 const rows=[], seen=new Set;
 for(const G of choose(F,d)){
  for(let n=0;n<3**d;n++){
   const u=vec(n,d), x=Array(4).fill(0).map((_,i)=>mod(G.reduce((s,g,j)=>s+u[j]*g[i],0)));
   seen.add(key(x));
  }
  const clusters=Array.from({length:3**d},()=>[]);
  V.forEach((v,i)=>clusters[key(G.map(g=>dot(g,v)))].push(i));
  for(const C of clusters)if(C.length)rows.push(Array.from({length:81},(_,i)=>+C.includes(i)));
 }
 return {rows,seen};
}
function vp(x){let e=0;while(x&&x%3===0){e++;x/=3}return x?e:99;}
function sn(A,Q){
 let i=0, h={};
 while(i<81){
  let P,R,e=99;
  for(let k=i;k<A.length;k++)for(let j=i;j<81;j++){const f=vp(A[k][j]);if(f<e)[P,R,e]=[k,j,f];}
  if(e===99){h.inf=81-i;break;}
  [A[i],A[P]]=[A[P],A[i]]; for(const z of A)[z[i],z[R]]=[z[R],z[i]];
  const q=Q/3**e, v=A[i][i]/3**e, inv=Array.from({length:q},(_,x)=>x).find(x=>mod(x*v,q)===1);
  for(let k=i+1;k<A.length;k++){
    if(!A[k][i])continue;
    const b=mod(A[k][i]/3**e*inv,q);
    for(let j=i;j<81;j++)A[k][j]=mod(A[k][j]-b*A[i][j],Q);
  }
  h[e]=(h[e]||0)+1;i++;
 }
 return h;
}
const cert=new Map([
 ["1,2",[57,45,9,3,24]],["2,2",[61,46,12,3,20]],
 ["1,3",[81,76,4,1,0]],["2,3",[81,76,5,0,0]]
]);
for(const b of [1,2])for(const d of [2,3]){
 const {rows,seen}=data(base.concat([[1,b,0,1]]),d);
 for(const modulus of [27,81]){
   const h=sn(rows.map(row=>row.slice()),modulus);
   const got=[seen.size,h[0]||0,h[1]||0,h[2]||0,h.inf||0];
   if(String(got)!==String(cert.get([b,d].join(","))))throw Error(got);
 }
 console.log({b,d,rank:seen.size,count:cert.get([b,d].join(","))});
}
```

## Odd-prime pair rank

The same two-read calculation works over every odd prime p for b=x+εy+w, and in fact for any second shared-edge coefficient vector with both entries nonzero. Call the coefficient vector aligned when it is proportional to (1,1). Each individual tetrahedron misses exactly (p−1)(p−2)(p−3) characters: the four augmented dual coordinates, with the fourth set to zero by translation, must be pairwise distinct. The overlap of the two within-tile frequency families is still the full p²-dimensional list of shared-edge frequencies. For nonzero k,l, a twisted chart has four distinct shared-edge points as before. Alignment has four except where the two nonzero increments agree or are negatives, when it has three. After normalizing proportional coefficients those are the distinct cases k=l and k=−l, for 2(p−1) collisions total. Thus the exact pair-read rank is

    2[p³ − (p−1)(p−2)(p−3)] − p² + 4(p−1)² − 2(p−1)·1_aligned.

In particular the twist opens exactly 2(p−1) extra rational characters. Direct frequency enumeration gives aligned/twisted ranks 233/241 at p=5, 529/541 at p=7, and 1481/1501 at p=11. The depth-three Smith table above is only the ternary result.
