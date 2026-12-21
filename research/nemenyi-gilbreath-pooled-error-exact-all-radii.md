# Exact noisy pooled clock for every integer radius

For the [two-driver Gilbreath comparison at 20,831,761](https://github.com/eliottcassidy2000/math/blob/ee2354e24a8af7ab4d2d59013fa8bfa62fb4f59f/research/lagrange-gilbreath-sharp-edge-noisy-pooled-congruence.md), the least modulus is **10 at error radius zero and 16e+11 at every integer radius e>=1**. This closes the all-radius limit of the earlier census through radius eight. The result concerns bounded numeric error in one pooled residue, not an arbitrary wrong report or infinite Gilbreath renewal.

Scale the drivers as A=a/2 and B=(b−1)/2. The observed point is (3,0) on the integer grid 0<=A<=6, 0<=B<=2. The safe cells are (2,1),(3,0),(3,1),(4,1),(6,1); all other cells give bad offsets (i,j) after translating by (3,0). For a modulus m and coefficients u,v, every bad offset must have u i+v j at circular distance at least D=2e+1 from zero.

## Four cells suffice for every radius

Suppose m<=8D+2 with e>=1, so D/m>=3/26. Reduce both coefficients modulo m and use simultaneous sign reversal to take 0<=u/m<=1/2. Every bad offset imposes a normalized strip
```
k + 3/26 <= i u/m + j v/m <= k + 1 - 3/26
```
for an integer k. The exact intersection test leaves four possible vectors of strip indices. They are the coordinatewise floors at (1/4,s/16), s=1,3,5,15. The replay scales the square by 26; it finds vertices by intersecting pairs of integer boundary lines and keeps a bounded intersection only if one such vertex satisfies every inequality. This finite certificate does not sample e or use floating point.

In a surviving cell put r=m−8D, U=4u−m, V=16v−sm. If 4i+sj−16k is 2, the exact lower strip constraint imposes 4iU+jV>=−2r; if that number is 14, the upper constraint imposes 4iU+jV<=2r. The resulting necessary inequalities, after dividing by two, give these intervals:
```
s= 1:            -r <= V <= min(r+2U, r-6U)
s= 3: max(2U-r,-6U-r) <= V <= min(4U+r,-4U+r)
s= 5: max(4U-r,-4U-r) <= V <= min(6U+r,-2U+r)
s=15: max(6U-r,-2U-r) <= V <= r
```
Thus r>=0. The outer cells require −r<=U<=r/3, the middle cells −r/5<=U<=r/3.

Now r is 0,1 or 2. We have U≡−r mod 4, and V≡−s(8+r) mod 16 since D is odd. For r=0 every cell forces U=V=0, contrary to V≡8 mod 16. For r=1 or 2, no U in the middle cells has the required residue. In the outer cells U=−r; then V=−r at s=1 and V=r at s=15. In both cases V differs by 8 from its required residue. Hence m>=8D+3.

The earlier construction m=16e+11, u=4e+3, v=3e+2 attains this. Each signed difference u i+v j−km has absolute slope at least 2 in e and at e=1 has magnitude at least 3 with the same sign as its slope. The relevant k are −1,0,1,2 since each pooled offset lies between −m and 2m. Thus each circular distance is at least 2e+1. At e=0, (m,u,v)=(10,3,1) works, and all smaller moduli fail by the clean census.

## Exact replay

```js
const bad=[[-3,0],[-3,1],[-3,2],[-2,0],[-2,1],[-2,2],[-1,0],[-1,2],[0,2],[1,0],[1,2],[2,0],[2,1],[2,2],[3,0],[3,2]], S=[1,3,5,15];
function feasible(A){
 for(let i=0;i<A.length;i++)for(let j=0;j<i;j++){
  const [a,b,c]=A[i],[d,e,f]=A[j];let q=a*e-b*d;
  if(!q)continue;let x=c*e-b*f,y=a*f-c*d;
  if(q<0){q=-q;x=-x;y=-y;}
  if(A.every(([u,v,w])=>u*x+v*y>=w*q))return true;
 }
 return false;
}
let R=[{A:[[1,0,0],[-1,0,-13],[0,1,0],[0,-1,-26]],K:[]}];
for(const [i,j] of bad){
 let T=[];
 for(const {A,K} of R)for(let k=-4;k<=5;k++){
  const B=A.concat([[i,j,26*k+3],[-i,-j,3-26*(k+1)]]);
  if(feasible(B))T.push({A:B,K:K.concat(k)});
 }
 R=T;
}
if(R.length!==4)throw Error("cell count");
for(let x=0;x<4;x++)
 if(R[x].K.some((k,q)=>k!==Math.floor((4*bad[q][0]+S[x]*bad[q][1])/16)))
  throw Error("cell labels");
for(let m=1;m<10;m++)for(let u=0;u<m;u++)for(let v=0;v<m;v++)
 if(bad.every(([i,j])=>(u*i+v*j)%m!==0))throw Error("clean lower bound");
if(!bad.every(([i,j])=>(3*i+j)%10!==0))throw Error("clean witness");
for(const [i,j] of bad)for(const k of [-1,0,1,2]){
 const s=4*i+3*j-16*k,c=3*i+2*j-11*k;
 if(Math.abs(s)<2||Math.abs(s+c)<3||Math.sign(s)!==Math.sign(s+c))
  throw Error("all-radius upper");
}
```

## Uniqueness at the optimal modulus

[Heraclitus independently obtained the all-radius lower bound](https://github.com/eliottcassidy2000/math/blob/c1e1264930270b5dbc978891ec729d7b78f4cfd1/research/heraclitus-gilbreath-pooled-noise-exact-modulus-all-radii.md). The same four cells also classify **all optimal coefficients**. For e>=2 and m=8D+3, one still has D/m>=3/26. Put r=3 in the table. In the outer cells U can only be −3 or 1, and V is forced to −3 at s=1 or 3 at s=15; neither is congruent to −11s mod 16. In the middle cells U=1. At s=5 this forces V=1, which is not congruent to −55 mod 16. At s=3 it forces V=−1, which agrees with −33 mod 16. Hence the unique representative with u/m<=1/2 is (u,v)=(4e+3,3e+2). Its simultaneous negative is the only other pair modulo m. At e=1 test the 27² pairs: the two are (7,5) and (20,22).
