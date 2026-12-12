# Arbitrarily many payer stars from one unrestricted tensor boundary

The [three-payer realization](https://github.com/eliottcassidy2000/math/commit/9236ab15731676ed4524f7f3b9f96cb9a2a02ff8) used locality through three units above the arm floor. There is another construction that realizes **any** finite Cartesian product of stars, with arbitrary leaf counts, without needing a longer locality theorem. The extra ingredient is one marked **boundary point in the seam** for each bill. All coordinate triangles remain legal. We do not assert chordlessness.

## Construction

Choose d distinct ternary tags of pairwise Hamming distance at least two. A parity-check code (coordinate sum zero mod three) supplies d tags using (1+\lceil\log_3 d\rceil) tag coordinates. The shared chart has the tag coordinates and one additional coordinate x. For tag i let Xᵢ be its full x-line, Pᵢ its sites with x=0,1, and cᵢ its site x=2.

In arm mode P, put P in both nonzero slices of one fresh private axis. Its short offer is P, filled by |P| vertical triangles. For bill i give kᵢ such arms with P=Pᵢ. If kᵢ is even, insert two singleton return arms to supply the missing copy of Pᵢ. These singleton returns are neutral; points from different tags can instead be paired in one neutral arm, since the pair is noncollinear. Finally put the d points cᵢ on the *actual* boundary, all private coordinates zero. Thus the XOR of the actual seam demand and the short offers is the union of the d full lines Xᵢ.

Each payer can switch its short offer by Xᵢ with one extra line: take the vertical triangle at cᵢ and one copy of Xᵢ in each nonzero slice. Or the common seam can supply Xᵢ itself. Any choice of suppliers gives a fill of size L+d, where L is the sum of the |P| over the private arms.

## A packing certificate forces locality at the exact minimum

From each arm's exterior boundary designate one point over each site of P. In a two-point arm, choose private trit 1 over the first site and trit 2 over the other. Also designate every seam boundary point cᵢ. These **L+d** designated vertices are pairwise at Hamming distance at least two. In one arm, the two vertices differ in a shared and a private coordinate; between different arms, they differ in both private coordinates. Seam marks have x=2, unlike every exterior mark, and differ pairwise in at least two tag coordinates.

Thus any triangle meets at most one designated vertex. Every designated vertex needs odd incidence, giving the sharp lower bound L+d. In a minimum every triangle hits one designated vertex and every designated vertex is hit once.

Now suppose a triangle hits an exterior mark in arm i and varies a **foreign** private axis j. Its two other points have both axes i and j active, at the same shared position. The only alternative designated vertex within one coordinate of either point is in arm j at that same shared position and with the corresponding j-trit. The old mark in arm i cannot support a second triangle. To cancel both exterior points would therefore require *two* designated vertices in arm j over the same shared position, which the construction never supplies. So no such triangle occurs. A triangle at a seam mark or using the mark's own arm is local. Even adding unused frozen axes to the ambient block creates no minimum excursion: a new active unused coordinate has no designated mark that can repair it. This proves locality at this minimum without a general L+d locality conjecture.

## Count the minima and read the graph

For a local arm taking vertical set T, let e be the minimum seam length of P XOR T. Its cost above |P| is at least |T|+2e−|P|, as the two off-zero slices each repair P XOR T. Its tensor is fixed and nonzero, so T is nonempty. For e≥2 the excess is strictly greater than e. For e=1, equality holds only when P is two points on the paid line. If e=0, equality is just the unique short offer. The d-line deficit has 3d distinct points and no other coordinate lines inside it, by the tag distance. Its only seam fill of length at most d is the set of d tagged lines. Thus at total surcharge d every arm payment obeys equality, and each bill has one independently chosen supplier.

A move between grid and private payer costs three replacements; between different private payers it costs five. Different bills change disjoint triangle sets, so costs add. Hence the budget-three graph is exactly `S_(k₁) □ ... □ S_(k_d)`. No absolute shtuka or prime-run claim is made.

## Literal unbounded amplification

Take d≥2, a prime p>d, and kᵢ=p−1 for every i. The star-product [Boolean chain law](https://github.com/eliottcassidy2000/math/commit/257680ae18f90789929eb3ae448d2702018cf56c) now gives an order (p^{d-1}) cyclic factor in a literal minimum-fill exchange graph. Its nonzero Laplacian eigenvalues contain at most one p digit: they are sums of d terms in {0,1,p}, so divisibility by p forces the number of 1 terms to be zero. Thus the gap between the spectral exponent and the Smith exponent is unbounded in these actual tensor boundaries.

For four 4-leaf stars, pair the neutral returns across tags. There are **84 flags on 24 axes, minimum size 44, and 625 minimum fills**. Direct modulo-625 elimination gives (C_5^2\oplus C_{125}^3) in the 5-primary critical group.

## Archive connections

- [Marked BCH parity banks](https://github.com/eliottcassidy2000/math/commit/de5c071c2f7e389693e6a4714841e115c7dc542d) suggested using only the distance guarantee the tensor needs. Distance two of the tags is enough to rule out extra seam lines.
- [Complement fixed points](https://github.com/eliottcassidy2000/math/commit/bba807b286f312f41f7bcc878233b58b81ab55ca) suggested distinguishing an averaged bound from a literal equality certificate. The designated vertices force every individual triangle in an optimum to carry a mark.
- [Pair-doubled Type II support](https://github.com/eliottcassidy2000/math/commit/c5b4e6a98edbbb008062ca57789b4d8b69e0f2f0) suggested testing the smallest two-coordinate support separately. The doubly active private points are exactly where off-chart cancellation would fail.

## Replay

This builds literal boundaries and all supplier fills for sample shapes, checks the nonadjacent mark packing and the exterior locking test, compares literal distances, and eliminates the four-star reduced Laplacian.

```js

function make(K){
 const d=K.length;let m=1;while(3**(m-1)<d)m++;
 const tags=Array.from({length:3**m},(_,i)=>[...i.toString(3).padStart(m,"0")].map(Number)).filter(v=>v.reduce((a,b)=>a+b,0)%3===0).slice(0,d);
 const S=tags.map(v=>[0,...v]), C=tags.map(v=>[2,...v]), arms=[];
 for(let i=0;i<d;i++)for(let j=1;j<=K[i];j++)arms.push({bill:i,leaf:j,points:[S[i],[1,...tags[i]]]});
 const even=K.flatMap((k,i)=>k%2===0?[i]:[]);
 for(let i=0;i<even.length;i+=2)for(let x=0;x<2;x++){
  const ps=even.slice(i,i+2).map(j=>[x,...tags[j]]);
  arms.push({bill:-1,leaf:0,points:ps});
 }
 const a=m+1,N=a+arms.length, makew=(x,i,c)=>{const w=[...x,...Array(arms.length).fill(0)];if(i>=0)w[a+i]=c;return w;};
 const B=new Set, marks=[];
 for(const x of C){const w=makew(x,-1,0);B.add(w.join());marks.push(w);}
 for(const [i,{points}] of arms.entries())for(const [j,p]of points.entries()){
  for(const t of [1,2])B.add(makew(p,i,t).join());
  marks.push(makew(p,i,j+1));
 }
 const MS=new Set(marks.map(w=>w.join()));
 for(let i=0;i<marks.length;i++)for(let j=0;j<i;j++)if(marks[i].filter((x,k)=>x!==marks[j][k]).length<2)throw Error("packing");
 for(const w of marks){
  const i=w.findIndex((x,k)=>k>=a&&x);
  if(i<0)continue;
  for(let j=a;j<N;j++)if(j!==i){
   let hits=0;
   for(const t of [1,2]){const z=w.slice();z[i]=0;z[j]=t;if(MS.has(z.join()))hits++;}
   if(hits>1)throw Error("exterior lock");
  }
 }
 const F=[],owners=[];
 function visit(X){
  if(X.length<d){for(let j=0;j<=K[X.length];j++)visit([...X,j]);return;}
  const out=new Set, W=new Set;
  function line(p,s){
   let a=p.slice();a[s]=0;out.add([s,...a].join());
   for(let t=0;t<3;t++){a[s]=t;const key=a.join();if(W.has(key))W.delete(key);else W.add(key);}
  }
  for(const [i,{bill,leaf,points}]of arms.entries()){
   if(bill>=0&&X[bill]===leaf){
    line(makew(C[bill],i,0),a+i);
    for(const t of [1,2])line(makew(S[bill],i,t),0);
   }else for(const p of points)line(makew(p,i,0),a+i);
  }
  for(let i=0;i<d;i++)if(!X[i])line(makew(S[i],-1,0),0);
  if(out.size!==marks.length||W.size!==B.size||[...W].some(x=>!B.has(x)))throw Error("fill");
  owners.push(X);F.push(out);
 }
 visit([]);
 const L=F.map((r,i)=>F.map((s,j)=>{
  const physical=[...r].filter(x=>!s.has(x)).length;
  const theory=owners[i].reduce((c,x,k)=>c+(x===owners[j][k]?0:!x||!owners[j][k]?3:5),0);
  if(physical!==theory)throw Error("physical distance");
  return physical===3?-1:0;
 }));
 for(let i=0;i<L.length;i++)L[i][i]=-L[i].reduce((a,b)=>a+b,0);
 return [N,B.size,marks.length,F.length,L];
}
for(const k of [[0],[3],[1,0],[2,3],[1,2,4],[0,0,1,0],[1,2,0,2]])make(k);
const v=make([4,4,4,4]);
if(v.slice(0,4).join()!=="24,84,44,625")throw Error("example");
const p=5,q=625,n=v[4].length-1,A=v[4].slice(1).map(r=>Int32Array.from(r.slice(1),x=>(x+q)%q));
function vp(t){let k=0;while(t%p===0){t/=p;k++;}return k;}
const vals=[];
for(let k=0;k<n;k++){
 let i=-1,j=-1,d=4;
 search:for(let x=k;x<n;x++)for(let y=k;y<n;y++)if(A[x][y]&&vp(A[x][y])<d){i=x;j=y;d=vp(A[x][y]);if(!d)break search;}
 if(i<0)throw Error("rank");
 [A[i],A[k]]=[A[k],A[i]];for(const r of A)[r[j],r[k]]=[r[k],r[j]];
 const D=p**d, u=A[k][k]/D,mod=q/D;let inv=1;while(u*inv%mod!==1)inv++;
 for(let x=k+1;x<n;x++)if(A[x][k]){
  const t=A[x][k]/D*inv%mod,w=A[k],r=A[x];
  for(let y=k;y<n;y++)if(w[y]){const z=r[y]-(t*w[y]%q);r[y]=z<0?z+q:z;}
 }
 if(d)vals.push(d);
}
if(vals.join()!=="1,1,3,3,3")throw Error("critical group");
console.log(v.slice(0,4),vals);

```
