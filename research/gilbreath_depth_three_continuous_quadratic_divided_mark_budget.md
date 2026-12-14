# Two divided directions reduce the continuous depth-three quadratic mark budget

Use [Shannon's integral 64-chamber shelling](https://github.com/eliottcassidy2000/math/blob/4d5b7e1134e27eedc79127001bdade11417291c5/research/gilbreath_depth_three_integral_shelling_continuous_even_repair_20261214.md) and the [physical depth-two all-degree repair](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/gilbreath-physical-octagon-integral-repair-four-degree-certificate.md). Keep the continuous mod-two diagonal sector \(C=R+2P\), where P is the continuous integral spline algebra on the actual depth-three fan and R is the common polynomial ring. Supply **all** the linear sections of C, equivalently the six genuine folds, the diagonal inputs, and Shannon's 25 extra doubled hats.

**Exact through degree two.** Allow divided reads on ambient tuples, and require the additional homogeneous quadratic marks themselves to belong to C. Then exactly **29** further quadratic marks are needed, rather than the ordinary-product budget 31. Only the read at 2 can save marks at this degree. The two new directions come from continuous read values; no assumption is made about generating the larger, discontinuous repaired-facet algebra.

## Isolate the continuous, mod-two-global portion of the divided output

Let B_2 be degree two of the ordinary algebra generated from the linear sections of C. It includes the diagonal quadratics, twice the products of a diagonal linear form with a linear spline, and 4P_2 (products of integral linear hats span P_2). The shelling gives
\[
C_2/B_2 \cong P_2/(2P_2+R_1P_1+R_2)\cong \mathbf F_2^{31}.
\]
Here the first isomorphism is halving the non-diagonal part after subtracting a diagonal value.

For h in P_1 put \(Q(h)=\psi_2(h)-2h^2=\delta_2(2h)\). Every quadratic divided contribution modulo B_2 is some Q(h): a common linear form changes it only by a diagonal quadratic and an ordinary product; repeated sums are additive modulo 4P_2 by the identity \(Q(h+k)-Q(h)-Q(k)=-4hk\). This also handles any cancellation of discontinuous intermediates in degree two. Higher primes have no homogeneous read in that degree. In particular a sum of read contributions lies in C_2 exactly when its one consolidated Q(h) does.

The continuity constraint on Q(h) is exactly continuity of \(\psi_2(h)\). An edge jump of h has the form \(c_l l\) for integer \(c_l\) and primitive raw-coordinate wall form l. Thus continuity requires a zero jump on every wall where \(l\nmid\psi_2(l)\). The global mod-two condition says all charts of \(h^2\) agree mod 2, hence all charts of h itself agree mod 2 by injectivity of squaring in a polynomial ring over F2. Therefore \(h=z+2k\) with z diagonal and k an integral linear spline whose jumps occur only on power-stable walls. Conversely every such k supplies the actual continuous value
\[
\delta_2(4k)=2\psi_2(k)-8k^2\in C_2.
\]
Its image in the 31-dimensional quotient is exactly the square of k modulo 2, further reduced by the global linear parameters. Thus an exact rank computation of this square image is both a lower and an upper bound for the savings.

## Exact square rank on the actual fan

The raw coordinates are the four named inputs; in consecutive difference coordinates the primitive normal (a,b,c) becomes (-a,a-b,b-c,c). A nonzero wall form of sum zero divides its coordinate-square image exactly when its support has size two. Indeed if three or more coefficients occur, eliminating one variable produces a nonzero cross term; for two coefficients their sum is zero and the difference of squares is divisible. On the 96 physical edges, 48 are stable. Impose equality of the two linear chart forms on the other 48 edges. Since the cones are unimodular, one integral equation suffices per edge: evaluate the old chart at the other cone's third ray. On the 34 integral ray values, the resulting matrix has 24 unit pivots and an integral kernel basis of rank 10.

Use the 130 degree-two face monomials, one square per ray and one product per edge, over F2. The three global parameters multiplied by all ray hats span rank 99. Append the squares of the ten stable kernel vectors; the rank becomes 101. Thus exactly two of the 31 indecomposable quadratic classes are reached by divided reads. They can be supplied by \(\delta_2(4k)\) for explicit stable k and completed by 29 doubled integral quadratic marks. Conversely each new quadratic mark can supply at most one of the other 29 classes. No cubic or higher-degree sufficiency is asserted.

## Exact replay

```js
const out=(()=>{

const U=[[1,0,0],[2,1,0],[1,1,0],[0,1,0],[0,1,1],[0,1,2],[0,0,1],[1,0,1]],rays=[],F=[];
function id(a){const s=a.join(",");let i=rays.findIndex(r=>r.join(",")===s);if(i<0){i=rays.length;rays.push(a)}return i}
for(const x of [1,-1])for(const y of [1,-1])for(const z of [1,-1]){const c=id([x,y,z]),b=U.map(w=>id([w[0]*x,w[1]*y,w[2]*z]));for(let i=0;i<8;i++)F.push([c,b[i],b[(i+1)%8]]);}
const cross=([a,b,c],[x,y,z])=>[b*z-c*y,c*x-a*z,a*y-b*x],dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0),det=(a,b,c)=>dot(a,cross(b,c));
const E=new Map;for(let k=0;k<F.length;k++)for(let t=0;t<3;t++){let [u,v]=[F[k][(t+1)%3],F[k][(t+2)%3]].sort((a,b)=>a-b),key=u+","+v;if(!E.has(key))E.set(key,{u,v,fc:[]});E.get(key).fc.push([k,F[k][t]]);}
const eq=[],stable=[],allPlanes=new Map;
for(const {u,v,fc} of E.values()){
 const [a,b,c]=cross(rays[u],rays[v]),n=[-a,a-b,b-c,c], good=n.filter(Boolean).length===2;
 const k=n.find(z=>z!==0);const l=n.map(z=>z/k).join(",");allPlanes.set(l,[1+(allPlanes.get(l)?.[0]??0),good]);
 if(good){stable.push([u,v]);continue;}
 const base=F[fc[0][0]],pts=base.map(i=>rays[i]),d=det(...pts),j=fc[1][1];
 if(Math.abs(d)!==1)throw Error(d);
 const w=pts.map((_,k)=>det(...pts.map((z,i)=>i===k?rays[j]:z))/d);
 let row=Array(rays.length).fill(0n);row[j]=1n;for(let i=0;i<3;i++)row[base[i]]-=BigInt(w[i]);eq.push(row);
}
function kernel(A,n){
 const V=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>BigInt(i===j)));
 const m=A.length,R=(i,j)=>{[A[i],A[j]]=[A[j],A[i]]},C=(i,j)=>{for(const row of [...A,...V])[row[i],row[j]]=[row[j],row[i]]};
 let k=0,diag=[];
 for(;k<Math.min(m,n);k++){
  let pick=null;for(let i=k;i<m&&!pick;i++)for(let j=k;j<n;j++)if(A[i][j]){pick=[i,j];break}
  if(!pick)break;R(k,pick[0]);C(k,pick[1]);
  for(;;){
   let go=false;
   for(let i=k+1;i<m;i++)if(A[i][k]){const q=A[i][k]/A[k][k];for(let j=k;j<n;j++)A[i][j]-=q*A[k][j];if(A[i][k])R(i,k);go=true;break}
   if(go)continue;
   for(let j=k+1;j<n;j++)if(A[k][j]){const q=A[k][j]/A[k][k];for(const row of [...A,...V])row[j]-=q*row[k];if(A[k][j])C(j,k);go=true;break}
   if(!go)break;
  }
  diag.push(Number(A[k][k]));
 }
 return {basis:Array.from({length:n-k},(_,i)=>V.map(row=>row[k+i])),diag};
}
const {basis,diag}=kernel(eq.map(a=>a.slice()),rays.length);
if(basis.some(v=>eq.some(row=>row.reduce((a,c,i)=>a+c*v[i],0n))))throw Error("kernel");
const vars=[...rays.map((_,i)=>i+","+i),...E.keys()];
const Lin=[];
for(let j=0;j<rays.length;j++)for(let k=0;k<3;k++){let v=0n;for(let i=0;i<rays.length;i++)if(rays[i][k]%2){const h=vars.indexOf([Math.min(i,j),Math.max(i,j)].join(","));if(h>=0)v^=1n<<BigInt(h);}Lin.push(v);}
const g2=basis.map(v=>v.reduce((a,c,i)=>a^((c&1n)<<BigInt(i)),0n));
function rank(AA){let B=new Map;for(let a of AA){while(a){const p=a.toString(2).length;if(B.has(p))a^=B.get(p);else{B.set(p,a);break}}}return B.size}
const out={rays:rays.length,edges:E.size,stable:stable.length,constraints:eq.length,rank:diag.length,diagonal:diag,basis:basis.length,sqRank:rank([...Lin,...g2])-rank(Lin),linearProducts:rank(Lin),planes:[...allPlanes]};
return out;
})();
if(out.stable!==48||out.rank!==24||out.basis!==10||out.linearProducts!==99||out.sqRank!==2||out.diagonal.some(x=>Math.abs(x)!==1))throw Error(out);
console.log(out);
```

This isolates the continuous global-mod-two repair. Allowing additional discontinuous marks or asking for the entire repaired facet algebra is a different problem, as is an integer-wall proof.


## No cubic mark is needed if the continuous, not-mod-two-global intermediate is retained

Under the same ambient-read convention the **entire continuous even sector is recovered with 25 linear and 29 quadratic additions, and no cubic addition**. Only the read at 2 is needed. After the quadratic repair, ordinary products of doubled linear and doubled quadratic hats give 4P_3. After adding diagonal multiples, the remaining degree-three quotient is one-dimensional over F2 by the shelling. Choose a stable linear spline k whose square has nonzero class in degree two of P/(2P+R_+P) (one exists by the exact rank-two calculation). Because this is the face algebra of a simplicial sphere with a linear system of parameters, the pairing between degrees one and two into degree three is perfect over F2. Alternatively the explicit binary matrix check below supplies the pairing witness without using that theorem. There is a ray hat g such that \(gk^2\) is the nonzero top class.

Now \(\delta_2(2k)=\psi_2(k)-2k^2\) is continuous by the stable-jump condition. It need not be one global polynomial mod 2, and is retained as an intermediate. Multiplication by the already available \(2g\) yields the valid element
\[
2g\,\delta_2(2k)\ \in C_3.
\]
After halving and taking the top mod-two class its value is \(gk^2\ne0\). This fills the only remaining cubic direction. The shelling generates C over the diagonal ring through degree three, so nothing new is required in higher degrees. This is a containment/recovery statement about C inside the ambient divided closure, not a claim that the intermediate algebra itself remains in C. If every intermediate is required to remain globally equal mod 2, this cubic construction does not apply.

Explicit replay: run the preceding matrix code up to (but not including) its final `return out`, then substitute the following to find the witness. The global linear parameters multiplied by all degree-two face monomials have rank 289 in the 290-dimensional cubic space. The first stable kernel vector k paired with the hat on ray (0,0,1) raises that rank to 290.

```js
const m3=[];for(let i=0;i<rays.length;i++)m3.push([i,i,i]);
for(const {u,v} of E.values()){m3.push([u,u,v]);m3.push([u,v,v]);}
for(const f of F)m3.push(f.slice().sort((a,b)=>a-b));
const key=a=>a.slice().sort((a,b)=>a-b).join(","), M3=new Map(m3.map((a,i)=>[key(a),i]));
const m2=[...rays.map((_,i)=>[i,i]),...[...E.values()].map(({u,v})=>[u,v])];
const K3=[];
for(let d=0;d<3;d++)for(const mon of m2){
 let b=0n;
 for(let j=0;j<rays.length;j++)if(rays[j][d]&1){
  const i=M3.get(key([...mon,j]));if(i!==undefined)b^=1n<<BigInt(i);
 }
 K3.push(b);
}
const j=rays.findIndex(r=>r.join(",")==="0,0,1"); let w=0n;
for(let i=0;i<rays.length;i++)if(basis[0][i]&1n){
 const k=M3.get(key([i,i,j]));if(k!==undefined)w^=1n<<BigInt(k);
}
if(m3.length!==290||rank(K3)!==289||rank([...K3,w])!==290)throw Error("cubic witness");
return {basis:0,hat:rays[j],rank:rank([...K3,w])};
```
