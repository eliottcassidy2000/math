# Stretch eight needs 46 lattice sites, not the face-count bound 45

At maximum clearance \(\sqrt3\), the standard balanced \((8,8,8)\) honeycomb cell in the triangular lattice has exact minimum index **46**, hence area \(23\sqrt3\). This is one site above the triangle lower bound 45, and two sites below [Shannon's symmetric minimum 48](https://github.com/eliottcassidy2000/math/commit/644715a9e7a7279d9f4ea1d649df2b58f282bdb4). The first eight balanced minima in this lattice class are \(3,9,18,21,28,35,39,46\). This adds the eighth value to the [earlier exact stretch-three fan calculation](https://github.com/eliottcassidy2000/math/blob/890163151192696429698187cbb8b15168493d60/05-knowledge/results/hadamard_honeycomb_exact_three_stretch_lattice_and_eisenstein_obstruction_20261211.md) and the later five/six cases; it does not address general nonlattice cells.

One witness uses the absolute direction words \(\texttt{00050122}\), \(\texttt{23322234}\), \(\texttt{45005000}\), in direction numbering \(1,\omega,\omega-1,-1,-\omega,1-\omega\). The period vectors are \((-10,1),(4,-5)\) in axial lattice coordinates, determinant 46. There are exactly 23 occupied sites and 24 unit contacts in the period torus.

**Finite certificate.** At each cubic branch the maximum clearance forces the directions to form a \(120^\circ\) triad. Normalize the first to \((0,2,4)\); the last-link directions must be a permutation of one of the two alternating triads. Generate every arm of the desired length, retaining only those with no nonconsecutive vertices at distance zero or one. A turn exceeding \(60^\circ\) is impossible, so the restricted step generator cannot omit any faithful cell. The displacement differences \(A,B\) generate the periods. In the final contact test use the residue key \((\det(x,B),\det(A,x))\bmod|\det(A,B)|\), reject aliasing, and test all six directions at every occupied site. Exactly \(2(r+s+t)\) directed contacts certify that no extras were added. All indices below 45 are excluded by the face count, and the code below excludes 45; the array shows the actual index-46 witness. This is an exact integer comparison rather than a sampling of packings.

~~~js
const D=[[1,0],[0,1],[-1,1],[-1,0],[0,-1],[1,-1]],add=(a,b)=>[a[0]+b[0],a[1]+b[1]],sub=(a,b)=>[a[0]-b[0],a[1]-b[1]],det=(a,b)=>a[0]*b[1]-a[1]*b[0],norm=([x,y])=>x*x+x*y+y*y,mo=(x,n)=>(x%n+n)%n;
function opts(r,t){const out=Array.from({length:6},()=>[]);function rec(V,prev,w){if(w.length===r){out[prev].push({V:V.slice(1,-1),z:V.at(-1),w:w.join("")});return}
for(let k of [(prev+5)%6,prev,(prev+1)%6]){let q=add(V.at(-1),D[k]);if(V.slice(0,-1).some(p=>norm(sub(q,p))<=1))continue;rec([...V,q],k,[...w,k]);}}rec([[0,0],D[t]],t,[t]);return out;}
const perm=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
function solve(R,lo,hi){let os=R.map((r,i)=>opts(r,2*i)),best=hi+1,wit=null,total=0,skips=0;
 const E=2*R.reduce((x,y)=>x+y,0);let n=R.reduce((x,y)=>x+y,0)-1;
 for(let rot=0;rot<2;rot++)for(let p of perm){let O=os.map((G,i)=>G[rot+2*p[i]]);
 for(let x of O[0])for(let y of O[1])for(let z of O[2]){
 const A=sub(y.z,x.z),B=sub(z.z,x.z),M=Math.abs(det(A,B));if(M<lo||M>=best)continue;
 total++;
 const key=v=>mo(det(v,B),M)*M+mo(det(A,v),M);
 const pts=[[0,0],x.z,...x.V,...y.V,...z.V],S=new Set(pts.map(key));if(S.size!==n)continue;
 let e=0;for(let v of pts){for(let w of D)e+=Number(S.has(key(add(v,w))));if(e>E)break;}
 if(e!==E)continue;best=M;wit={w:[x.w,y.w,z.w],A,B};if(M===lo)return {R,best,wit,total};
 }}return{R,best,wit,total};}
const a=solve([8,8,8],45,72);
if(a.best!==46)throw Error("wrong optimum");
console.log(a);
~~~
