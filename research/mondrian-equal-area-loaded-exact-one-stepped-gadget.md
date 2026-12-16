# An equal-area noncongruent loaded exact-one gadget

Combine the [loaded weighted clause](https://github.com/eliottcassidy2000/math/blob/35b9d361d3521a80a77d177a85dcc1a1dbf32717/research/mondrian-loaded-weighted-exact-one-clause.md), its [rational-root veto](https://github.com/eliottcassidy2000/math/blob/5b06c42e792ff428bd9fb8bf59097feb1d35e870/research/mondrian-loaded-exact-one-rational-obstruction.md), and the [perfect square ladder](https://github.com/eliottcassidy2000/math/blob/c11300ae133bc1e5d2b514e1c48814525500190a/research/mondrian-infinite-three-tile-closure-ladder.md).

**Result.** There is a fixed labelled stepped-region seam gadget with paired binary input ports and 2,985 equal-area tiles. Each true exact-one input allows an integer realization with all tiles pairwise noncongruent after one common rational-to-integer scaling. Each false input has no rational realization in the prescribed seam presentation, even after arbitrary rational changes of scale. The Boolean ports are externally supplied; this is not a square-tiling SAT reduction or a proof of P=NP.

## Change one port load and scale the adder

Use the same terminal pairs \((20b,56+20b)\) and the same adder reference ports \(26,50,20,56\). Replace the six input edge weights by 333, the first two reference weights by 396, and the other two by 75. This is a common scale on the original adder, so its uncoupled solution is still \(u=35+2s\) for Boolean sum \(s\). Keep the three unit-area clause edges from 27 to \(x\), and from \(x\) to \(u\) and 43. Replace the compensating edge by an edge from \(u\) to 289 of weight 42. Then at \(u=37,x=31\) the two load currents are \(1/6\) and \(42/252=1/6\) and cancel. For the other settings, the exact polynomial elimination works with the new weights: the primitive output polynomial has degree 12,14,12 for \(s=0,2,3\) respectively, its leading term is nonzero mod 31 and it has no root mod 31 in any of those three cases. Thus there is no rational solution there. This check avoids relying on whichever integer grid is introduced by the subdivision.

## Replace all fourteen weighted tiles by equal-area modules

For a macro edge of integer weight \(w\), take a unit-square perfect layout with \(w\) pieces, then stretch it affinely into the macro rectangle of area \(w\). Its tiles then have unit area. For weights \(333,396,75,42\) use the published ladder, since these counts all belong to \(42+3\mathbb Z_{\ge0}\). For unit weight the module is a single tile. The module totals are \(6\cdot333+2\cdot396+2\cdot75+3+42=2985\).

The macro rectangles pack into a stepped region in the accepted settings. At \(x=31\), place the width-\(1/12\) outgoing arm to height 43 on the far left and the width-\(1/6\) arm to \(u\) immediately to its right; the lower rectangle from 27 to 31 spans the two widths. Start the lower band reaching \(u\) at horizontal coordinate \(1/12\), with the arm from \(x\) leftmost. All other rectangles below \(u\) then start to the right of the lower rectangle from 27. Pack the rectangles above \(u\) side by side over the same full interval using the current balance. The arm to 43 is to the left of that interval. There are no overlapping interiors. Expanding each contained macro rectangle leaves the region unchanged. In the reverse direction each prescribed two-terminal subdivision compresses to its original weight, by the [area compilation law](https://github.com/eliottcassidy2000/math/blob/7a21104a54ef853ed4909b9de4b5ea2ade8ec353/research/mondrian-two-terminal-area-compilation-and-rational-lifts.md), so the rational veto is inherited.

For noncongruence, order the first four input edges as two low-bit port pairs, then the high-bit pair. Transpose the modules for the first of the two low-bit pairs only. The exact modular replay below proves that all 2,985 **oriented vertical lengths** are distinct: evaluate every rational length in a finite field, with nonzero denominators, and check pairwise distinct residues. This is stronger than merely checking inside each module. Each height is at most 252. Stretch the entire horizontal coordinate by \(63505=252^2+1\). Since unit-area tile width before stretching is the reciprocal of its height, every physical width is now larger than every physical height. No rotated collision is then possible, and equal oriented heights were already excluded. A common dilation clears the finite set of coordinate denominators, for all three accepted input assignments at once (they differ by renaming the bit ports). Irrationality at false inputs cannot be cleared by a rational dilation.

## Two executable certificates

The modular polynomial check is homogeneous-rational: since the leading coefficient is a unit mod 31, a rational root would give an affine root or a root at infinity, neither of which exists. For the length certificate, when a ladder module comes from a smaller square, the height changes by \(h\mapsto c/h\), and the three new heights are those in the cited ladder. The backwards evaluation tracks the running multiplier and whether an inversion is pending, so never constructs the enormous full rational denominators. The seed uses only height numerators from the pinned Lean example.

~~~js
{

const add=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]??0n)+(b[i]??0n));
const mul=(a,b)=>{const c=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return c;};
const sc=(a,b)=>a.map(x=>x*b),gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const mod=(x,p)=>(x%p+p)%p;
function poly(s){
 const A=new Map(); const b=(q,w)=>A.set(q,(A.get(q)??0n)+BigInt(w));
 for(let j=0;j<3;j++){const v=j<s?20:0;b(v,-333);b(v+56,-333);}
 b(26,-396);b(50,-396);b(20,-75);b(56,-75);b(289,-42);
 const ps=[...A.keys()];const D=ps.reduce((r,q)=>mul(r,[-BigInt(q),1n]),[1n]);
 const N=ps.reduce((r,q)=>add(r,sc(ps.filter(x=>x!==q).reduce((v,y)=>mul(v,[-BigInt(y),1n]),[1n]),A.get(q))),[0n]);
 const X=add(mul([-27n,1n],N),sc(D,-1n));
 let P=add(add(sc(mul(X,X),3n),sc(mul([-11n,1n],mul(N,X)),-2n)),sc(mul([-27n,1n],mul(N,N)),16n));
 const d=P.reduce(gcd,0n);P=P.map(a=>a/d);while(P.at(-1)===0n)P.pop();
 return P;
}
const prime=p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;};
const val=(P,x,p)=>P.reduceRight((a,b)=>mod(a*x+b,p),0n);
const res=[0,1,2,3].map(s=>{const P=poly(s);let reject=[];
  for(let p=2;p<=1000;p++)if(prime(p)){let q=BigInt(p);if(P.at(-1)%q!==0n&&Array.from({length:p},(_,i)=>i).every(i=>val(P,BigInt(i),q)!==0n))reject.push(p);if(reject.length>=3)break;}
 return {s,deg:P.length-1,reject,coeff:P.map(String)};
});

for(const [s,d] of [[0,12],[2,14],[3,12]]){
 const a=poly(s);
 if(a.length!==d+1||a.at(-1)%31n===0n)throw Error('leading coefficient');
 for(let x=0n;x<31n;x++)if(val(a,x,31n)===0n)throw Error('false input has no veto');
}
if(val(poly(1),37n,1009n)!==0n)throw Error('accepted input');
}
{
const seeds=[[715545600,1366041600],[374809600,1366041600],[357772800,1366041600],[345893625,1366041600],[337328640,1366041600],[321995520,1366041600],[314448750,1366041600],[306662400,1366041600],[295162560,1366041600],[293485500,1366041600],[292723200,1366041600],[281746080,1366041600],[268329600,1366041600],[266805000,1366041600],[256132800,1366041600],[245968800,1366041600],[234788400,1366041600],[223608000,1366041600],[220114125,1366041600],[213444000,1366041600],[200103750,1366041600],[184476600,1366041600],[167706000,1366041600],[161417025,1366041600],[146742750,1366041600],[125779500,1366041600],[114345000,1366041600],[73371375,1366041600],[66701250,1366041600],[61492200,1366041600],[55902000,1366041600],[49193760,1366041600],[46957680,1366041600],[44721600,1366041600],[42688800,1366041600],[42166080,1366041600],[40249440,1366041600],[38332800,1366041600],[37480960,1366041600],[36590400,1366041600],[35777280,1366041600],[34073600,1366041600]];

const P=(1n<<61n)-1n,C=new Map([[1,1n]]);
function inv(a){if(C.has(a))return C.get(a);let s=1n,v=BigInt(a);
 for(let e=P-2n;e;e>>=1n){if(e&1n)s=s*v%P;v=v*v%P;}C.set(a,s);return s;}
const mul=(a,b)=>a*b%P,frac=(a,b)=>[mul(BigInt(a),inv(b)),mul(BigInt(b),inv(a))];
const mods=[[333,37],[333,19],[333,37],[333,19],[333,17],[333,39],[396,11],[396,13],[75,17],[75,19],[1,4],[1,6],[1,12],[42,252]];
function heights(n){ if(n===1)return [[1n],[1n]];
 const B=inv(n),A=[[],[]];let p=1n,q=1n,sg=0;
 function put([h,j]){const D=sg?[j,h]:[h,j];A[0].push(mul(p,D[0]));A[1].push(mul(B,mul(q,D[1])));}
 for(let m=n;m>42;m-=3){
  const c=[mul(mul(BigInt(m-1),inv(m-2)),inv(m)),mul(mul(BigInt(m-2),BigInt(m)),inv(m-1))];
  for(const h of [[inv(m),BigInt(m)],c,frac(m-1,m)])put(h);
  p=mul(p,c[sg]);q=mul(q,c[1-sg]);sg=1-sg;
 }
 for(const [a,b] of seeds)put(frac(a,b));
 return A;
}
function trial(L){
 const buf=new Map();const S=mods.map(([w,d])=>{
   if(!buf.has(w))buf.set(w,heights(w*L));
   return buf.get(w).map(A=>new Set(A.map(h=>mul(h,BigInt(d)))));
 });
 const bad=[];
 for(let i=0;i<S.length;i++){
  for(let a=0;a<2;a++)if(S[i][a].size!==mods[i][0]*L)bad.push([i,a,i,a]);
  for(let j=i+1;j<S.length;j++)for(let a=0;a<2;a++)for(let b=0;b<2;b++){
   let z=S[i][a],w=S[j][b];if(z.size>w.size)[z,w]=[w,z];
   for(const x of z)if(w.has(x)){bad.push([i,a,j,b]);break;}
  }
 }
 let ts=-1;
 for(let t=0;t<1<<S.length;t++)if(bad.every(([i,a,j,b])=>((t>>i&1)!==a)||((t>>j&1)!==b))){ts=t;break;}
 return {L,ts,bad:bad.length,bad10:bad.filter(a=>a[0]>=10)};
}

const R=trial(1);
if(R.ts!==3 || mods.reduce((a,b)=>a+b[0],0)!==2985)throw Error('cross-module lengths');
}
~~~

Fixing the same bit across independent gadgets and closing an assembly into one square with no new congruences are still required. The construction resolves equal-area noncongruence for the *loaded local clause*, not the global wiring problem.
