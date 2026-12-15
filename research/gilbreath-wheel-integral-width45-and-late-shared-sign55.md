# Width 45 over the integers; width 55 if the common reflection is late

Take [Riemann's marked arc](https://github.com/eliottcassidy2000/math/blob/baf4ecd62a3881f5a257adbb1102392cc42d9be2/research/gilbreath-full-conductor-curried-rank.md), u on the units mod 255255 and (u−5141 mod 255255)≥127627. In this note a sequential read is a linear tensor train on CRT axes; it is not an adaptive query protocol on actual primes.

* For a **specified** arc, the optimal sequential width 45 is attained integrally. More strongly, in the native integer difference coordinates all nonzero Smith factors at every intermediate cut of the order 3,5,13,17,7,11 are 1. Therefore these cuts do not drop rank at any prime (including 2, 3, 5 and all the [Ogg primes](https://www.sciencedirect.com/science/article/pii/S0022314X15002048)).
* For a **single common reflection chosen after all prime reads**, preserve both the original functional A(u) and its reflection A(−u) until the last sign selection. The exact optimal shared width is **55**, over both Q and Z. The order 3,7,13,17,5,11 has profile 1,5,55,54,18, followed by output rank 2. All its nonzero Smith factors are again 1. There are 24 optimal orders over Q. If the common sign is known upfront, reflection is a product of local coordinate permutations and each option individually costs 45. This is not the protocol that allows an independent sign for each prime.

## Intrinsic lattice and exact verification

The integer kernel of all proper CRT margins is the tensor of the local augmentation lattices. For each axis, let r run over every unit other than its last unit s, and take e_r−e_s. These product differences are an integral basis of the kernel: the entries with no last units determine all others by the zero-sum equations, and their basis matrix has the identity at exactly those entries. Pairing the raw indicator with this basis gives an integer tensor, by successive differences. This is a different normalization from multiplying the rational orthogonal projection by 92160. It computes the same functional on the histogram-difference lattice.

For each chosen saturated cut, the replay exhibits several maximal square minors whose exact determinants have gcd one. This proves the Smith assertion without a search over primes. For the late sign, append an output index of size two (keep it on the unread side until all six CRT axes have been read). For every order, flattening ranks modulo 65521 lower-bound its rational width, and the scan gives at least 55. For the displayed optimal order, the dimensions themselves and the minors give the matching upper bound. Every rationally optimal order has modular width 55; for that width the scan's orders are dimensionally bounded by 55. A fixed sign has the width-45 lower bound in the source above.

Why an integral tensor train exists at the rational dimensions: at each cut take the rational span of the suffix rows, intersect with the ambient integer suffix lattice, and call this the state lattice. It is free of the required rank. Slicing a suffix at the next symbol maps this lattice integrally into the next one, since it maps each prefix row to a longer-prefix row. Choosing integral bases gives integral transition matrices. At the last cut apply the output read. No division by a possibly nonunit pivot is required. At the two selected orders the actual prefix rows already generate these saturated lattices, by the gcd-of-minors check. This is unrestricted integral transport; it is not [Heraclitus's different reassembly problem](https://github.com/eliottcassidy2000/math/blob/bd070ace160023f34d618034d28a5875a81eb225/research/gilbreath-rank45-antipodal-integral-gluing-and-petersen_20261215.md), which imposes separate sign eigensectors and really introduces 2- and 4-torsion.

## Petersen, torsion and the marked rail: separate tests

The [nine-clock exchange graph](https://github.com/eliottcassidy2000/math/blob/0d8544b5afd1590091fe17849e9db764a984969a/research/paley-nine-duad-exchange-six-petersens-and-final-spheres.md) is KG(6,2), with 45 edges; the induced Petersen graphs have 15. It has a genuine integral torsion test. Its Laplacian eigenvalues on the augmentation space are 5 (multiplicity 9) and 9 (multiplicity 5), so the critical group has order 3^9·5^8 and exponent dividing 45: L(14I−L)=45I on sum-zero vectors. The mod-3 and mod-5 full Laplacian ranks are 9 and 6. Subtract the one free null direction: the torsion generator counts are 5 and 8, respectively. Thus the critical group is Z/3 ⊕ (Z/9)^4 ⊕ (Z/5)^8. This corrects the ternary invariant factors in the first version; see [Cauchy’s independent verification](https://github.com/eliottcassidy2000/math/blob/040998937a2f72c2bf6b665e545eef2bdf819c22/research/petersen-nine-clock-critical-group-reduced-rank-correction.md). This differs from the torsion-free cokernels of the wheel's selected cuts. The equal dimension/edge count does not identify their group actions or import elliptic torsion. In particular the elliptic [rational torsion classification](https://www.math.columbia.edu/~goldfeld/Mazur-Goldfeld1978.pdf) governs a different group again.

The [two-sided signed rail](https://github.com/eliottcassidy2000/math/blob/4eddda5375d4a48eedb312faa3fa6fa26fc236c4/research/heraclitus_fermat_offset_bott_wedge_two_sided_collatz_rail_20261215.md) is the projective linear map diag(3,4) on [h:1]; the original affine corner stays the same on an integral chart only with the stated 4^j3^k divisibility. For k≥1 the integer matrix diag(3^k,4^k) has Smith factors (1,12^k); its square is the 9/16 ratio, whereas 9/4 is a different rational multiplier unless another chart is specified. Adjoining 1/6 makes the projective map invertible but does not reconcile a mismatched sign at 3 and 7 in the original integral CRT problem (and reduces away the 3-mark). In the signed wall at 21 the local residues −2 mod 3 and +2 mod 7 assemble to 16, not ±2 mod 21. Selecting a common sign is a global equality constraint, not a rank computed by forgetting labels. The 55-width proof is for the two reflected arc functionals under a late common sign and does not certify the rail or bound primes.

## Replay (JS)

```js
const ps=[3,5,7,11,13,17], ds=ps.map(p=>p-1), es=ps.map(p=>p-2), W=255255, M=92160, V=22275;
const a=new Int32Array(M),b=new Int32Array(M);
for(let u=1;u<W;u++){let j=0;for(const p of ps){const r=u%p;if(!r){j=-1;break;}j=j*(p-1)+r-1;}if(j>=0){a[j]=+((u-5141+W)%W>=127627);b[j]=+((W-u-5141+W)%W>=127627);}}
let A=a,B=b,dims=ds.slice(); for(let ax=0;ax<6;ax++){const d=dims[ax], tail=dims.slice(ax+1).reduce((a,b)=>a*b,1), block=tail*d; const nf=A.length/d*(d-1), z=new Int32Array(nf),w=new Int32Array(nf);let k=0;for(let i=0;i<A.length;i+=block)for(let x=0;x<d-1;x++)for(let j=0;j<tail;j++){z[k]=A[i+x*tail+j]-A[i+(d-1)*tail+j];w[k++]=B[i+x*tail+j]-B[i+(d-1)*tail+j];}A=z;B=w;dims[ax]--;}
function mat(mask,both){
 const m=es.reduce((s,e,i)=>mask>>i&1?s*e:s,1),n=V/m;
 const r=Array.from({length:m},()=>new Int32Array(n*(both?2:1)));
 for(let j=0;j<V;j++){let d=j,x=0,y=0,u=1,v=1; for(let i=5;i>=0;i--){let z=d%es[i];d=(d-z)/es[i];if(mask>>i&1){x+=u*z;u*=es[i];}else{y+=v*z;v*=es[i];}}r[x][y]=A[j];if(both)r[x][n+y]=B[j];}
 return r;
}
function rank(m,p){m=m.map(r=>Int32Array.from(r,x=>(x%p+p)%p));const nc=m[0].length,nr=m.length;
function pow(x,k){let y=1;while(k){if(k&1)y=y*x%p;x=x*x%p;k>>=1;}return y;}
let i=0;for(let j=0;j<nc&&i<nr;j++){let k=i;while(k<nr&&!m[k][j])k++;if(k===nr)continue;[m[i],m[k]]=[m[k],m[i]];let inv=pow(m[i][j],p-2);for(let k=i+1;k<nr;k++)if(m[k][j]){let s=m[k][j]*inv%p;for(let t=j;t<nc;t++)m[k][t]=(m[k][t]-s*m[i][t]%p+p)%p;}i++;}return i;
}
function tr(m){return Array.from({length:m[0].length},(_,j)=>Int32Array.from(m,r=>r[j]));}
function rr(mask,both,p){let m=mat(mask,both);if(m.length>m[0].length)m=tr(m);return rank(m,p);}
function perm(a){return a.length?a.flatMap((x,i)=>perm(a.filter((_,j)=>i!==j)).map(p=>[x,...p])):[[]];}
function select(raw,p,seed){
 const n=raw[0].length,m=raw.length,order=Array.from({length:n},(_,i)=>i); if(seed){for(let i=n-1;i>0;i--){seed=(Math.imul(seed,1664525)+1013904223)>>>0;let k=seed%(i+1);[order[i],order[k]]=[order[k],order[i]];}}
 const a=raw.map(r=>Int32Array.from(r,x=>(x%p+p)%p));const v=[];let r=0;
 const pow=(x,k)=>{let y=1;while(k){if(k&1)y=y*x%p;x=x*x%p;k>>=1;}return y;};
 for(let j=0;j<n&&r<m;j++){let c=order[j],i=r;while(i<m&&!a[i][c])i++;if(i===m)continue;[a[i],a[r]]=[a[r],a[i]];let z=pow(a[r][c],p-2);v.push(c);
  for(let t=r+1;t<m;t++)if(a[t][c]){let s=a[t][c]*z%p;for(let k=j;k<n;k++){let u=order[k];a[t][u]=(a[t][u]-s*a[r][u]%p+p)%p;}}
  r++;
 }
 return v;
}
function det(a){
 a=a.map(r=>r.map(BigInt));let s=1n,d=1n,n=a.length;for(let k=0;k<n-1;k++){let i=k;while(i<n&&!a[i][k])i++;if(i===n)return 0n;if(i!==k){[a[k],a[i]]=[a[i],a[k]];s=-s;}let v=a[k][k];for(let i=k+1;i<n;i++){for(let j=k+1;j<n;j++)a[i][j]=(v*a[i][j]-a[i][k]*a[k][j])/d;a[i][k]=0n;}d=v;}return s*a[n-1][n-1];
}
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;

const R=Array.from({length:64},(_,m)=>m===0?1:rr(m,true,65521));
let best=Infinity,count=0;
for(const seq of perm([0,1,2,3,4,5])){
 let m=0,w=Math.max(...seq.map(a=>R[m|=1<<a]));
 if(w<best){best=w;count=0;}if(w===best)count++;
}
if(best!==55||count!==24)throw Error("late sign");
for(const [b,masks,ranks,seeds] of [
 [false,[1,3,19,51,55],[1,3,33,45,9],[0,1,2,8,3]],
 [true,[1,5,21,53,55,63],[1,5,55,54,18,2],[0,5,7,3,4,1]]
]) for(let i=0;i<masks.length;i++){
 let a=mat(masks[i],b);if(a.length>a[0].length)a=tr(a);
 if(a.length!==ranks[i])throw Error("dimension upper");let g=0n;
 for(let s=0;s<=seeds[i];s++){
   let cols=select(a,65521,s);if(cols.length!==a.length)throw Error("minor");
   g=gcd(g,det(a.map(r=>cols.map(j=>r[j]))));
 }
 if(g!==1n)throw Error("nonprimitive "+masks[i]);
}
const v=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)v.push([i,j]);
const L=v.map((a,i)=>v.map((b,j)=>i===j?6:a.every(x=>!b.includes(x))?-1:0));
if(rank(L,3)!==9||rank(L,5)!==6)throw Error("graph torsion");

```
