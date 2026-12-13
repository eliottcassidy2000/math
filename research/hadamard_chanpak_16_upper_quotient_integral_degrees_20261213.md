# On the sixteen-vertex prime partner the quotient has degrees 1 and 7

For the board with H=69,721,183=7·9,960,169, the [upstairs integral calculation](https://github.com/eliottcassidy2000/math/commit/1d1b3f19bc4c09681ce6eeccbec5e399ee3ad24e) gives a simply connected wedge S³∨S⁴. The fixed subcomplex of the C₇ rotation is the edge spanned by the two fixed vertices. The [quotient is simply connected](hadamard_chanpak_fixed_spectator_flag_quotient_20261213.md). The claim here is stronger than agreement of Betti vectors: the quotient is itself homotopy equivalent to S³∨S⁴, but the quotient map acts by **absolute degree 1 on H₃ and 7 on H₄**.

Away from seven the quotient-chain coinvariants are exact by averaging. The integral homology groups upstairs in degrees 3 and 4 are free of rank one, so the odd-order group must act trivially there. Thus the quotient has the same ranks and no torsion away from seven. At the bad characteristic the direct quotient boundary ranks are (3,15,53,96,84,28,3) on the face counts (4,18,68,150,181,112,31,3). Because this gives the same mod-seven Betti vector, the universal coefficient theorem rules out seven-torsion as well. The simply connected integral wedge conclusion follows by the same ordinary then relative Hurewicz argument as upstairs.

The map itself is tested over F₇. For a chain map f:C→D, the rank of the induced map on H_k is the rank of the block matrix
```
[ d_C      0       ]
[ f        d_D,next]
```
minus rank(d_C) minus rank(d_D,next): the first projection accounts for im(d_C), and its kernel projects exactly to f(ker d_C)+im(d_D,next). The witnessed triples (rank d_C, rank d_D,next, rank block) are (371,96,468) for degree 3 and (678,84,762) for degree 4. So the map is nonzero mod seven in degree 3 and zero in degree 4.

After making chains relative to the fixed edge, the action on the remaining cells is free. The transfer adds the seven translates of a lift; its composite in either order is multiplication by seven on integral homology here, since the rotation acts trivially upstairs. Taking absolute values, the only possibilities for the rank-one map are 1 or 7. The mod-seven matrix test distinguishes them. In particular the quotient is **not** a homotopy equivalence, although the two spaces are homotopy equivalent and have identical homology groups. This is a second occurrence of the exact factor seven on the same prime-partner board, not a claim that homological degree generates its Hamiltonian count.

## Replay

The quotient face orbits are oriented by their unique transitive order. This makes orbit projection sign-preserving, and every face is counted with its original simplicial boundary sign. The displayed board and `rot` are checked to be equivariant.

```js
const A=[142,284,568,1136,2145,4163,8199,19326,22141,27771,22775,29039,25311,17855,32895,16383];
const n=A.length;
const rot=i=>i<7?(i+1)%7:i<14?7+(i-6)%7:i;
for(let i=0;i<n;i++)for(let j=0;j<n;j++)if((A[i]>>j&1)!==(A[rot(i)]>>rot(j)&1))throw "rotation";
const B=Uint16Array.from({length:1<<n},(_,x)=>0),C=new Uint16Array(1<<n),f=Array.from({length:n+1},()=>[]);
for(let s=1;s<1<<n;s++){let b=s&-s,i=31-Math.clz32(b);B[s]=B[s^b]|1<<rot(i);}
for(let s=1;s<1<<n;s++){let q=s;for(let i=0;i<7;i++){if(q<C[s]||C[s]===0)C[s]=q;q=B[q];}}
const OK=new Uint8Array(1<<n); OK[0]=1;
const src=new Uint8Array(1<<n);
for(let s=1;s<1<<n;s++)for(let t=s;t;t&=t-1){
 const b=t&-t,i=31-Math.clz32(b);
 if(OK[s^b]&&((s^b)&A[i])===(s^b)){
  OK[s]=1;src[s]=i;if(C[s]!==s)break;let c=0;for(let j=s;j;j&=j-1)c++;f[c].push(s);break;
 }
}

const all=Array.from({length:n+1},()=>[]);
for(let s=1;s<1<<n;s++)if(OK[s]){let k=0;for(let j=s;j;j&=j-1)k++;all[k].push(s);}
const mod=7, modn=a=>(a%mod+mod)%mod;
const div=a=>{let b=1;while(a*b%mod!==1)b++;return b;};
function matrixRank(cols){
 const piv=new Map();
 for(const r of cols){
  const c=new Map();
  const up=(i,a)=>{const v=modn((c.get(i)??0)+a);if(v)c.set(i,v);else c.delete(i);};
  for(const [i,a] of r)up(i,a);
  while(c.size){
   const i=Math.min(...c.keys()),a=c.get(i);
   if(!piv.has(i)){const b=div(a);piv.set(i,[...c].map(([i,v])=>[i,modn(v*b)]));break;}
   for(const [j,v] of piv.get(i))up(j,-a*v);
  }
 }
 return piv.size;
}
function rows(s,index,delta,project){
 const col=[];let sign=1;
 for(let t=s;t;t^=1<<src[t]){
  const z=s^(1<<src[t]);col.push([delta+index.get(project(z)),sign]);sign=-sign;
 }
 return col;
}
const id=s=>s,can=s=>C[s],indx=xs=>new Map(xs.map((x,i)=>[x,i]));
for(let k=1;k<=6;k++){
 const m=all[k].length,I=indx(all[k]),J=indx(f[k+1]);
 const X=all[k+1].map(s=>rows(s,I,0,id));
 const Y=f[k+2].map(s=>rows(s,J,m,can));
 const Z=X.map((r,i)=>r.concat([[m+J.get(can(all[k+1][i])),1]])).concat(Y);
 console.log([k,matrixRank(X),matrixRank(Y),matrixRank(Z)]);
}

```

Direct bad-characteristic Betti calculation (same initial face tables):
```js
function ranks(mod){
const R=[];const modn=a=>(a%mod+mod)%mod;
for(let d=2;d<=8;d++){
 const ix=new Map(f[d-1].map((s,i)=>[s,i])),piv=new Map();
 for(const s of f[d]){
  const c=new Map();let e=1;
  function up(i,term){const z=modn((c.get(i)??0)+term);if(z)c.set(i,z);else c.delete(i);}
  for(let t=s;t;t^=1<<src[t]){up(ix.get(C[s^(1<<src[t])]),e);e=-e;}
  while(c.size){
   const i=Math.min(...c.keys()),a=c.get(i);
   if(!piv.has(i)){let b=1;while(a*b%mod!==1)b++;piv.set(i,[...c].map(([j,v])=>[j,modn(v*b)]));break;}
   for(const [j,v] of piv.get(i))up(j,-a*v);
  }
 }
 R.push(piv.size);
}
const dims=f.slice(1,9).map(x=>x.length);
return {mod,faces:dims,ranks:R,betti:dims.map((c,i)=>c-(R[i-1]??0)-(R[i]??0))};
}
console.log(ranks(7));
if(ranks(7).betti.join()!=="1,0,0,1,1,0,0,0")throw "unexpected characteristic-seven ranks";

```
