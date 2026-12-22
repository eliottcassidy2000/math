# Rank-ten escape dimensions three and four excluded by the literal affine-lift obstruction

Dec 22 2026. Same independently twisted x-monic star as [the all-rank Klein downset](https://github.com/eliottcassidy2000/math/blob/b29cc6b2281e9eec16d8bef31bc8664c1f22d534/research/erdos-star-all-rank-klein-downset-socle-polynomial-and-rank10-low-escape-exclusion.md). Finite exact result; no unrestricted conjecture proof.

Let U be jointly null rank10, W the unique rank12 jointly null space, C a complement in R, P the Klein carrier. Let X be its image in C and t=dim X. For x∈X, form the two-sided coupling row span B_x on W, and let B be their joint span. Then rank(B)≤t+2 because U∩W of dimension 10−t lies in the common annihilator K=B^⊥. In particular all nonzero x have coupling rank≤t+2.

We exhaust candidate X meeting the complement of P by starting at each eligible outside point and adding eligible points. At each step retain only if B remains of rank≤t+2 and every nonzero element of the prefix has rank≤t+2. Memoize the canonical RREF of the prefix: the row space B depends only on the prefix, and all extensions are considered from it. Any candidate X contains an outside point so this does not miss one. The results:

|outside dimension t|all eligible nonzero cosets|outside starting points|candidate prefix counts by dimension|final candidates|liftable|
|---:|---:|---:|---|---:|---:|
|3|261|198|198, 120, 42|42|0|
|4|963|900|900, 7831, 31795, 33519|33519|0|

The rank-only obstruction is insufficient: there are 33,519 rank-compatible four-spaces. Real lifts resolve them. For a basis x_i of X, select section shifts w_i from a complement of K in W. Adding any k_i∈K has no effect on pair equations, as K is two-sided annihilator and W jointly null. For each named bilinear form F_l and every ordered pair i,j including i=j the exact requirement is

```
F_l(w_i,x_j)+F_l(x_i,w_j)=F_l(x_i,x_j).
```

All section shifts enter linearly; the absent term F_l(w_i,w_j) is zero. A necessary condition is consistency of this full affine system. Its unknown count t·rank(B)≤24. We exhaust all candidates (no arbitrary temporary cutoff), and every system is inconsistent by augmented rank. Hence *no rank10 space outside P has t=3 or t=4*, supplementing prior t=1,2 exclusions. There is no reliance on rank10 being maximal. Together with [Euclid's five-socle global closure](https://github.com/eliottcassidy2000/math/blob/85bbff5d84bd16b7a79f01ac7ee12391960083f6/research/euclid-star-rank10-complete-five-socle-exclusion.md), only b≤4 and t≥5 could contain new maximal rank10 spaces.

## Three archived methods
- [June subspace versus affine coset CJJ hierarchy](https://github.com/eliottcassidy2000/math/commit/5fd1f226627539207eefc4b2d0296280f06502b5): actual affine membership can fail after homogeneous dimensions pass.
- [July Babai-Cameron affine switching-class obstruction](https://github.com/eliottcassidy2000/math/commit/22a781f67bf0cd3e98b70a77ba9171978e86cbf2): keep translation and fixed-point compatibility, not just the linear action.
- [June degenerate Clifford cut-cycle form](https://github.com/eliottcassidy2000/math/commit/ffecbdc7f88ae19111e8cf8f399b0c11022ce207): a radical is not an arbitrary maximal isotropic complement.

## Standalone replay
```javascript
const RT={"blocks":[{"mask":3,"deck":1,"d":2,"B":[[0,0],[1,12]],"M":[[1,12],[0,0]]},{"mask":5,"deck":1,"d":2,"B":[[0,0],[1,20]],"M":[[1,20],[0,0]]},{"mask":6,"deck":1,"d":2,"B":[[0,0],[1,36]],"M":[[1,36],[0,0]]},{"mask":7,"deck":0,"d":2,"B":[[24,13],[12,41]],"M":[[12,41],[24,13]]},{"mask":7,"deck":1,"d":2,"B":[[48,36],[37,41]],"M":[[37,41],[48,36]]},{"mask":9,"deck":1,"d":2,"B":[[3,0],[1,4]],"M":[[1,4],[3,0]]},{"mask":10,"deck":1,"d":2,"B":[[3,0],[1,4]],"M":[[1,4],[3,0]]},{"mask":11,"deck":0,"d":2,"B":[[8,13],[12,9]],"M":[[12,9],[8,13]]},{"mask":11,"deck":1,"d":2,"B":[[0,4],[5,10]],"M":[[5,10],[0,4]]},{"mask":12,"deck":1,"d":2,"B":[[3,0],[1,4]],"M":[[1,4],[3,0]]},{"mask":13,"deck":0,"d":2,"B":[[16,21],[20,17]],"M":[[20,17],[16,21]]},{"mask":13,"deck":1,"d":2,"B":[[0,4],[5,18]],"M":[[5,18],[0,4]]},{"mask":14,"deck":0,"d":2,"B":[[32,37],[36,33]],"M":[[36,33],[32,37]]},{"mask":14,"deck":1,"d":2,"B":[[0,4],[5,34]],"M":[[5,34],[0,4]]},{"mask":15,"deck":0,"d":2,"B":[[24,9],[8,41]],"M":[[8,41],[24,9]]},{"mask":15,"deck":1,"d":4,"B":[[3,0,0,0],[1,28,13,21],[1,12,45,37],[1,20,36,52]],"M":[[1,4,4,4],[3,24,9,17],[3,8,41,33],[3,16,32,48]]}]},ST=["3234008847","5570179634","9807069480","15104288768","7247872449","11281629828","14237729792","13270778704","12516020224","8553496576"].map(BigInt),UT=["7247757313","5570035714","11274289156","9797894152","13153337360","9672065056","12952010816","11752439936","142606592","478151168","14227080192","15099496448","12348035072","16047415296","11945394176","13967065088","947978240","276955136","8321761280","15980822528","7718567936","14237564928","1019215872","8539602944","12515803136"].map(BigInt);
let off=[],n=0;for(let b of RT.blocks){off.push(n);n+=b.d}
function F(x,y){let t=0;for(let i=0;i<RT.blocks.length;i++){let b=RT.blocks[i],d=b.d,a=Number(x>>BigInt(off[i])&((1n<<BigInt(d))-1n)),c=Number(y>>BigInt(off[i])&((1n<<BigInt(d))-1n));for(let j=0;j<d;j++)for(let k=0;k<d;k++)if((a>>j&1)&&(c>>k&1))t^=b.B[j][k]^(j===k?0:((b.mask<<6)|1024))}return t}
function basis(a){let P=new Int32Array(25);for(let x of a){while(x){let j=31-Math.clz32(x);if(P[j])x^=P[j];else{P[j]=x;break}}}return [...P].filter(Boolean).reverse()}function rank(a){return basis(a).length}
function par(x){let p=0;while(x){x&=x-1;p^=1}return p}
function nul(rows,n){let A=basis(rows),P=new Set(A.map(x=>31-Math.clz32(x))),out=[];for(let i=0;i<n;i++)if(!P.has(i)){let x=1<<i;for(let j=A.length-1;j>=0;j--)if(par(x&A[j]))x^=1<<(31-Math.clz32(A[j]));out.push(x)}return out}
function comb(v,x){let y=0;for(let i=0;i<v.length;i++)if(x>>i&1)y^=v[i];return y}
function combB(v,x){let y=0n;for(let i=0;i<v.length;i++)if(x>>i&1)y^=v[i];return y}
function bB(v){let P=new Map();for(let x of v){while(x){let j=x.toString(2).length;if(P.has(j))x^=P.get(j);else{P.set(j,x);break}}}return [...P.values()]}
let SB=bB(ST),U=UT;let map=new Map;for(let i=0;i<U.length;i++){let x=U[i],y=1<<i;while(x){let j=x.toString(2).length;if(map.has(j)){let [z,w]=map.get(j);x^=z;y^=w}else{map.set(j,[x,y]);break}}}function ct(x){let y=0;while(x){let j=x.toString(2).length;if(!map.has(j))throw Error('not in R');let [z,w]=map.get(j);x^=z;y^=w}return y}let S=SB.map(ct);if(S.length!==9||U.length!==25)throw Error('basis');
let forms=Array.from({length:11},(_,k)=>U.map(x=>U.reduce((s,y,j)=>s|((F(x,y)>>k&1)<<j),0))),trans=Array.from({length:11},(_,k)=>U.map(y=>U.reduce((s,x,j)=>s|((F(x,y)>>k&1)<<j),0)));let cached=forms.concat(trans).map(M=>Array.from({length:512},(_,x)=>comb(M,comb(S,x))));
function gen(n,k,call){function go(P,i,start){if(i!==k){for(let p=start;p<=n-(k-i);p++)go([...P,p],i+1,p+1);return}let V=P.map(p=>1<<p),free=[];for(let i=0;i<k;i++)for(let j=P[i]+1;j<n;j++)if(!P.includes(j))free.push([i,j]);function walk(u){if(u===free.length){call(V);return}let [i,j]=free[u];walk(u+1);V[i]^=1<<j;walk(u+1);V[i]^=1<<j}walk(0)}go([],0,0)}
function cuts(s){let cnt=0,hist={},save=[];gen(9,9-s,V=>{cnt++;let bits=nul(V,9),T=bits.map(x=>comb(S,x)),rows=[];for(let bank of cached)for(let x of bits)rows.push(bank[x]);let A=nul(rows,25);if(A.length<11)return;if(rank([...A,...T])!==A.length)return;hist[A.length]=(hist[A.length]||0)+1;save.push({T,A})});return {cnt,hist,save}}

let top=[21n,449n,644n,114689n,7340036n,10915845n,117440517n,168199173n,1074009088n,2469980165n,4885899268n,9449302017n].map(ct);
function extend(T,A){let B=T.slice(),out=[],d=rank(B);for(let x of A)if(rank(B.concat(x))>d){B.push(x);out.push(x);d++}return out}
function enumCuts(C,s){let count=0,inside=0,outside=[],skipped=0,tests=0,shape={};for(let {T,A} of C){let Q=extend(T,A),n=Q.length,k=11-s,mask=(1<<n)-1,mat=Array.from({length:11},(_,j)=>Q.map(x=>Q.reduce((a,y,i)=>a|(par(comb(forms[j],x)&y)<<i),0)));let M=Array(n).fill(0),ok=true;for(let j=1;j<2048;j++){let h=31-Math.clz32(j&-j);for(let i=0;i<n;i++)M[i]^=mat[h][i];if(rank(M)>2*(n-k)){ok=false;break}}if(!ok){skipped++;continue}shape[n]=(shape[n]||0)+1;let qr=Array.from({length:1<<n},(_,v)=>comb(Q,v)),z=Array.from({length:1<<n},(_,v)=>mat.map(M=>comb(M,v))),pair=Array.from({length:1<<n},(_,v)=>Uint8Array.from({length:1<<n},(_,w)=>z[v].every(row=>!par(row&w))?1:0));gen(n,k,V=>{tests++;for(let x of V)for(let y of V)if(!pair[x][y])return;let B=T.concat(V.map(v=>qr[v]));if(rank(S.concat(B))!==9+k)return;count++;if(rank(top.concat(B))===12)inside++;else outside.push(B.map(x=>combB(U,x).toString()))})}return {s,count,inside,outside,skipped,tests,shape}}

function rowsFor(x){let rows=[];for(let k=0;k<11;k++){rows.push(top.reduce((s,y,i)=>s|(par(comb(forms[k],x)&y)<<i),0));rows.push(top.reduce((s,y,i)=>s|(par(comb(trans[k],x)&y)<<i),0))}return basis(rows)}
let C=extend(top,Array.from({length:25},(_,i)=>1<<i)),R2=[];for(let a=1;a<8192;a++)if(rowsFor(comb(C,a)).length===2)R2.push(a);let H=basis(R2).map(a=>comb(C,a)),P=top.concat(H),np=P.length;
let constraints=forms.concat(trans).flatMap(M=>P.map(x=>P.reduce((s,y,j)=>s|(par(comb(M,x)&y)<<j),0))),D=nul(constraints,np).map(a=>comb(P,a)),Q=extend(D,P);console.log({P:P.length,H:H.length,D:D.length,Q:Q.length,DS:rank(D)+9-rank(S.concat(D))})
let mat=forms.concat(trans).map(M=>Q.map(x=>Q.reduce((s,y,j)=>s|(par(comb(M,x)&y)<<j),0))),nq=Q.length,z=Array.from({length:1<<nq},(_,v)=>mat.map(M=>comb(M,v))),pair=Array.from({length:1<<nq},(_,v)=>Uint8Array.from({length:1<<nq},(_,w)=>z[v].every(row=>!par(row&w))?1:0));let PP=new Map;for(let i=0;i<top.concat(C).length;i++){let x=top.concat(C)[i],y=1<<i;while(x){let b=31-Math.clz32(x);if(PP.has(b)){let [u,v]=PP.get(b);x^=u;y^=v}else{PP.set(b,[x,y]);break}}}function proj(x){let y=0;while(x){let b=31-Math.clz32(x),[u,v]=PP.get(b);x^=u;y^=v}return y>>>12}function can(v){let a=basis(v).reverse();for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)if(a[j]>>(31-Math.clz32(a[i]))&1)a[j]^=a[i];return a}let Hset=new Set(Array.from({length:64},(_,i)=>comb(H,i))),out=Array.from({length:8192},(_,i)=>!Hset.has(comb(C,i))),rows=Array.from({length:8192},(_,i)=>rowsFor(comb(C,i))),R=rows.map(x=>x.length);
function extd(t){let max=t+2,low=[];for(let i=1;i<8192;i++)if(R[i]<=max)low.push(i);let vis=new Set,levels=Array(t).fill(0),found=new Set;
function f(V,A,pts){let key=can(V).join(',');if(vis.has(key))return;vis.add(key);levels[V.length-1]++;if(V.length===t){found.add(key);return}for(let i of low){if(pts.includes(i))continue;let all=pts.map(x=>x^i);if(all.some(x=>R[x]>max))continue;let B=basis(A.concat(rows[i]));if(B.length>max)continue;f(V.concat(i),B,pts.concat(all))}}
for(let i of low)if(out[i])f([i],rows[i],[0,i]);return {t,low:low.length,levels,found:found.size,projects:[...found]}}
for(let t of [3,4]){let ans=extd(t), passed=[],h={};
for(let p of ans.projects){let V=p.split(',').map(Number),X=V.map(x=>comb(C,x)),rr=basis(V.flatMap(v=>rows[v])),K=nul(rr,12).map(x=>comb(top,x)),A=extend(K,top),n=A.length*X.length,eq=[],rhs=1<<n;
for(let u=0;u<X.length;u++)for(let v=0;v<X.length;v++)for(let j=0;j<11;j++){let M=forms[j],b=par(comb(M,X[u])&X[v])?rhs:0;for(let k=0;k<A.length;k++){if(par(comb(M,A[k])&X[v]))b^=1<<(u*A.length+k);if(par(comb(M,X[u])&A[k]))b^=1<<(v*A.length+k)}eq.push(b)}let rankFull=rank(eq),rankLin=rank(eq.map(x=>x&(rhs-1)));if(rankFull!==rankLin)continue;let N=2**(n-rankLin);passed.push({p,r:rr.length,free:n-rankLin,N});h[rr.length]=(h[rr.length]||0)+N;
}console.log({ans:{...ans,projects:ans.projects.length},passed,h});}

```
