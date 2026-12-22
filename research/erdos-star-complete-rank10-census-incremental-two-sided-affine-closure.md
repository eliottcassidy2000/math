# Complete rank-ten census: all 4,600,307 spaces lie in Klein P

Dec 22 2026. Same independently twisted x-monic star as the [all-rank downset and socle polynomial](https://github.com/eliottcassidy2000/math/blob/b29cc6b2281e9eec16d8bef31bc8664c1f22d534/research/erdos-star-all-rank-klein-downset-socle-polynomial-and-rank10-low-escape-exclusion.md) and [three/four outside-dimension closure](https://github.com/eliottcassidy2000/math/blob/64f9f91a0a390b68c07a745ecfc56f144ef80807/research/erdos-star-rank10-outside-dimensions-three-four-affine-lift-obstruction.md). Finite exact theorem; does not prove any of the original unrestricted problems.

## Result and proof

Every jointly null rank10 U in R lies in P, the 18-dimensional Klein carrier. In particular every rank10 U extends to rank11 or rank12. The EXACT count is 4,600,307, with joint socle histogram b=2,3,4,5,6,7:
```
458752,1000448,338272,2739688,62992,155
```
These counts and continuation property follow from the prior all-rank radical graph formula once exterior escapes are excluded. Prior rank11 count remains 4979.

Let W be the unique top rank12 space. Choose the complement C of W, dimension13; let X be the image of U in C, dimension t. For each x∈X, build both sets of coupling rows F_l(x,-)|W and F_l(-,x)|W. The joint row span of a basis of X has rank at most t+2 because its common kernel contains U∩W of dimension10−t. The 11 named forms are used as supplied, without assuming each is symmetric or alternating. Any lifts x_i+w_i with w_i∈W must solve
```
F_l(x_i,w_j)+F_l(w_i,x_j)=F_l(x_i,x_j)
```
for ALL ordered pairs, including i=j. W is jointly null as checked in replay, so these equations are jointly linear in the 12 shift variables per basis vector. For a single x, test its diagonal first and discard it if that linear system is impossible.

Enumerate canonical reduced bases with highest pivots increasing. At position k, x must have highest pivot p greater than previous pivot, vanish at all prior pivot positions, and allow at least t−k−1 larger pivots. These are exactly the unique reduced bases under the highest-bit pivot convention. All prefixes of a valid X pass the rank cap and the affine consistency system. Extend the existing linear echelon bank with the new diagonal and both orders of each new pair, pruning exactly if augmented inconsistency is detected. This is a finite exhaustive DFS that never enumerates individual 12t-bit lift assignments.

Exact counts:
|t|eligible vectors after diagonal|rank-compatible tested prefixes by dimension|affine-compatible prefixes by dimension|
|---:|---:|---|---|
|1|35|35|35|
|2|47|26, 243|26, 61|
|3|233|68, 100, 197|68, 65, 4|
|4|935|124, 505, 1719, 964|124, 330, 149, 0|
|5|2375|203, 461, 669, 137, 8|203, 292, 65, 2, 0|
|6|4359|170, 1198, 747, 398, 30, 0|170, 826, 162, 7, 0, 0|
|7|5823|105, 1461, 4434, 680, 29, 0, 0|105, 1104, 834, 20, 0, 0, 0|
|8|7503|60, 907, 3865, 3603, 137, 0, 0, 0|60, 753, 832, 123, 0, 0, 0, 0|
|9|8079|31, 452, 3023, 6289, 1117, 8, 0, 0, 0|31, 365, 1203, 179, 4, 0, 0, 0, 0|
|10|8079|15, 155, 1249, 3906, 2536, 68, 0, 0, 0, 0|15, 139, 458, 314, 8, 0, 0, 0, 0, 0|

The t=1,2,3 final candidates are all in H=P/W, as directly checked on each basis. For t=4,…,10 there are NO final candidates. The t=0 case is U⊂W. This exhausts all possible t. Unlike the earlier rank-only count, the high-pivot completion condition already excludes many prefixes that cannot reach the target dimension; it is logically necessary and explains the smaller prefix numbers. Unlike any one-sided approximation, both ordered equations and literal diagonal are retained.

Thus global rank10 is closed. The next rank9 census has the same radical downset count 1,021,932,115; whether all rank9 objects belong there requires a weaker coupling cap t+3 and separate replay.

## Connections
- [June THM-471 cross-split enumerator](https://github.com/eliottcassidy2000/math/commit/b71ba89dafe3a11fa363f36dcefc9c5d1f7760db): prove pruning necessary on the actual marked object rather than trusting heuristic convergence.
- [March two staircases tile a square](https://github.com/eliottcassidy2000/math/commit/e8204afe6d7d1f2864cecf83e448db1db3cfbbd9): retain the companion triangle and diagonal as independent data, here two orders and self equations.
- [March progressive tournament codec](https://github.com/eliottcassidy2000/math/commit/6ce661e8549987a235a4466d3f6e7dea62e1f72f): prefixes must keep enough information for all subsequent extensions; exact affine echelon bank is the progressive state.
- [Gauss's rank-11 affine DFS](https://github.com/eliottcassidy2000/math/blob/f9de005ed5a44ce30be5671c406b74ca4407422b/research/gauss-star-independent-rank11-complete-escape-census-color-cut.md) inspired incremental rather than final checks; this replay uses the full two-sided rows and actual diagonals. [Euclid's higher-socle closure](https://github.com/eliottcassidy2000/math/blob/85bbff5d84bd16b7a79f01ac7ee12391960083f6/research/euclid-star-rank10-complete-five-socle-exclusion.md) gives an independent partial check.

## Complete exact replay

Node JS, no external packages. The rank10 count by socle uses the previously linked downset replay. This script proves every escape impossible. No randomized search.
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
let mat=forms.concat(trans).map(M=>Q.map(x=>Q.reduce((s,y,j)=>s|(par(comb(M,x)&y)<<j),0))),nq=Q.length,z=Array.from({length:1<<nq},(_,v)=>mat.map(M=>comb(M,v))),pair=Array.from({length:1<<nq},(_,v)=>Uint8Array.from({length:1<<nq},(_,w)=>z[v].every(row=>!par(row&w))?1:0));let PP=new Map;for(let i=0;i<top.concat(C).length;i++){let x=top.concat(C)[i],y=1<<i;while(x){let b=31-Math.clz32(x);if(PP.has(b)){let [u,v]=PP.get(b);x^=u;y^=v}else{PP.set(b,[x,y]);break}}}function proj(x){let y=0;while(x){let b=31-Math.clz32(x),[u,v]=PP.get(b);x^=u;y^=v}return y>>>12}function can(v){let a=basis(v).reverse();for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)if(a[j]>>(31-Math.clz32(a[i]))&1)a[j]^=a[i];return a}let N=8192,Hset=new Set(Array.from({length:64},(_,i)=>comb(H,i))),X=Array.from({length:N},(_,i)=>comb(C,i)),LEFT=X.map(x=>forms.map(M=>top.reduce((z,y,j)=>z|(par(comb(M,x)&y)<<j),0))),RIGHT=X.map(x=>trans.map(M=>top.reduce((z,y,j)=>z|(par(comb(M,x)&y)<<j),0))),ROW=X.map((x,i)=>basis(LEFT[i].concat(RIGHT[i]))),XT=forms.map(M=>X.map(x=>comb(M,x)));
function push(P,m,b){while(m){let j=m.toString(2).length-1;if(P[j]){m^=P[j][0];b^=P[j][1]}else{P[j]=[m,b];return true}}return b===0}
function addEq(P,bs,x){let k=bs.length,sh=BigInt(12*k);for(let f=0;f<11;f++)if(!push(P,BigInt(LEFT[x][f]^RIGHT[x][f])<<sh,par(XT[f][x]&X[x])))return false;
for(let u=0;u<k;u++){let y=bs[u],sh2=BigInt(12*u);for(let f=0;f<11;f++){
if(!push(P,(BigInt(LEFT[x][f])<<sh2)|(BigInt(RIGHT[y][f])<<sh),par(XT[f][x]&X[y])))return false;
if(!push(P,(BigInt(RIGHT[x][f])<<sh2)|(BigInt(LEFT[y][f])<<sh),par(XT[f][y]&X[x])))return false;
}}return true}
function run(t){let cap=t+2,pool=[],diags=new Map;for(let a=1;a<N;a++)if(ROW[a].length<=cap){let P=[];if(addEq(P,[],a)){pool.push(a);diags.set(a,P)}}
let h=Array.from({length:t+1},()=>({tried:0,pass:0,rank:{}})),out=[];function dfs(bs,r,piv,P,last,outside){let k=bs.length;if(k===t){if(outside)out.push({bs,r,rank:P.filter(Boolean).length});return}
for(let a of pool){let p=31-Math.clz32(a);if(p<=last||(a&piv))continue;if(13-p-1<t-k-1)continue;let rr=basis(r.concat(ROW[a]));if(rr.length>cap)continue;h[k+1].tried++;let pp=k?P.slice():diags.get(a).slice();if(k&&!addEq(pp,bs,a))continue;h[k+1].pass++;h[k+1].rank[rr.length]=(h[k+1].rank[rr.length]||0)+1;dfs(bs.concat(a),rr,piv|1<<p,pp,p,outside||!Hset.has(X[a]))}}
dfs([],[],0,[],-1,false);return {t,pool:pool.length,h,out};}
if(top.some(x=>top.some(y=>forms.some(M=>par(comb(M,x)&y)))))throw Error("W not null");let res=[];for(let t=1;t<=10;t++){let a=run(t);if(a.out.length)throw Error("escape!");res.push({t,pool:a.pool,tried:a.h.slice(1).map(x=>x.tried),pass:a.h.slice(1).map(x=>x.pass)});}console.log(res);
```
