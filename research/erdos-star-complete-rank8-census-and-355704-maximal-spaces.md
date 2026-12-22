# Complete rank-eight census: 355,704 new maximal spaces

Dec 22 2026. Same independently twisted x-monic star as [rank-nine census](https://github.com/eliottcassidy2000/math/blob/636bd0595284294ae9e0e20239b4825f14887a0a/research/erdos-star-complete-rank9-census-9288-new-maximal-spaces-and-socle-escape.md). Exact finite theorem, not an unrestricted conjecture proof.

## Result

There are exactly **58,371,696,467** admissible rank-eight spaces. Of these, 58,366,630,163 are in Klein P and extend to rank11/12. Of the 5,066,304 outside P, exactly **355,704 are maximal**, in contrast to 9,288 maximal rank-nine spaces. No outside projection has dimension >6; the three deepest dimension-six projected addresses have 8192 lifts each (24,576 total), all maximal. The full rank-eight socle population b=0…8 and maximal outsider histogram:
```
global={"0":"4295123200","1":"22635460160","2":"15502882784","3":"14363853136","4":"1547634032","5":"26635544","6":"103920","7":"3180","8":"511"}
maximal={"0":"57600","1":"116928","2":"98400","3":"54016","4":"23160","5":"5304","6":"288","7":"8"}
```

## Affine exterior census

For projection X to R/W of dimension t, the joint two-sided coupling row span has rank r≤t+4. Use the exact canonical incremental affine DFS, as in previous closures, with this cap. For each compatible X meeting outside P, let K be the common annihilator in W, k=12−r. The intersection J=U∩W has dimension j=8−t. Any candidate with r<t+3 would extend to rank10 outside P by adding K, already impossible. All recorded exterior addresses have r=t+3 or t+4.

|t|feasible prefix counts by dimension|outside projected X|spaces r=t+3|spaces r=t+4|
|---:|---|---:|---:|---:|
|1|233|198|61200|3312|
|2|483, 3870|3809|308864|63280|
|3|613, 3667, 3303|3299|2862720|145744|
|4|534, 4443, 4983, 1035|1035|1238016|129216|
|5|417, 10907, 9942, 1647, 52|52|184320|45056|
|6|235, 8806, 7966, 1800, 84, 3|3|0|24576|
|7|127, 5078, 20870, 1465, 161, 0, 0|0|0|0|
|8|63, 2375, 20731, 5497, 111, 0, 0, 0|0|0|0|

For fixed X, let e be rank of the full affine section equation matrix in 12t unknowns. Solutions modulo K have size 2^(tr−e); each choice of J contributes 2^(t(k−j)) extra section maps. Gaussian counting gives the exact count
```
[ k j ]_2 · 2^(t(12−j)−e).
```
The rank r=t+3 and t+4 population sums are 4,655,120 and 411,184 respectively. The first group all extend to rank9 by adding K. The second group needs a different test.

## Socle polynomial: split the section maps before counting

Let S be the 9-dimensional ordinary socle, K0=K∩S of dimension a. Solve the affine equation in a complement of K in W. For each solution let T=span(K,x_i+w_i). Its compatible projected socle has dimension q=dim(T∩(S+K))−k. Equivalently q=9+k+t−a−dim(S+T), and q≤2 because S projects to just two dimensions in R/W. For fixed J with h=dim(J∩K0), its choices are
```
[a h]_2 [k−a j−h]_2 2^((a−h)(j−h)).
```
A map X→K/J restricts on the q compatible directions and projects into K/(J+K0), dimension z=k−j−a+h. If that last map has rank l then b=h+q−l. Its count is [z l]_2 product_{i<l}(2^q−2^i) times 2^(t(k−j)−qz), multiplied by the number of J choices. Any fixed S section only translates the restriction, so it does not change its rank distribution. This gives exact socle weights without enumerating all 5 million lifts. The complete exterior joint histogram (t,r,b):
```
{"1,5,3":"2400","1,4,3":"34560","1,4,4":"2160","1,5,5":"672","1,5,4":"240","1,4,6":"22860","1,4,7":"1617","1,4,8":"3","2,6,2":"49056","2,6,3":"6544","2,5,2":"247296","2,5,3":"56160","2,5,4":"1344","2,6,4":"4224","2,6,5":"3240","2,6,6":"216","2,5,6":"2032","2,5,7":"1524","2,5,8":"508","3,7,1":"66048","3,7,2":"49728","3,6,1":"1824768","3,6,2":"985984","3,6,3":"51968","3,7,3":"14304","3,7,4":"14640","3,7,5":"992","3,7,6":"24","3,7,7":"8","4,8,0":"57600","4,8,2":"14976","4,8,1":"23616","4,7,1":"958464","4,7,2":"279552","4,8,3":"29472","4,8,4":"3360","4,8,5":"144","4,8,6":"48","5,9,2":"19968","5,9,1":"18432","5,9,3":"5632","5,8,0":"98304","5,8,1":"86016","5,9,4":"768","5,9,5":"256","6,10,1":"18432","6,10,2":"6144"}
```

## Maximality and the mixed-rank incidence

An r=t+4 rank8 U has J=K, so cannot extend in the same projected address. Any rank9 extension lies outside P and must have projection Y of dimension t+1. By rank9 closure its common kernel has dimension 9−(t+1)=8−t=dim K. Thus U is exactly the preimage of a hyperplane X⊂Y with the *same* coupling rank as Y, and X itself outside H. Enumerate all 9,288 rank9 actual lifts and only such hyperplanes of their projected addresses. Canonicalize the resulting actual rank8 bases (not only projected addresses). This yields exactly 55,480 distinct r=t+4 lower spaces beneath rank9, with 61,048 parent incidences. The parent degree census by (t,degree):
```
{"1,1":696,"1,7":48,"2,1":20344,"2,3":1728,"2,5":168,"2,2":768,"2,9":48,"3,1":22080,"4,1":9600}
```
And their joint (t,b) census:
```
{"1,3":672,"1,4":72,"2,2":19392,"2,3":3664,"3,2":22080,"4,1":9600}
```
All others in r=t+4 are maximal, since any extension to rank≥9 contains a rank9 extension. Consequently 411,184−55,480=355,704. Their complete (t,b) histogram is:
```
{"1,3":"1728","1,5":"672","1,4":"168","2,2":"29664","2,3":"2880","2,4":"4224","2,5":"3240","2,6":"216","3,1":"66048","3,2":"27648","3,3":"14304","3,4":"14640","3,5":"992","3,6":"24","3,7":"8","4,0":"57600","4,2":"14976","4,1":"14016","4,3":"29472","4,4":"3360","4,5":"144","4,6":"48","5,2":"19968","5,1":"18432","5,3":"5632","5,4":"768","5,5":"256","6,1":"18432","6,2":"6144"}
```
In particular the new maximal population is not the whole exterior. This is the literal higher-rank attachment test beyond the previously closed rank-nine metagraph.

## Three archival mechanisms
- [July tree-rank discord and arborescence fiber split](https://github.com/eliottcassidy2000/math/commit/eec0a38a94cfde7f2f7378f902b1115e132e05e1): the determinant shadow and actual fiber are separate.
- [July blue/black merged metagraph transition](https://github.com/eliottcassidy2000/math/commit/de86e4ea54d9bd8c4d7d641f97090709cf0729d6): structural thresholds can introduce a new kind of object not represented at the previous rung.
- [July exact relation-lock and mediant triple count](https://github.com/eliottcassidy2000/math/commit/f2bcba104d04c08488d71e70e1ea7b975a07f744): retain actual coefficient conditions and count after imposing them.
- Hardy's global rank9 metagraph and Parmenides's six deep cube result motivate retaining actual parent incidence and projection separately, not just the size of each state family.

## Replay 1: rank-eight complete exterior plus socle

Independent Node JS script: exact 13-bit canonical prefix scan, BigInt affine elimination, basic Gaussian count.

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
function run(t){let cap=t+4,pool=[],diags=new Map;for(let a=1;a<N;a++)if(ROW[a].length<=cap){let P=[];if(addEq(P,[],a)){pool.push(a);diags.set(a,P)}}
let h=Array.from({length:t+1},()=>({tried:0,pass:0,rank:{}})),out=[];function dfs(bs,r,piv,P,last,outside){let k=bs.length;if(k===t){if(outside)out.push({bs,r,rank:P.filter(Boolean).length});return}
for(let a of pool){let p=31-Math.clz32(a);if(p<=last||(a&piv))continue;if(13-p-1<t-k-1)continue;let rr=basis(r.concat(ROW[a]));if(rr.length>cap)continue;h[k+1].tried++;let pp=k?P.slice():diags.get(a).slice();if(k&&!addEq(pp,bs,a))continue;h[k+1].pass++;h[k+1].rank[rr.length]=(h[k+1].rank[rr.length]||0)+1;dfs(bs.concat(a),rr,piv|1<<p,pp,p,outside||!Hset.has(X[a]))}}
dfs([],[],0,[],-1,false);return {t,pool:pool.length,h,out};}

let results=[];for(let t=1;t<=8;t++){let a=run(t);results.push(a);console.log({t,pool:a.pool,pass:a.h.slice(1).map(x=>x.pass),outside:a.out.length});}let records=results.filter(x=>x.out.length);
let H8={},soc={},baseCnt={};function G(n,k){if(k<0||k>n)return 0n;let a=1n,b=1n;for(let i=0;i<k;i++){a*=(1n<<BigInt(n-i))-1n;b*=(1n<<BigInt(k-i))-1n}return a/b}function pow(a){if(a<0)throw Error('negative exponent');return 1n<<BigInt(a)}function pb(x){let y=0;while(x){x&=x-1n;y^=1}return y}
for(let {t,out} of records)for(let {bs,r,rank:expectedRank} of out){
if(r.length<t+3||r.length>t+4)throw Error('rank');let K=nul(r,12).map(x=>comb(top,x)),A=extend(K,top),d=A.length,n=t*d,P=[];
let XX=bs.map(x=>X[x]);for(let i=0;i<t;i++)for(let j=0;j<t;j++)for(let l=0;l<11;l++){let bits=0n;for(let k=0;k<d;k++){if(par(comb(forms[l],XX[i])&A[k]))bits^=1n<<BigInt(j*d+k);if(par(comb(forms[l],A[k])&XX[j]))bits^=1n<<BigInt(i*d+k)}if(!push(P,bits,par(comb(forms[l],XX[i])&XX[j])))throw Error('bad consistency');}
let k=K.length,jdim=8-t,a=9+k-rank(S.concat(K)),qHist={};let free=[];for(let i=0;i<n;i++)if(!P[i])free.push(i);if(free.length!==t*d-expectedRank)throw Error('bad dimension');
for(let m=0;m<2**free.length;m++){let z=0n;for(let i=0;i<free.length;i++)if(m>>i&1)z|=1n<<BigInt(free[i]);for(let i=0;i<n;i++)if(P[i]&&pb(z&P[i][0])!==P[i][1])z^=1n<<BigInt(i);
let V=XX.map((x,i)=>x^comb(A,Number(z>>BigInt(i*d)&((1n<<BigInt(d))-1n))));let q=9+k+t-a-rank(S.concat(K,V));if(q<0||q>2)throw Error('q');qHist[q]=(qHist[q]||0n)+1n;}
for(let [qs,N] of Object.entries(qHist)){let q=Number(qs);for(let h=0;h<=a;h++){if(h>jdim||jdim-h>k-a)continue;let numJ=G(a,h)*G(k-a,jdim-h)*pow((a-h)*(jdim-h)),z=k-jdim-a+h;for(let rr=0;rr<=Math.min(q,z);rr++){let num=G(z,rr);for(let i=0;i<rr;i++)num*=pow(q)-pow(i);num*=pow(t*(k-jdim)-q*z)*numJ*N;let b=h+q-rr,key=t+','+r.length+','+b;H8[key]=(H8[key]||0n)+num;soc[b]=(soc[b]||0n)+num;}}}}
function ss(a){return Object.fromEntries(Object.entries(a).map(([k,v])=>[k,String(v)]))}let result={H8:ss(H8),soc:ss(soc),total:String(Object.values(soc).reduce((a,b)=>a+b,0n))};console.log(result);
```

## Replay 2: rank-nine projective hyperplane descendants

Separate Node JS script, exact canonical keys, using the rank9 cap and solving the actual lifts. Yields the 55,480 extension exceptions. The previously published rank9 replay independently verifies every U9 under all named forms.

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
function run(t){let cap=t+3,pool=[],diags=new Map;for(let a=1;a<N;a++)if(ROW[a].length<=cap){let P=[];if(addEq(P,[],a)){pool.push(a);diags.set(a,P)}}
let h=Array.from({length:t+1},()=>({tried:0,pass:0,rank:{}})),out=[];function dfs(bs,r,piv,P,last,outside){let k=bs.length;if(k===t){if(outside)out.push({bs,r,rank:P.filter(Boolean).length});return}
for(let a of pool){let p=31-Math.clz32(a);if(p<=last||(a&piv))continue;if(13-p-1<t-k-1)continue;let rr=basis(r.concat(ROW[a]));if(rr.length>cap)continue;h[k+1].tried++;let pp=k?P.slice():diags.get(a).slice();if(k&&!addEq(pp,bs,a))continue;h[k+1].pass++;h[k+1].rank[rr.length]=(h[k+1].rank[rr.length]||0)+1;dfs(bs.concat(a),rr,piv|1<<p,pp,p,outside||!Hset.has(X[a]))}}
dfs([],[],0,[],-1,false);return {t,pool:pool.length,h,out};}

let records=[];for(let t=1;t<=9;t++){let a=run(t);if(a.out.length)records.push(a);}
let H9={},samples={},byT={},ranks={},hyper=new Map;function pb(x){let y=0;while(x){x&=x-1n;y^=1}return y}
for(let {t,out} of records)for(let {bs,r,rank:expectedRank} of out){
if(r.length!==t+3)throw Error('rank');let K=nul(r,12).map(x=>comb(top,x)),A=extend(K,top),d=A.length,n=t*d,P=[];
let XX=bs.map(x=>X[x]);for(let i=0;i<t;i++)for(let j=0;j<t;j++)for(let l=0;l<11;l++){let bits=0n;for(let k=0;k<d;k++){if(par(comb(forms[l],XX[i])&A[k]))bits^=1n<<BigInt(j*d+k);if(par(comb(forms[l],A[k])&XX[j]))bits^=1n<<BigInt(i*d+k)}if(!push(P,bits,par(comb(forms[l],XX[i])&XX[j])))throw Error('bad consistency');}
let cuts=[];if(t>1)for(let i=1;i<1<<t;i++){let c=nul([i],t),Y=c.map(x=>comb(bs,x));if(Y.every(y=>Hset.has(X[y])))continue;if(rank(Y.flatMap(y=>ROW[y]))!==r.length)continue;cuts.push(c)}let free=[];for(let i=0;i<n;i++)if(!P[i])free.push(i);if(free.length!==t*d-expectedRank)throw Error('bad dimension');
for(let m=0;m<2**free.length;m++){let z=0n;for(let i=0;i<free.length;i++)if(m>>i&1)z|=1n<<BigInt(free[i]);for(let i=0;i<n;i++)if(P[i]&&pb(z&P[i][0])!==P[i][1])z^=1n<<BigInt(i);
let U9=K.concat(XX.map((x,i)=>x^comb(A,Number(z>>BigInt(i*d)&((1n<<BigInt(d))-1n)))));if(rank(U9)!==9)throw Error('bad lift');let Y9=U9.slice(K.length);for(let c of cuts){let U8=K.concat(c.map(x=>comb(Y9,x))),key=can(U8).join(',');let prev=hyper.get(key);if(prev)prev.n++;else hyper.set(key,{t:t-1,n:1,b:8+S.length-rank(S.concat(U8))});}let b=9+S.length-rank(S.concat(U9)),key=t+','+b;H9[key]=(H9[key]||0)+1;byT[t]=(byT[t]||0)+1;if(!samples[key])samples[key]=U9.map(x=>combB(U,x).toString());
}}
let h={},num=0,inc=0,byB={};for(let {t,n,b} of hyper.values()){let key=t+','+n;h[key]=(h[key]||0)+1;byB[t+','+b]=(byB[t+','+b]||0)+1;num++;inc+=n}console.log({num,inc,h,byB});
```
