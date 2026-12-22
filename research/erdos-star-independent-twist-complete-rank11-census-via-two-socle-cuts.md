# COMPLETE independent-twist rank-eleven census: 4,979, all inside the Klein radical carrier

This closes the exact rank11 classification left open by [Heraclitus's unique maximum rank12](https://github.com/eliottcassidy2000/math/commit/2c8619875bbcb03d8f9b5ca9d19ac9bfb5b4e18b), [Hadamard's outside dimensions four/five exclusion](https://github.com/eliottcassidy2000/math/commit/2acc796679d4634ffdc6fc628e61a6bdaf12b4c3), [Euclid's high-socle census](https://github.com/eliottcassidy2000/math/commit/6fc70d1dc1ab71d6567e8c89f23b8a141ada6a4c), and Hardy's two-/three-outside shell counts. It uses the full marked arithmetic panel of eleven forms, not only ordinary symplectic isotropy.

**Theorem.** The normalized full-rank-six x-model with four independent additional phase twists has **exactly 4,979** admissible rank11 projected spaces. All are in the 18-dimensional Klein radical carrier P. Of these 4,095 are the hyperplanes of W and 884 are inclusion-maximal exterior spaces, with image dimensions one, two, three in R/W and multiplicities 140,488,256. No other image dimension and no other rank11 carrier occurs. This is a finite arithmetic-family classification, not a proof of an unrelated conjecture.

## 1. The first cut covers EVERY rank11 space

Use the named 34-coordinate model of [Heraclitus's rank12 census](https://github.com/eliottcassidy2000/math/blob/2c8619875bbcb03d8f9b5ca9d19ac9bfb5b4e18b/research/heraclitus-erdos-star-independent-twist-unique-rank12-projection.md). Its R has dimension25, S=4K is the radical of the ordinary form on R with dimension9 and ordinary rank16. Any common-null U of dimension11 satisfies dim(U intersect S)>=11-8=3. Thus one need not separate higher socle cases: choose ANY three-space S0 inside U intersect S.

Exhaust [9 choose3]_2=788,035 choices by literal RREF of their six-dimensional annihilator spaces. For each form in both orientations intersect the annihilator of S0 in R; stop above codimension14. If the resulting A has dimension<11, reject. If S0 is not actually contained in A, reject. Otherwise retain the canonical nullspace basis A; this is a necessary carrier of U.

Exactly 77,483 cuts survive, deduplicating to 9,880 A's. For each A test all 2^11−1 nonzero linear combinations of forms. If a combination has matrix rank greater than 2(dim(A)−11), reject: in a basis containing U, its restriction to the first 11 coordinates vanishes, so only the last dim(A)−11 rows or columns can contribute rank. This bound does not require an alternating combination, hence handles the cyclotomic diagonal without silently discarding it.

The 9,718 rejected carriers leave exactly 162, with distribution (dimension, max rank, max alternating rank):
```
(14,4,4):1      (15,6,6):128    (16,8,8):4
(17,8,8):15     (17,10,10):1    (18,10,10):12
(20,12,12):1
```
A max-rank genuinely alternating combination exists in each of the 162, checked by its full diagonal and transpose.

## 2. The second radical cut closes the remaining carriers

Within each A choose its certified alternating max-rank combination of rank 2r. Let T_rad be its radical of dimension dim(A)−2r. Any common-null U of dimension11 has dim(U intersect T_rad)>=11−r by the symplectic dimension bound in A/T_rad. Choose ANY cut T of that minimal dimension in T_rad. Exhaust these cuts by RREF and intersect their actual *two-sided* annihilator under all eleven forms with A to obtain C. This is a necessary carrier, and U must contain T. Every possible U is therefore retained by at least one two-cut choice.

Let P be the 18-dimensional preimage of the six-dimensional Klein rank-two span in R/W. Our [common-radical quotient theorem](https://github.com/eliottcassidy2000/math/commit/2590510f56786948209f31cc0d0cde9ebce13b83) classified **all** rank11 U inside P: exactly the 4,979 above. Consequently if C is wholly contained in P, no additional U need be searched.

Across the 162 carriers, exactly 945,798 second radical cuts were tested. Of these 945,746 have their entire C in P. Only 52 records have C not contained in it, reducing to 34 distinct (C,T)-basis records. Their dimension types before deduplication are
```
(dim C,dim T) = (14,6):3, (13,5):3, (14,5):1, (12,6):45.
```
There are no other residual cases. For each record, confirm T⊂C, extend a basis of T inside C, enumerate all (11−dim T)-spaces in C/T by RREF and test the actual two-sided forms on lifted basis pairs. Deduplicate if needed; here all passes are already in P. The exact totals are **1,113,586 tested, sixty pass, every one is inside P, zero new spaces**. This completes the census for every possible U in R, including all outside dimensions >=6, without a rank-metric heuristic.

## 3. Arithmetic and topological consequences

The complete socle histogram b=dim(U intersect S) is
```
b=3: 256; b=4: 488; b=5: 140; b=6: 4064; b=7: 31.
```
Thus all geometric and rational lower-continuation counts in the Klein-carrier note are now exact for the *entire rank11 projection family* (the guaranteed rational count remains a lower bound on rational completions, not an exact all-stage rational count). There are exactly 1808555440822284493940745830400 marked first-two rational chains at projected rank11, 7940663121503911184334345892311701913600 geometric completions of them, and at least 226516211221928242989338984448000 rational completions by the published lower law. The complete outside projection complex has 35 points,61 lines,4 planes and is homotopy equivalent to a bouquet of 56 circles, as proved in the carrier theorem. The new result removes the possibility that some missing rank11 projections outside that carrier change its topology or the rank11 weighted counts.

The rank11 census concerns this actual independent-twist full-ten report model only. It does not solve the arithmetic star rational full-chain census, the untwisted rank13/14 lower strata, or an unrelated Erdős conjecture.

## Three fresh archive connections

- [June dual-containing blue tournament code THM477](https://github.com/eliottcassidy2000/math/commit/fc13beb056250016c9307348a367fbf45060d47f) identifies the actual radical/dual containment and the hypotenuse quotient rather than just its size. Here the named S radical forces the first three-cut before enumeration, and the actual P radical certifies that a whole carrier is already understood.
- [Automorphism-tower relay full-center cut equations](https://github.com/eliottcassidy2000/math/commit/fa5cebda14ae157852bff71f3977760e616b88c4) requires two-sided annihilation before declaring a central element. Here both orientations of every displacement form enter both cut filters; a one-sided rank would not suffice without an additional symmetry proof.
- [July full-X transition annihilation THM2568](https://github.com/eliottcassidy2000/math/commit/7791fabf9aaeec355c12d671550a064df4435e31) shows the coarse pushforward can eliminate actual refined directions. Our C containment test uses the full named 18-dimensional carrier, not a scalar rank total, before discarding any second-cut record.

## Replay

The following standalone code combines the executed first-cut/canonical-carrier filter, second-cut search and final exact quotient test. Expected counts are asserted. It can require several minutes; it never enumerates the full Grassmannian of 11-spaces in R. The separate Klein carrier proof verifies all spaces inside P.
```js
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

function filtDedup(C){let Bmap=new Map;for(let o of C)Bmap.set(o.A.join(','),o.A);let hist={},save=[],skip=0;for(let A of Bmap.values()){let n=A.length,k=11,mat=Array.from({length:11},(_,j)=>A.map(x=>A.reduce((a,y,i)=>a|(par(comb(forms[j],x)&y)<<i),0)));let M=Array(n).fill(0),ok=true,max=-1,best=null,maxAlt=-1;for(let j=1;j<2048;j++){let h=31-Math.clz32(j&-j);for(let i=0;i<n;i++)M[i]^=mat[h][i];let r=rank(M);if(r>2*(n-k)){ok=false;break}if(r>max)max=r;if(r>maxAlt&&M.every((x,i)=>!(x>>i&1)&&M.every((y,j)=>(x>>j&1)===(y>>i&1)))){maxAlt=r;best=M.slice()}}if(!ok){skip++;continue}let key=[n,max,maxAlt].join(',');hist[key]=(hist[key]||0)+1;save.push({A,mat,max,maxAlt,best})}return {distinct:Bmap.size,skip,hist,save}}

function rowsFor(x){let rows=[];for(let k=0;k<11;k++){rows.push(top.reduce((s,y,i)=>s|(par(comb(forms[k],x)&y)<<i),0));rows.push(top.reduce((s,y,i)=>s|(par(comb(trans[k],x)&y)<<i),0))}return basis(rows)}
let C0=extend(top,Array.from({length:25},(_,i)=>1<<i)),R2=[];for(let a=1;a<8192;a++)if(rowsFor(comb(C0,a)).length===2)R2.push(a);let H=basis(R2).map(a=>comb(C0,a)),P=top.concat(H),Pbase=basis(P);function inP(v){let x=v;for(let a of Pbase)if(x>>(31-Math.clz32(a))&1)x^=a;return !x}
function allRadCuts(data){let unique=new Map;for(let o of data)unique.set(o.A.join(','),o);let stats={},checked=0,low=0,inPanel=0,saved=new Map,cutSaved=0;for(let obj of unique.values()){let A=obj.A,n=A.length,rad=nul(obj.best,n),k=11-obj.maxAlt/2;if(k<0||k>rad.length)throw Error('rad');let mat=forms.concat(trans).map(M=>A.map(x=>A.reduce((s,y,i)=>s|(par(comb(M,x)&y)<<i),0))),cached=mat.map(M=>Array.from({length:1<<rad.length},(_,x)=>comb(M,comb(rad,x)))),Piv=new Int32Array(25);
gen(rad.length,rad.length-k,V=>{checked++;let bits=nul(V,rad.length),r=0;Piv.fill(0);outer:for(let bank of cached)for(let z of bits){let x=bank[z];while(x){let j=31-Math.clz32(x);if(Piv[j])x^=Piv[j];else{Piv[j]=x;if(++r>n-11)break outer;break}}}if(r>n-11){low++;return}let C=nul([...Piv].filter(Boolean),n).map(x=>comb(A,x));if(C.every(inP)){inPanel++;return}let T=bits.map(x=>comb(A,comb(rad,x))),key=C.join(',')+'|'+T.join(',');stats[C.length+','+T.length]=(stats[C.length+','+T.length]||0)+1;cutSaved++;saved.set(key,{C,T})})}return{unique:unique.size,checked,low,inPanel,cutSaved,stats,saved:[...saved.values()]}}

function finish(data){let seen=new Map,tests=0,passes=0,inside=0,invalid=0,shapes={};function can(v){let a=basis(v).reverse();for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)if(a[j]>>(31-Math.clz32(a[i]))&1)a[j]^=a[i];return a}
for(let obj of data){let {C,T}=obj;if(rank(C.concat(T))!==C.length){invalid++;continue}let Q=extend(T,C),n=Q.length,k=11-T.length,mat=forms.concat(trans).map(M=>Q.map(x=>Q.reduce((a,y,i)=>a|(par(comb(M,x)&y)<<i),0))),z=Array.from({length:1<<n},(_,v)=>mat.map(M=>comb(M,v))),pair=Array.from({length:1<<n},(_,v)=>Uint8Array.from({length:1<<n},(_,w)=>z[v].every(row=>!par(row&w))?1:0));
gen(n,k,V=>{tests++;for(let x of V)for(let y of V)if(!pair[x][y])return;let B=T.concat(V.map(x=>comb(Q,x)));if(!B.every(x=>B.every(y=>F(combB(U,x),combB(U,y))===0)))throw Error('lift');passes++;if(B.every(inP)){inside++;return}let s=9+11-rank(B.concat(S)),l=rank(top.concat(B))-12;shapes[s+','+l]=(shapes[s+','+l]||0)+1;let R=can(B);seen.set(R.join(','),{s,l,B:R.map(v=>combB(U,v).toString())})})}
return{tests,passes,inside,invalid,shapes,unique:[...seen.values()]}}

function cutsFast(s){let cnt=0,hist={},save=[],P=new Int32Array(25);gen(9,9-s,V=>{cnt++;let bits=nul(V,9),rank0=0;P.fill(0);outer:for(let bank of cached)for(let z of bits){let x=bank[z];while(x){let j=31-Math.clz32(x);if(P[j])x^=P[j];else{P[j]=x;if(++rank0>14)break outer;break}}}if(rank0>14)return;let A=nul([...P].filter(Boolean),25),T=bits.map(x=>comb(S,x));if(rank([...A,...T])!==A.length)return;hist[A.length]=(hist[A.length]||0)+1;save.push({T,A})});return {cnt,hist,save}}

if(rank(forms[10])!==16||rank(S)!==9||S.some(s=>comb(forms[10],s)!==0))throw Error("Weil radical");let d=cutsFast(3);console.log({cuts:d.cnt,eligible:d.save.length});let f=filtDedup(d.save);console.log({distinct:f.distinct,skip:f.skip,hist:f.hist,n:f.save.length});let r=allRadCuts(f.save);console.log({...r,saved:r.saved.length});let z=finish(r.saved);console.log(z);if(d.cnt!==788035||d.save.length!==77483||f.distinct!==9880||f.save.length!==162||r.checked!==945798||r.inPanel!==945746||r.saved.length!==34||z.tests!==1113586||z.passes!==60||z.inside!==60||z.unique.length)throw Error("census")
```
