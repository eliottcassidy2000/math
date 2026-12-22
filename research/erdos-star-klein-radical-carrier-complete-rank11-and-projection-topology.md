# The Klein radical carrier closes 4,979 rank-eleven spaces and yields an exact free group of rank 56

Extend [Heraclitus's unique independent-twist rank-12 top](https://github.com/eliottcassidy2000/math/commit/2c8619875bbcb03d8f9b5ca9d19ac9bfb5b4e18b), [Gauss's one-outside Klein quadric](https://github.com/eliottcassidy2000/math/commit/49d7cdc5192c07cfd79a4c2c42e58574055f3834), [Euclid's high-socle completeness](https://github.com/eliottcassidy2000/math/commit/6fc70d1dc1ab71d6567e8c89f23b8a141ada6a4c), and Hardy's independently obtained two- and three-outside shell counts. The new result is a single 10-dimensional radical quotient that closes the entire Klein carrier and gives its actual projection-poset topology. This is not yet the entire rank-eleven census in R.

## 1. A common radical makes the count much smaller

Use the actual 34-dimensional binary coordinate model, the same ten named displacement forms and ordinary pairing, R=25-dimensional projected kernel, S=4K of dimension9, W=the unique admissible 12-space. The exact matrices and W basis are recovered from the pinned source and reproduced in replay. For x mod W define the linear pairing code with BOTH orientations of all eleven forms on W. It has the previously reported rank distribution; the span H of all 35 rank-two cosets in R/W is six-dimensional. Let P be its full preimage, dim P=18.

Direct exact row reduction of all eleven forms **on P**, in both arguments, gives their common radical D of dimension8. D is contained in W; dim(D intersect S)=3. Thus P/D is only ten-dimensional. The common isotropic spaces in this quotient have dimension at most4, because their inverse images in P would have dimensions 8+dim and rank12 is the known maximum. Moreover the only admissible 4-space is W/D by uniqueness of W.

For any admissible rank11 U inside P, put d=dim(U intersect D). Its projected dimension 11-d is <=4, hence d>=7. If d=7, adjoining D yields the unique rank12 W and U is a hyperplane of W. If U is NOT inside W, it must have d=8, and is exactly the inverse image of an admissible 3-space of P/D. This completely dispenses with separate heavy twelve-carrier or thirteen-dimensional shell searches within P. In particular there is no fourth outside shell inside P.

## 2. Exact quotient enumeration and new projection geometry

Enumerated all [10 choose3]_2=6,347,715 three-spaces of P/D by RREF, applying all forms to every ordered basis pair including self-pairings. Exactly 899 pass. Their dimensions of image in R/W (outside dimension l) and socle intersections s are:

|l|s|number|
|--:|--:|--:|
|0|6|15|
|1|5|140|
|2|4|488|
|3|3|256|

The 15 internal spaces contain D. Adding all the other hyperplanes of W gives exactly 4095+140+488+256=4979 rank11 spaces **inside P**. Since W is unique rank12, all 884 outside ones are inclusion-maximal.

Grouping by projected escape l-space, not by a basis, gives:
- 35 lines (projective points), each with 4 carriers;
- 61 projective lines, each with 8 carriers;
- four projective planes, each with 64 carriers.

The four planes span H, every pair intersects in a projective point, and each has all seven of its projective lines among the 61 surviving lines. In the actual packed R/W chart their bases are
```
[32,128,3072], [32,64,4352], [160,1856,4416], [128,1792,4416].
```
The last three meet at the same point 4416; the first meets them in the three points 32,160,128 of a line (32 XOR 128=160). So the incidence is not an arbitrary four-point analogy: it is one central plane with three marked intersecting planes which share a separate point. Their union contains 23 distinct projective points. This 23 is an actual finite incidence cardinality, not a Golay identification.

Consider the order complex of the surviving projected nonzero spaces, with vertices the 35 points, 61 lines and four planes, and simplices all inclusion chains. Point degrees in the line incidence are exactly 12 points of degree3, 15 of degree5, eight of degree9; the point-line incidence graph is connected. The order complex has 100 vertices, 183+28+28=239 edges, and 4*7*3=84 triangles. Each triangle has its point-line edge in no other triangle: distinct surviving planes share only a point, so no line lies in two planes. Hence each triangle collapses along that free edge. The result is a connected graph on 100 vertices and 155 edges, homotopy equivalent to a bouquet of **56 circles**, with fundamental group free of rank56. No 2-dimensional homology survives. This is an explicit topology of the *projection incidence*, not the intrinsic Grassmann metagraph on all actual marked lifts.

## 3. Arithmetic continuation weights for the two new shells

The new 488+256=744 exterior spaces contribute 270248091578987680958408294400 marked rational partial chains of the first-two stages. This multiplies each projection by Lag(6)*2^66; canonical rational continuations exist by Shannon's completion theorem.

Using [Shannon's exact symmetric-nullity weighting](https://github.com/eliottcassidy2000/math/commit/28e4bb0762feee201ac57456fef05f289d283794) and [his rational completion lower law](https://github.com/eliottcassidy2000/math/commit/19abb0bb4c1b97c92d1f52ce635c85114ee14ab4), the b=4 shell has geometric average 133.5 completions per partial path and at least 3 rational completions per path. The b=3 shell has geometric average 5.5 and at least 1 rational completion per path. Together with the earlier strata the complete 4,979-space carrier has the following geometric and guaranteed rational continuation counts:
```
socle   spaces    mean geometric    geometric completions
3         256        5.5            511437248579589589770751180800
4         488      133.5            23664143373908453547148365004800
5         140    25837.5            1313917888795824178691938713600000
6        4064 45717277.5            67487565099499918640474893766885376000
7          31 699195247357.5         7873174218310941847381649169686986752000
total geometric: 7940663121503911184334345892311701913600
guaranteed rational lower: 226516211221928242989338984448000
```
The 31 high-socle hyperplanes continue dominating geometric weights even after adding the two new shells; no claim is made about all rational continuations.

## Three archive mechanisms

- [Three-survivor rank-four diagonal bank through the Klein quadric](https://github.com/eliottcassidy2000/math/commit/302efad70489671f3f1310f4cd40f4e41ffb8f79) shows that pairwise overlap is not the whole three-way criterion. Here the 61 lines but only four planes survive the full named pair test.
- [Cross-wedge Hodge rank-metric flags](https://github.com/eliottcassidy2000/math/commit/8374e1d7d7c769e9e3e19cbd66d771f7b7144cf8) supplies a literal rank-metric decoder; the 35 rank-two codewords here generate a six-dimensional actual carrier, not merely a numerical quadric.
- [Gilbreath quadratic pulse common-direction radical syndrome](https://github.com/eliottcassidy2000/math/commit/8e5333bc435de93c7ee947e87779a94e1fb3454d) motivates eliminating shared radical directions only after checking their named pairings. Here the exact common D is retained in every external lift.

## Reproducible enumeration

Every matrix is from the pinned Heraclitus arithmetic panel; no external data or solver needed. The final census includes BOTH pairing orientations. This is a compact alternative to enumerating every candidate in R and verifies the complete carrier claim, the grouping, and its connectivity directly.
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
let top=[21n,449n,644n,114689n,7340036n,10915845n,117440517n,168199173n,1074009088n,2469980165n,4885899268n,9449302017n].map(ct);
function extend(T,A){let B=T.slice(),out=[],d=rank(B);for(let x of A)if(rank(B.concat(x))>d){B.push(x);out.push(x);d++}return out}
function rowsFor(x){let rows=[];for(let k=0;k<11;k++){rows.push(top.reduce((s,y,i)=>s|(par(comb(forms[k],x)&y)<<i),0));rows.push(top.reduce((s,y,i)=>s|(par(comb(trans[k],x)&y)<<i),0))}return basis(rows)}
let C=extend(top,Array.from({length:25},(_,i)=>1<<i)),R2=[];for(let a=1;a<8192;a++)if(rowsFor(comb(C,a)).length===2)R2.push(a);let H=basis(R2).map(a=>comb(C,a)),P=top.concat(H),np=P.length;
let constraints=forms.concat(trans).flatMap(M=>P.map(x=>P.reduce((s,y,j)=>s|(par(comb(M,x)&y)<<j),0))),D=nul(constraints,np).map(a=>comb(P,a)),Q=extend(D,P);text({P:P.length,H:H.length,D:D.length,Q:Q.length,DS:rank(D)+9-rank(S.concat(D))})
let mat=forms.concat(trans).map(M=>Q.map(x=>Q.reduce((s,y,j)=>s|(par(comb(M,x)&y)<<j),0))),nq=Q.length,z=Array.from({length:1<<nq},(_,v)=>mat.map(M=>comb(M,v))),pair=Array.from({length:1<<nq},(_,v)=>Uint8Array.from({length:1<<nq},(_,w)=>z[v].every(row=>!par(row&w))?1:0));let PP=new Map;for(let i=0;i<top.concat(C).length;i++){let x=top.concat(C)[i],y=1<<i;while(x){let b=31-Math.clz32(x);if(PP.has(b)){let [u,v]=PP.get(b);x^=u;y^=v}else{PP.set(b,[x,y]);break}}}function proj(x){let y=0;while(x){let b=31-Math.clz32(x),[u,v]=PP.get(b);x^=u;y^=v}return y>>>12}function can(v){let a=basis(v).reverse();for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)if(a[j]>>(31-Math.clz32(a[i]))&1)a[j]^=a[i];return a}let pg=new Map;let checked=0,counts={},soc={},count=0;gen(nq,3,V=>{checked++;for(let x of V)for(let y of V)if(!pair[x][y])return;let B=D.concat(V.map(x=>comb(Q,x))),l=rank(top.concat(B))-12,s=9+11-rank(S.concat(B));let cb=can(B.map(proj)),key=cb.join(',');if(l){if(!pg.has(key))pg.set(key,{l,cb,n:0});pg.get(key).n++}counts[l]=(counts[l]||0)+1;soc[l+','+s]=(soc[l+','+s]||0)+1;count++});let hs={},v3=[];for(let x of pg.values()){let k=x.l+','+x.n;hs[k]=(hs[k]||0)+1;if(x.l===3)v3.push(x.cb)}text({checked,count,counts,soc,hs,v3,span3:rank(v3.flat()),meet3:v3.flatMap((A,i)=>v3.slice(i+1).map(B=>6-rank(A.concat(B)))),linesInside:v3.map(A=>{let a=Array.from({length:8},(_,i)=>comb(A,i));return [...pg.values()].filter(x=>x.l===2&&x.cb.every(v=>a.includes(v))).length}),conn:(()=>{let pts=[...pg.values()].filter(x=>x.l===1).map(x=>x.cb[0]),lines=[...pg.values()].filter(x=>x.l===2).map(x=>[x.cb[0],x.cb[1],x.cb[0]^x.cb[1]]),seen=new Set([pts[0]]);for(let changed=true;changed;){let before=seen.size;for(let L of lines)if(L.some(x=>seen.has(x)))for(let x of L)seen.add(x);changed=seen.size>before}let deg={};for(let x of pts){let d=lines.filter(L=>L.includes(x)).length;deg[d]=(deg[d]||0)+1}return {points:pts.length,lines:lines.length,seen:seen.size,deg}})()});
```
