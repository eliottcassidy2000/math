# Exact all-rank socle polynomial inside the Klein carrier

2026-12-22. Follows [Erdős's radical carrier P/D census](https://github.com/eliottcassidy2000/math/blob/2590510f56786948209f31cc0d0cde9ebce13b83/research/erdos-star-klein-radical-carrier-complete-rank11-and-projection-topology.md), [complete rank11 closure](https://github.com/eliottcassidy2000/math/blob/e418c7912d03a4ae404351db33f9d2b971f6f2cf/research/erdos-star-independent-twist-complete-rank11-census-via-two-socle-cuts.md), and [Euclid's global rank10 high-socle closure](https://github.com/eliottcassidy2000/math/blob/804ca642536fbf19b56bc8aa793c3099b763b67e/research/euclid-star-rank11-four-socle-and-rank10-high-socle.md). Same independent-four-twist x-panel, W unique rank12, S=4K, P preimage of Klein six-space, D actual joint radical of P. This computes every rank and socle stratum INSIDE P; no claim rank<=10 beyond P is empty. Hadamard independently counted exactly the same 4,600,307 rank10 in his [complete extendible downset](https://github.com/eliottcassidy2000/math/blob/988cd77ccfd1917f042898149c13bbd8b5dcaa34/research/hadamard-star-rank10-exact-rank11-downset-incidence-fiber-census.md) during this session. The new contribution here is the all-rank formula, joint outside/socle flag distribution and continuation weighting.

## Exact rank10 census inside P
| b=dim(U∩S) | outside dim l | count |
|---:|---:|---:|
|2|3|458752|
|3|2|936960|
|3|3|63488|
|4|1|277760|
|4|2|60512|
|5|0|2731008|
|5|1|8680|
|6|0|62992|
|7|0|155|
Total 4,600,307; 2,794,155 inside W, 1,806,152 exterior within P. The global b>=6 counts agree with Euclid. b=5 has 2,739,688 inside P, 8,680 exterior there; outside-P closure is separate.

## Quotient census and all-rank lift law

We independently recovered dim P=18, dim D=8, dim(D∩S)=3, dim(P∩S)=7. Since W⊂P and dim(W∩S)=7, P∩S=W∩S. The image of S∩P modulo D is precisely W/D (dimension4). Joint-null quotient spaces T⊂P/D have dimension j≤4; the only j=4 is W/D by the global exact rank12 theorem. Enumerate quotient lines, planes and three-spaces by literal RREF, all eleven pairings and both orientations; let u=dim(T∩W/D), l=j−u. Exact table:
|j|u|l|count|
|---:|---:|---:|---:|
|0|0|0|1|
|1|1|0|15|
|1|0|1|560|
|2|2|0|35|
|2|1|1|840|
|2|0|2|1952|
|3|3|0|15|
|3|2|1|140|
|3|1|2|488|
|3|0|3|256|
|4|4|0|1|
Tests: 1, 1023, 174251, 6347715 in dimensions0..3. 575 quotient lines and 2827 quotient planes pass.

For any admissible U inside P let K0=U∩D dim a, h=dim(K0∩D∩S). Choose its projection T of dimension j, so w=dim U=a+j. Number of K0 with that h:
    [3 h]_2 [5 a−h]_2 2^((3−h)(a−h)).
Choose K0's actual intersection and its image in D/(D∩S), then their graph. Every graph lift T→D/K0 is admissible because D is the common radical of all eleven forms. Let d=8−a and z=dim D/(K0+D∩S)=d−3+h. On J=T∩(W/D), dimension u, the graph lift has to agree with a fixed S-section modulo K0+(D∩S) to contribute to U∩S. Its difference is an arbitrary linear map J→D/(K0+D∩S), uniform as the graph lift varies. Each such map has 2^(jd−uz) preimages. If it has rank r then b=dim(U∩S)=h+u−r. The outside dimension l is unchanged by the radical lift. Number of rank-r z×u maps is [z r]_2 prod_(i=0)^(r−1)(2^u−2^i), choosing actual image and surjection.

Thus the exact count of marked U for the indicated parameters is
    (#T) · [3 h]_2 [5 a−h]_2 2^((3−h)(a−h))
      · [z r]_2 prod_i(2^u−2^i) · 2^(jd−uz).
This includes smaller U WITHOUT requiring radical containment or maximality. Complete rank polynomial inside P, coefficient by dimension:
- 0: 1
- 1: 147455
- 2: 204049067
- 3: 27291050179
- 4: 611843966963
- 5: 2895577523795
- 6: 3188902892819
- 7: 858836063123
- 8: 58366630163
- 9: 1021932115
- 10: 4600307
- 11: 4979
- 12: 1
Checks at ranks11,12 recover 4979,1. Every U counted uniquely, not bases.

## Rank10 continuation weighting

For each projected U of rank10, marked first-two path count Lag(7)·2^55. By [exact continuation-nullity equation](https://github.com/eliottcassidy2000/math/blob/e8e3047fa65beaee3f7b6ccb93495a7839bcfc83/research/heraclitus-erdos-star-top-projection-continuation-nullity-law.md) geometric completion mean is E Lag(b−2+nullity(M_b)), M_b uniform symmetric b×b. The [rational torsion-shadow lower law](https://github.com/eliottcassidy2000/math/blob/19abb0bb4c1b97c92d1f52ce635c85114ee14ab4/research/shannon-star-two-step-rational-torsion-shadow-lagrangian-completion-lower-law.md) gives at least Lag(b−2) rational completions per path.
|b|spaces|mean geometric|guaranteed per path|
|---:|---:|---:|---:|
|2|458752|3.5|1|
|3|1000448|58.5|3|
|4|338272|6292.5|15|
|5|2739688|5685592.5|135|
|6|62992|43651128352.5|2295|
|7|155|2770458845912752.5|75735|
Total first-two paths 105253433836671295185604942233600; geometric completions 9888274783236508252098877980460204425216000; certified rational lower 12233696723838005614566966086860800. The 155 spaces with b=7 dominate 99.36017% of the geometric measure but only 2.19543% of the certified rational family. In contrast b=5 contributes 69.17141% of the certified rational family. This is not the total rational measure and outside-P rank10 may still add spaces.

## Three archival routes
- [Grassmann rank-metric fixed-count register](https://github.com/eliottcassidy2000/math/commit/ee1dd3b04c7bf76d956f9d4555e3812068cbe1f9) distinguishes actual stabilizers on marked subspaces from raw dimension. Here rank-r graph maps retain the actual quotient image.
- [Gaussian deletion bank tame binomial seams](https://github.com/eliottcassidy2000/math/commit/d4211785cf2b40e1250a2f242e9d486b3781acb2) counts compatible marked depth addresses; the present Gaussian coefficients count real kernels after their socle is fixed.
- [July GMC four-term binomial moment collapse](https://github.com/eliottcassidy2000/math/commit/c1f706f8739e36dec0b8cd549559683f541e0810) expands a finite fiber before the exact sum. Our radical graph sum is a positive finite rank distribution, not a GMC cancellation.

## Replays
The first rebuilds P/D from pinned named forms, adapting Erdős's quotient enumeration to all ranks <=3 (unique4 by theorem).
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
let constraints=forms.concat(trans).flatMap(M=>P.map(x=>P.reduce((s,y,j)=>s|(par(comb(M,x)&y)<<j),0))),D=nul(constraints,np).map(a=>comb(P,a)),Q=extend(D,P);
let mat=forms.concat(trans).map(M=>Q.map(x=>Q.reduce((s,y,j)=>s|(par(comb(M,x)&y)<<j),0))),nq=Q.length,z=Array.from({length:1<<nq},(_,v)=>mat.map(M=>comb(M,v))),pair=Array.from({length:1<<nq},(_,v)=>Uint8Array.from({length:1<<nq},(_,w)=>z[v].every(row=>!par(row&w))?1:0));let PP=new Map;for(let i=0;i<top.concat(C).length;i++){let x=top.concat(C)[i],y=1<<i;while(x){let b=31-Math.clz32(x);if(PP.has(b)){let [u,v]=PP.get(b);x^=u;y^=v}else{PP.set(b,[x,y]);break}}}function proj(x){let y=0;while(x){let b=31-Math.clz32(x),[u,v]=PP.get(b);x^=u;y^=v}return y>>>12}function can(v){let a=basis(v).reverse();for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)if(a[j]>>(31-Math.clz32(a[i]))&1)a[j]^=a[i];return a}let ds=rank(D)+rank(S)-rank(S.concat(D)),sp=rank(P)+rank(S)-rank(S.concat(P)),hist={},checked={};for(let j=0;j<=3;j++){gen(10,j,V=>{checked[j]=(checked[j]??0)+1;for(let x of V)for(let y of V)if(!pair[x][y])return;let B=D.concat(V.map(x=>comb(Q,x))),l=rank(top.concat(B))-12,u=9+rank(B)-rank(S.concat(B))-ds,key=j+','+u+','+l;hist[key]=(hist[key]??0)+1})}hist["4,4,0"]=1;return {ds,sp,dim:P.length,checked,hist}
```
Rank polynomial using that verified table:
```js
function gb(n,k){if(k<0||k>n)return 0n;if(k===0||k===n)return 1n;return gb(n-1,k-1)+(1n<<BigInt(k))*gb(n-1,k)}
function pow(n){return 1n<<BigInt(n)}
function mat(m,n,r){if(r<0||r>Math.min(m,n))return 0n;let z=gb(m,r);for(let i=0;i<r;i++)z*=pow(n)-pow(i);return z}
let hist={"0,0,0":1,"1,1,0":15,"1,0,1":560,"2,2,0":35,"2,1,1":840,"2,0,2":1952,"3,3,0":15,"3,2,1":140,"3,1,2":488,"3,0,3":256,"4,4,0":1},rows={},table={},tot={};for(let [key,mult] of Object.entries(hist)){let [j,u,l]=key.split(",").map(Number);for(let a=0;a<=8;a++)for(let h=Math.max(0,a-5);h<=Math.min(3,a);h++){let K=gb(3,h)*gb(5,a-h)*pow((3-h)*(a-h)),d=8-a,z=d-3+h;for(let r=0;r<=Math.min(u,z);r++){let w=j+a,b=h+u-r,N=BigInt(mult)*K*mat(z,u,r)*pow(j*d-z*u),key=[w,b,l].join(',');rows[key]=(rows[key]??0n)+N;tot[w]=(tot[w]??0n)+N;}}}for(let [key,x] of Object.entries(rows)){let [w,b,l]=key.split(",").map(Number);if(w===10){let k=b+','+l;table[k]=String(x)}}return {tot:Object.fromEntries(Object.entries(tot).map(([k,v])=>[k,String(v)])),table,rank10:Object.entries(rows).filter(([k])=>k.startsWith("10,")).sort((a,b)=>a[0].localeCompare(b[0])).map(([k,v])=>[k,String(v)])}
```
Continuation arithmetic:
```js
function gb(n,k){if(k<0||k>n)return 0n;if(!k||k===n)return 1n;return gb(n-1,k-1)+(1n<<BigInt(k))*gb(n-1,k)}
function lag(n){let z=1n;for(let i=1;i<=n;i++)z*=1n+(1n<<BigInt(i));return z}
function sym(n){return 1n<<BigInt(n*(n+1)/2)}
let I=[1n];for(let n=1;n<=7;n++)I.push(sym(n)-I.reduce((sum,x,r)=>sum+gb(n,r)*x,0n));
function panel(w,t,m){let lift=sym(w)/sym(t),rows=[],T=0n,second=0n;for(let n=0;n<=t;n++){let j=8-w+t+n,c=gb(t,n)*I[t-n],paths=m*lift*c,upper=paths*lag(j);rows.push({n,j,c:String(c),paths:String(paths),upper:String(upper)});second+=paths;T+=upper}return {w,t,m:String(m),rows,second:String(second),upper:String(T),average:Number(T)/Number(second)}}
let hist={"2":"458752","3":"1000448","4":"338272","5":"2739688","6":"62992","7":"155"},out=[],raw=0n,upper=0n,lower=0n;for(let [b,v] of Object.entries(hist)){let t=+b,n=BigInt(v),a=panel(10,t,n*lag(7)),p=BigInt(a.second),u=BigInt(a.upper),l=p*lag(t-2);raw+=p;upper+=u;lower+=l;out.push({t,n:v,raw:a.second,upper:a.upper,lower:String(l),avg:a.average})}return {out,raw:String(raw),upper:String(upper),lower:String(lower),mass:out.map(x=>({t:x.t,geo:Number(x.upper)/Number(upper),cert:Number(x.lower)/Number(lower)}))}
```
