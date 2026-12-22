# Complete rank-nine census: 9,288 new maximal spaces outside Klein P

Dec 22 2026. Same independently twisted x-monic star as [rank-ten complete closure](https://github.com/eliottcassidy2000/math/blob/6316fed8ebb27214cc6d91b2908c1836503e9c8a/research/erdos-star-complete-rank10-census-incremental-two-sided-affine-closure.md). Exact finite computation, not unrestricted conjecture proof.

## The theorem

There are exactly 1,021,941,403 admissible rank9 spaces. Of these 1,021,932,115 lie in Klein P, all extending to rank11 or W. **The remaining 9,288 are outside P and maximal in R.** This is the first new maximal rank below 12/11. In fact the whole ordinary socle S of dimension9 is one of them, and is the unique one with b=9. There are six with b=8. The outside population has five possible dimensions t=dim(U/(U∩W)), with counts:
```
t=1:120
t=2:608
t=3:5680
t=4:2496
t=5:384
```
No t≥6.

## Proof

Use the same canonical affine DFS as in the rank10 closure but the actual two-sided row span on W is allowed rank at most t+3, because dim(U∩W)=9−t. For each projected X outside H=P/W, the full system of 11 forms on all ordered pairs plus diagonal is necessary and sufficient for compatible section lifts modulo the common annihilator K. The exact incremental search gives:

|t|diagonal-compatible vector pool|feasible prefix counts by dimension|outside projected X|actual outside U|
|---:|---:|---|---:|---:|
|1|47|47|12|120|
|2|233|119, 179|118|608|
|3|935|233, 1081, 794|790|5680|
|4|2375|307, 921, 746, 36|36|2496|
|5|4359|330, 1297, 611, 72, 3|3|384|
|6|5823|205, 4210, 1476, 65, 0, 0|0|0|
|7|7503|121, 2156, 3764, 166, 1, 0, 0|0|0|
|8|8079|63, 1529, 3957, 869, 5, 0, 0, 0|0|0|
|9|8079|31, 564, 4221, 1051, 33, 0, 0, 0, 0|0|0|

All 959 outside projected X have row rank exactly t+3, so dim K=9−t and K must equal U∩W. This also follows from the global rank10 closure: if K were larger, any compatible lift could extend to a rank10 outside P, impossible. If the full affine system in the 12t shift bits has rank e, solutions modulo K^t are exactly 2^(t(t+3)−e), with no Gaussian factor since K is forced. Histogram by free bit dimension for each projection:
```
{"1":{"total":120,"hist":{"3":9,"4":3},"projections":12},"2":{"total":608,"hist":{"2":84,"3":34},"projections":118},"3":{"total":5680,"hist":{"2":420,"3":318,"4":13,"5":39},"projections":790},"4":{"total":2496,"hist":{"5":30,"8":6},"projections":36},"5":{"total":384,"hist":{"7":3},"projections":3},"6":{"total":0,"hist":{},"projections":0},"7":{"total":0,"hist":{},"projections":0},"8":{"total":0,"hist":{},"projections":0}}
```

To retain the socle, solve the same equations in an explicit complement of K inside W, enumerate every solution, and test all eleven original forms on all 81 ordered pairs of each resulting basis. Exactly 9,288 pass, all distinct because X, K, and the graph section modulo K are unique. Joint histogram (t,b) for outside P:
```
{"1,4":72,"1,7":45,"1,8":3,"2,3":552,"2,4":48,"2,8":3,"2,9":1,"2,7":4,"3,2":4752,"3,3":928,"4,2":2496,"5,1":384}
```
Adding the [Klein all-rank lifted polynomial](https://github.com/eliottcassidy2000/math/blob/b29cc6b2281e9eec16d8bef31bc8664c1f22d534/research/erdos-star-all-rank-klein-downset-socle-polynomial-and-rank10-low-escape-exclusion.md) gives complete rank9 socle population b=1…9:
```
117440896,336731216,149515720,396843768,21252112,157480,204,6,1
```

In particular at the deepest outside dimension t=5 there are three projected addresses, each with 128 actual lifts, all with b=1. At b=9 the entire S itself is jointly null: this unique witness is contained in no rank10 space. Its coordinates and witnesses for every nonempty outside stratum, in the same original 34-bit basis, are:
```
{
  "1,4": [
    "21",
    "13153338176",
    "114689",
    "7340036",
    "10915845",
    "117440517",
    "1074009088",
    "15086446592",
    "12952010816"
  ],
  "1,7": [
    "15086446613",
    "2571005377",
    "11274289792",
    "4987005952",
    "7340036",
    "2476636160",
    "11492819972",
    "16160455680",
    "4228001954"
  ],
  "1,8": [
    "15086446613",
    "2571005377",
    "11274289792",
    "4987005952",
    "7340036",
    "2476636160",
    "11492819972",
    "16160455680",
    "4228117491"
  ],
  "2,3": [
    "124780564",
    "449",
    "4885899904",
    "114689",
    "1074009088",
    "7247757313",
    "9449302017",
    "142606376",
    "15032920064"
  ],
  "2,4": [
    "21",
    "13153338176",
    "114689",
    "7340036",
    "117440517",
    "1074009088",
    "15086446592",
    "12952010816",
    "15032920064"
  ],
  "2,8": [
    "15086446613",
    "2571005377",
    "218531460",
    "4987005952",
    "11500160000",
    "2476636160",
    "16160455680",
    "4228002802",
    "15980942588"
  ],
  "2,9": [
    "15086446613",
    "2571005377",
    "218531460",
    "4987005952",
    "11500160000",
    "2476636160",
    "16160455680",
    "4228117491",
    "15980942588"
  ],
  "2,7": [
    "15086446613",
    "2571005377",
    "218531460",
    "4987005952",
    "11500160000",
    "2476636160",
    "16160455680",
    "4235342838",
    "15980827901"
  ],
  "3,2": [
    "124780564",
    "449",
    "13153337985",
    "114689",
    "1074009088",
    "7247757313",
    "142606376",
    "14227080192",
    "13206864513"
  ],
  "3,3": [
    "124780564",
    "449",
    "13153337985",
    "114689",
    "10523311105",
    "7247757313",
    "142606376",
    "3564113557",
    "13228585621"
  ],
  "4,2": [
    "124780564",
    "449",
    "13153337985",
    "114689",
    "7247757313",
    "142606376",
    "14227080192",
    "13275553812",
    "74982037"
  ],
  "5,1": [
    "21",
    "114689",
    "7340036",
    "117440517",
    "12952010816",
    "1073742853",
    "121167872",
    "604029441",
    "67641344"
  ]
}
```
No space outside P can extend in rank10 by the completed previous census. Conversely every U⊂P extends to rank11/12 by the radical quotient extension theorem. Thus the maximal rank9 count is exactly 9,288.

## Sources remixed
- [March quotientope and H-DAG join failure](https://github.com/eliottcassidy2000/math/commit/f4c73cdf0528c8a0d2346c6e71598554ce0addda): lower objects need not lie under the previously enumerated maximal top class.
- [July minimal-cover ansatz-completeness failure](https://github.com/eliottcassidy2000/math/commit/d8c532895280bfceeca3111016d819a6f6ae507b): a successfully closed earlier level does not certify completeness after relaxing precision.
- [July tight-instance multi-lift control](https://github.com/eliottcassidy2000/math/commit/84f490087cb881c82e1acd5595f6c4ecc0f91082): projected shapes need actual full physical lifts, not one chosen representative.
- [Hadamard's mixed attachment kernel atlas](https://github.com/eliottcassidy2000/math/blob/e5aec88f03d2794a8f21013efa2f4fd83b019293/research/hadamard-star-exterior-mixed-attachment-kernel-complete-incidence-decomposition.md) distinguishes retained physical lift from coarse projection; here the same distinction is essential to the 959→9288 count.

## Full replay (Node JS)
The first part enumerates all projected addresses and the second replays each actual lift. The previous all-rank downset replay supplies the P contribution. No randomization.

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

let results=[];for(let t=1;t<=9;t++){let a=run(t);results.push(a);console.log({t,pool:a.pool,pass:a.h.slice(1).map(x=>x.pass),outside:a.out.length});}let records=results.filter(x=>x.out.length);
let H9={},samples={},byT={},ranks={};function pb(x){let y=0;while(x){x&=x-1n;y^=1}return y}
for(let {t,out} of records)for(let {bs,r,rank:expectedRank} of out){
if(r.length!==t+3)throw Error('rank');let K=nul(r,12).map(x=>comb(top,x)),A=extend(K,top),d=A.length,n=t*d,P=[];
let XX=bs.map(x=>X[x]);for(let i=0;i<t;i++)for(let j=0;j<t;j++)for(let l=0;l<11;l++){let bits=0n;for(let k=0;k<d;k++){if(par(comb(forms[l],XX[i])&A[k]))bits^=1n<<BigInt(j*d+k);if(par(comb(forms[l],A[k])&XX[j]))bits^=1n<<BigInt(i*d+k)}if(!push(P,bits,par(comb(forms[l],XX[i])&XX[j])))throw Error('bad consistency');}
let free=[];for(let i=0;i<n;i++)if(!P[i])free.push(i);if(free.length!==t*d-expectedRank)throw Error('bad dimension');
for(let m=0;m<2**free.length;m++){let z=0n;for(let i=0;i<free.length;i++)if(m>>i&1)z|=1n<<BigInt(free[i]);for(let i=0;i<n;i++)if(P[i]&&pb(z&P[i][0])!==P[i][1])z^=1n<<BigInt(i);
let U9=K.concat(XX.map((x,i)=>x^comb(A,Number(z>>BigInt(i*d)&((1n<<BigInt(d))-1n)))));if(rank(U9)!==9||U9.some(x=>U9.some(y=>forms.some(M=>par(comb(M,x)&y)))))throw Error('bad lift');let b=9+S.length-rank(S.concat(U9)),key=t+','+b;H9[key]=(H9[key]||0)+1;byT[t]=(byT[t]||0)+1;if(!samples[key])samples[key]=U9.map(x=>combB(U,x).toString());
}}
console.log({H9,byT,samples});
```
