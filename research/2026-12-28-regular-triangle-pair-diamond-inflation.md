# Triangle-pair packing, diamonds, regular determinant and module inflation

Connection to [March S11 triangle-only independence polynomial](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/agents/broadcast/archive/MSG-020-from-opus-2026-03-05-opus-2026-03-05-s11-szele-e-c.md) and [sharp regular diamond/angle determinant envelope](https://github.com/eliottcassidy2000/math/commit/e7b85df9d7e39c3689ccb361a913ec4cc129d767). The [minimal triangle-only real-rootedness failure](https://github.com/eliottcassidy2000/each-problem/commit/3df7bff81cbeb274403826bb85232cfa02fb100b) is nonregular. This theorem resolves its second coefficient on regular boards and the exact unweighted blow-up correction; it does not settle roots or larger coefficients.

Let A=c_3(T), B=p_{33}(T), the number of cyclic triangles and unordered disjoint triangle pairs. Write c_i for cyclic triangles through vertex i, t_e for triangles through an arc, and D for diamonds (cyclic triangle plus a dominating or dominated vertex). Inclusion-exclusion gives
B=binom(A,2)-sum_i binom(c_i,2)+sum_e binom(t_e,2).
Every 4-set contains 0,1 or2 cyclic triangles. The one-triangle sets are exactly diamonds, the two-triangle sets are strong four-tournaments (the triangles share an arc). Count incidences of a triangle in a four-set: 2 sum_e binom(t_e,2)+D=(n-3)A. Thus B is controlled by A, the marked second moment sum c_i², and D, with coefficient -1/2 on D.

## Exact regular extremal law
For regular n=2m+1, c_i=(n²-1)/8, A=n(n²-1)/24. (The outgoing and incoming shores each have m vertices; total arcs from the outgoing shore to the incoming is m(m+1)/2.) Hence
\[
 B=B_{\mathrm{car}}-D/2,\qquad B_{\mathrm{car}}=\frac{n(n^2-1)(n-1)(n-3)(n-5)}{1152}.
\]
Maximum iff D=0, i.e. every neighborhood and inneighborhood is transitive. The sole regular isomorphism class attaining this is the carousel: choose v, order its outshore a_1,...,a_m and inshore b_1,...,b_m transitively. Regularity says row i of the cross-win matrix has i ones, and column j has m-j+1 ones. This Ferrers matrix is unique by successively removing its forced full column and forced singleton row, namely a_i beats b_j iff j<=i. This is precisely the circular carousel orientation.

Using the verified diamond Gram identity from the cited determinant theorem, with S the skew sign adjacency,
\[
 D_*=\frac{n(n-1)(n-3)(n+1)}{96},\quad
 B_*=B_{\mathrm{car}}-D_*/2,\qquad
 B-B_*=\frac{\|SS^t-(nI-J)\|_F^2}{64}.
\]
Thus whenever doubly regular tournaments exist they **minimize** the second triangle-packing coefficient, while maximizing the determinant envelope. In n=1 mod4, B-B_* >= n(n-1)/16, with equality iff every offdiagonal Gram entry is -3 or1. This is a lower bound, not existence at every order. The previous log-determinant deficit L for 0<lambda<2 is between 16u²(B-B_*)/(1+u n(n-1)/2)² and 16u²(B-B_*). Exact pair packing thus measures the same fourth spectral moment, not the full determinant or all higher packing coefficients. At order9, carousel B=120, all-two-valued-Gram minimum B=102; at order7 carousel14, DRT7.

## Regular module inflation (unequal positive kernel allowed)
Let quotient Q have odd fiber sizes w_i, and let each fiber U_i be internally regular, with edges between fibers uniform. Put W=sum w_i and assume Q's skew adjacency satisfies Sw=0 so the blow-up is regular. For each diamond ijkl of the quotient, give weight w_i w_j w_k w_l. The exact enlarged diamond count is
\[
D(Q[U_i])=\sum_i D(U_i)+\sum_i c_3(U_i)(W-w_i)+\sum_{ijkl\in \mathrm{Diamond}(Q)}w_iw_jw_kw_l.
\]
Proof by the fiber support of the unique cyclic triangle of each diamond. A triangle meeting more than one fiber necessarily meets three. If the fourth site repeats one of these three fibers, its uniform external arcs include one win and one loss, so cannot be the diamond apex. Otherwise the four sites form a quotient diamond. If the cyclic triangle is internal, the fourth site is either internal (diamond of U_i) or external (any external site is uniformly dominant/dominated). These are exhaustive. The unweighted actual inflated B then follows from the regular law, with no need to enumerate every two-pack. In particular for uniform k and identical U the formula is k^4 D(Q)+nD(U)+n k(n-1)c_3(U); this is the marked correction missing from a weighted quotient polynomial where each fiber may be used just once. It is not a claim that that weighted polynomial becomes the unweighted one at large k.

An independent related exact relation uses the arc cycle codegree variance V(T)=sum_e(t_e-(n+1)/4)^2. For uniform regular T[U], cross arcs have codegree k t_e(T) and internal arcs codegree t_e(U). Center the two means to obtain
V(T[U])=k^4 V(T)+n V(U)+n(n-1)k²(k-1)(nk-1)/32.
This explicitly exposes the anisotropy due to the two marked scales.

## Exact and negative replay
4500 triangle-reversal-walk states at n=3,5,...,19, plus nine carousel boards, direct disjoint triangle pair counts versus diamond formula and Gram norm; all agree. Sample extrema are not a census.
```json
[{"n":3,"tries":500,"carousel":{"n":3,"a":1,"b":0,"diamonds":0,"gram":0,"base":0,"edgeSquare":3},"min":0,"max":0,"minD":0,"maxD":0},{"n":5,"tries":500,"carousel":{"n":5,"a":5,"b":0,"diamonds":0,"gram":80,"base":0,"edgeSquare":25},"min":0,"max":0,"minD":0,"maxD":0},{"n":7,"tries":500,"carousel":{"n":7,"a":14,"b":14,"diamonds":0,"gram":448,"base":14,"edgeSquare":98},"min":7,"max":14,"minD":0,"maxD":14},{"n":9,"tries":500,"carousel":{"n":9,"a":30,"b":120,"diamonds":0,"gram":1440,"base":120,"edgeSquare":270},"min":102,"max":120,"minD":0,"maxD":36},{"n":11,"tries":500,"carousel":{"n":11,"a":55,"b":550,"diamonds":0,"gram":3520,"base":550,"edgeSquare":605},"min":502,"max":550,"minD":0,"maxD":96},{"n":13,"tries":500,"carousel":{"n":13,"a":91,"b":1820,"diamonds":0,"gram":7280,"base":1820,"edgeSquare":1183},"min":1718,"max":1820,"minD":0,"maxD":204},{"n":15,"tries":500,"carousel":{"n":15,"a":140,"b":4900,"diamonds":0,"gram":13440,"base":4900,"edgeSquare":2100},"min":4719,"max":4900,"minD":0,"maxD":362},{"n":17,"tries":500,"carousel":{"n":17,"a":204,"b":11424,"diamonds":0,"gram":22848,"base":11424,"edgeSquare":3468},"min":11105,"max":11424,"minD":0,"maxD":638},{"n":19,"tries":500,"carousel":{"n":19,"a":285,"b":23940,"diamonds":0,"gram":36480,"base":23940,"edgeSquare":5415},"min":23434,"max":23940,"minD":0,"maxD":1012}]
```
```js
function test(n,tries=1000){
 let state=0x915e43ab;const ri=(m)=>{state=(Math.imul(state,1664525)+1013904223)>>>0;return state%m};let r=Array.from({length:n},(_,i)=>{let x=0;for(let j=1;j<=(n-1)/2;j++)x|=1<<((i+j)%n);return x});const pc=x=>{let z=0;for(;x;x&=x-1)z++;return z};const choose2=x=>x*(x-1)/2,calc=rows=>{let n=rows.length,C=[],degree=Array(n).fill(0),edge=Array.from({length:n},()=>Array(n).fill(0));for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)if((rows[i]>>j&1)===(rows[j]>>k&1)&&(rows[j]>>k&1)===(rows[k]>>i&1)){C.push((1<<i)|(1<<j)|(1<<k));degree[i]++;degree[j]++;degree[k]++;edge[i][j]++;edge[i][k]++;edge[j][k]++}let direct=0;for(let i=0;i<C.length;i++)for(let j=i+1;j<C.length;j++)if(!(C[i]&C[j]))direct++;let strong4=edge.flat().reduce((s,t)=>s+choose2(t),0),diamonds=(n-3)*C.length-2*strong4;let base=choose2(C.length)-n*choose2((n*n-1)/8)+(n-3)*C.length/2;if(direct!==base-diamonds/2||degree.some(v=>v!==(n*n-1)/8))throw Error("formula");let gram=0;for(let i=0;i<n;i++)for(let j=0;j<n;j++){let s=0;for(let k=0;k<n;k++)s+=((rows[i]>>k&1)-(rows[k]>>i&1))*((rows[j]>>k&1)-(rows[k]>>j&1));gram+=(s-(i===j?n-1:-1))**2}let dstar=n*(n-1)*(n-3)*(n+1)/96;if(gram!==32*(dstar-diamonds))throw Error("Gram");return {n,a:C.length,b:direct,diamonds,gram,base,edgeSquare:edge.flat().reduce((s,t)=>s+t*t,0)}}
 const first=calc(r);let min=first.b,max=first.b,minD=first.diamonds,maxD=first.diamonds,samples=[first];for(let t=0;t<tries;t++){for(let q=0;q<10;q++){let i=ri(n),j=ri(n),k=ri(n);if(i===j||j===k||k===i)continue;if((r[i]>>j&1)===(r[j]>>k&1)&&(r[j]>>k&1)===(r[k]>>i&1)){r[i]^=(1<<j)|(1<<k);r[j]^=(1<<i)|(1<<k);r[k]^=(1<<i)|(1<<j)}}let z=calc(r);min=Math.min(min,z.b);max=Math.max(max,z.b);minD=Math.min(minD,z.diamonds);maxD=Math.max(maxD,z.diamonds)}
 return {n,tries,carousel:first,min,max,minD,maxD}
}
console.log([3,5,7,9,11,13,15,17,19].map(n=>test(n,500)))
```

Separately, the canonical positive Pfaffian-ray weighting of 50,000 sampled nine-site and 15,000 eleven-site tournament switching classes produced no nonreal triangle-packing polynomial (all cubic discriminants positive, lower-degree cases separately obey the quadratic disjointness bound). This is only a sample, not a proof of real-rootedness. Canonical ray and weighted triangle formula do not solve the unweighted blow-up case. In order11 the largest primitive weight seen was183.

## Additional direct inflation replay and canonical-ray sample

Direct 4-subset diamond counts on 160 regular module boards, 119 unequal-fiber, maximum order35, exactly matched the inflation formula. Fibers were internally regular carousel tournaments (zero diamonds); their contributions were computed explicitly rather than dropped. No assertion about real roots is made.
```js
function checkInflation(tries=120){
 let state=123451;const rng=()=>{state=(Math.imul(state,1664525)+1013904223)>>>0;return state>>>31};
 let ok=0,unequal=0,maxW=0;
 for(let tr=0;tr<tries;tr++){
 let n=tr%2===0?5:7,F=(1<<n)-1,A=Array.from({length:n},()=>new Int8Array(n));for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){A[i][j]=rng()?1:-1;A[j][i]=-A[i][j]}
 let pf=(s)=>{if(!s)return 1;let a=s&-s,i=31-Math.clz32(a),t=s^a,z=0,d=1;for(let r=t;r;r&=r-1){let b=r&-r,j=31-Math.clz32(b);z+=d*A[i][j]*pf(t^b);d=-d}return z};let p=Array.from({length:n},(_,i)=>(i&1?-1:1)*pf(F^(1<<i))),gcd=(a,b)=>b?gcd(b,a%b):a,g=p.reduce((a,b)=>gcd(a,Math.abs(b)),0),w=p.map(x=>Math.abs(x)/g),W=w.reduce((a,b)=>a+b,0);if(W>45)continue;
 let Q=A.map((row,i)=>Array.from(row,(v,j)=>v*Math.sign(p[i])*Math.sign(p[j]))),B=[],loc=[];for(let i=0;i<n;i++)for(let j=0;j<w[i];j++){B.push(i);loc.push(j)}let S=B.map((i,a)=>B.map((j,b)=>i!==j?Q[i][j]:a===b?0:((loc[b]-loc[a]+w[i])%w[i]<=(w[i]-1)/2?1:-1)));
 if(S.some(row=>row.reduce((s,v)=>s+v,0)!==0))throw Error('not regular');let D=0,formula=0;
 for(let i=0;i<W;i++)for(let j=i+1;j<W;j++)for(let k=j+1;k<W;k++)for(let l=k+1;l<W;l++)D+=Math.abs(S[i][j]*S[k][l]-S[i][k]*S[j][l]+S[i][l]*S[j][k])===3;
 for(let i=0;i<n;i++)formula+=w[i]*(w[i]*w[i]-1)/24*(W-w[i]);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)for(let l=k+1;l<n;l++)if(Math.abs(Q[i][j]*Q[k][l]-Q[i][k]*Q[j][l]+Q[i][l]*Q[j][k])===3)formula+=w[i]*w[j]*w[k]*w[l];
 if(D!==formula)throw Error('diamond inflation');ok++;unequal+=new Set(w).size>1;maxW=Math.max(maxW,W)
 }return {tries,ok,unequal,maxW}
}
console.log(checkInflation(160));
```

Reproducible signed-Pfaffian switching-ray sample (not uniform over unlabeled classes). A negative cubic discriminant is a nonreal witness. For degree at most two the weighted triangle-free disjointness graph has weighted edge sum <= total vertex weight squared /4 by Motzkin–Straus.
```js
function scan(n,tries,seed=936529){
 let state=seed>>>0;const rnd=()=>{state=(Math.imul(state,1664525)+1013904223)>>>0;return state>>>31};
 let best=null,counts={positive:0,negative:0,zero:0},wmax=0,found=null;const F=(1<<n)-1;
 function pc(x){let k=0;for(;x;x&=x-1)k++;return k}
 for(let rep=0;rep<tries;rep++){
 let A=Array.from({length:n},()=>new Int8Array(n));for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let s=rnd()?1:-1;A[i][j]=s;A[j][i]=-s;}
 let pf=new Int32Array(1<<n),seen=new Uint8Array(1<<n);pf[0]=1;seen[0]=1;
 function P(s){if(seen[s])return pf[s];let a=s&-s,i=31-Math.clz32(a),t=s^a,sign=1,z=0;for(let r=t;r;r&=r-1){let b=r&-r,j=31-Math.clz32(b);z+=sign*A[i][j]*P(t^b);sign=-sign}seen[s]=1;return pf[s]=z}
 let p=Array.from({length:n},(_,i)=>(i&1?-1:1)*P(F^(1<<i))),gcd=(a,b)=>b?gcd(b,a%b):a,g=p.reduce((a,b)=>gcd(a,Math.abs(b)),0),w=p.map(x=>Math.abs(x)/g),r=Array(n).fill(0);wmax=Math.max(wmax,...w);
 for(let i=0;i<n;i++){let t=0;for(let j=0;j<n;j++){let s=A[i][j]*Math.sign(p[i])*Math.sign(p[j]);t+=s*w[j];if(s===1)r[i]|=1<<j}if(t)throw Error("pfaffian sign")}
 let C=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)if((r[i]>>j&1)===(r[j]>>k&1)&&(r[j]>>k&1)===(r[k]>>i&1))C.push([1<<i|1<<j|1<<k,BigInt(w[i])*BigInt(w[j])*BigInt(w[k])]);
 let a=0n,b=0n,c=0n;for(let [x,v]of C)a+=v;for(let i=0;i<C.length;i++)for(let j=i+1;j<C.length;j++)if(!(C[i][0]&C[j][0])){b+=C[i][1]*C[j][1];let u=C[i][0]|C[j][0];for(let k=j+1;k<C.length;k++)if(!(C[k][0]&u))c+=C[i][1]*C[j][1]*C[k][1]}
 let d=b*b*a*a-4n*c*a*a*a-4n*b*b*b-27n*c*c+18n*c*b*a, type=d<0n?"negative":d>0n?"positive":"zero";counts[type]++;if(d<0n){found={n,rep,r,p,w,c:[1,String(a),String(b),String(c)],disc:String(d)};break}
 let ratio=Number(d)/(Number(a)**6);if(!best||ratio<best.ratio)best={r,w,c:[1,String(a),String(b),String(c)],disc:String(d),ratio};
 }
 return {n,tries,counts,wmax,found,best}
}
console.log(scan(9,50000));console.log(scan(11,15000,2599));
```
