# Rule 30 ring images lose almost the same number of rows per tick, through twelve ticks

**Proved.** For the labeled \(n\)-ring let \(D_t(n)=2^n-|\operatorname{im}F^t|\), where \(F\) is periodic Rule 30. Write \(\rho>1\) for the real root of \(\rho^3-\rho^2-2=0\). For each \(1\le t\le12\),
\[
 D_t(n)=tD_1(n)+O_t((3/2)^n)\sim \frac{t}{2}\rho^n.
\]
There is a smaller, exact correction at tick two, led by the plastic constant, and the two missing-row cohorts have different limiting zero densities. These statements concern labeled periodic rows, not the center column from a single seed.

## Why successive losses add

Let \(F\) be any finite self-map, \(D=X\setminus F(X)\), and let \(E\) be the states whose one-step indegree is not one. The states missing by tick \(t\) belong to \(\bigcup_{j=0}^{t-1}F^j(D)\): trace back a preimage recursively whenever one exists. For a point in \(D\) whose next \(t-1\) images avoid \(E\), its \(j\)-th image has a unique chain of length \(j\) ending at that point, and belongs to \(\operatorname{im}F^j\setminus\operatorname{im}F^{j+1}\). For fixed \(j\), these images are distinct. Hence
\[
 t\bigl(|D|-\sum_{j=1}^{t-1}|D\cap F^{-j}E|\bigr)\ \le D_t\le\ t|D|.
\]

For a mixed row, Euclid's [signed inverse-pair dictionary](https://github.com/eliottcassidy2000/math/blob/fa5219b95dd43de475a06a5c0001e83ee49b6bfc/05-knowledge/results/euclid_rule30_ring_inverse_signed_tilings_exact_fibers_20261212.md) says the row is exceptional exactly when its four-state inverse scan has an invariant unordered pair, in which case it has exactly one. For each lag \(j\), run two copies of that pair automaton on \(x\) and \(F^j(x)\). A de Bruijn memory of \(2j\) bits supplies the radius-\(j\) rule: on appending a bit at the left (read right-to-left), emit the center bit and its \(j\)-step image. Keep the two pair states separately. The trace of the product counts all mixed overlaps, with nonnegative multiplicities. Cases in which either word is constant cost only \(O(3^j)\), since any point has at most three one-step preimages.

The product can be made sparse before finding strongly connected components. Generate only memory words which admit a path in the first pair automaton, and record its state after the rightmost \(j\) bits: this is exactly the state just before the next center bit is read. This preserves every closed walk. For each recurrent component with adjacency matrix \(B\), the replay certifies a positive integer vector \(w\) such that \(2Bw\le3w\), for all \(j=1,\dots,11\). Iterating the inequality gives a trace bound \(O_j((3/2)^n)\). This proves additivity through \(t=12\) by the elementary finite-map lemma, using Euclid's \(D_1(n)\sim\rho^n/2\). No estimate for arbitrarily growing \(t\) is asserted.

## Tick two has an exact plastic correction

Let \(\pi\) be the real root \(>1\) of \(\pi^3-\pi-1=0\). Define the lag-one unsigned and source-signed pair traces \(U(n),V(n)\), respectively, by the nonzero characteristic factors
\[
 (X^3-X-1)(X-1)(X^2+1),\qquad
 X^6-X^5-X^3+2X^2-2X+1.
\]
That is, each trace is the sum of the \(n\)-th powers of the roots, counted with multiplicity. Then, with \(I=1_{3\mid n}\),
\[
 2D_1(n)-D_2(n)=\tfrac12\bigl(U(n)-V(n)\bigr)+1-I
               = \tfrac12\pi^n+o(\pi^n).
\]

Here is why the exact correction counts missing sources with exceptional images, without overcounting. No mixed row has *two* missing predecessors. Track the two distinct **ordered** inverse states of such a proposed row, and on each of their two source rows run an unordered inverse-pair scan. A closed path with both latter signs negative would prove the contrary. The explicit product has only two cyclic components, both three-cycles, and the return sign in each source pair is positive on each. The constant zero row has the two constant predecessors, of which just the all-one is missing when \(3\nmid n\). The constant one row, if it has preimages, has three period-three translates of \(\ldots100100\ldots\); these are not exceptional, because the one-step tiling needs consecutive ones. The same direct check covers widths one and two.

Consequently two missing sources never map to the same row. A missing source makes its image newly missing precisely when the image has a single preimage. The correction therefore counts the missing sources whose images have more than one preimage. On mixed rows these are exactly the source-negative lag-one pair returns; the single possible constant contribution is \(1-I\). The two characteristic factors come from the nine cyclic states via Newton identities (all other eigenvalues are zero). For strict asymptotics the eight-state unsigned component contains two closed walks of length nine with opposite source signs at the same state. Equality in the Perron triangle inequality would force all closed walks of a given length at that state to have the same sign, so the signed radius there is strictly smaller than \(\pi\). The other component is a loop.

## The early and late missing rows look different

For a uniform row missing at tick one, the fraction of zeros tends in probability to \((1+\rho^2)/(6+\rho^2)\approx0.43663\), as in the one-step tiling. For a uniform row in \(\operatorname{im}F\setminus\operatorname{im}F^2\), the limit instead is
\[
 \frac{12+5\rho^2}{(6+\rho^2)\rho^3}\approx0.60960 .
\]
Indeed the new rows are in bijection with the missing sources with a regular image; excluding the \(O(\pi^n)\) exceptional-image cases does not change the empirical limit. The unsigned four-state pair automaton is primitive. Its left and right Perron vectors in pair order \(01,02,03,12\) are \((1,2/\rho,\rho,\rho)\) and \((1,\rho/2,\rho/2,1/\rho)\). For three consecutive scan bits \(a,b,c\) the output at their center is zero exactly when \(c=a\lor b\). The matrix of paths obeying this event has rows \((2,0,1,1),(1,1,1,0),(1,1,1,0),(0,0,0,2)\), yielding the displayed ratio. The cyclic Markov measure has concentration for a fixed-length cylinder by its spectral gap. Since missing outputs are asymptotically half of all exceptional rows, concentration persists after conditioning on the negative sign, without assuming that the sign and the cylinder counts are independent. In particular, the zero fraction of a uniformly chosen row missing by tick two has a two-atom limit of equal weights, not a single common frequency.

## Replay

The replay checks the exact finite-state determinants, the absence of simultaneous negative inverse pairs, all eleven rational spectral certificates and literal rings at small widths. It uses Node.js and no libraries.

~~~js

const R=n=>Array.from({length:n},(_,i)=>i);
const fm=[[0,2,3,3],[2,0,1,1]],p=R(4).flatMap(i=>R(4).filter(j=>j>i).map(j=>[i,j]));
const nxt=fm.map(f=>p.map(([a,b])=>p.findIndex(([x,y])=>Math.min(f[a],f[b])===x&&Math.max(f[a],f[b])===y)));
function matrix(t){
 const m=1<<(2*t), A=Array.from({length:36*m},()=>[]);
 function r(x){for(let j=0;j<t;j++){let z=0,r=2*(t-j)-1;for(let a=0;a<r;a++){let l=x>>a&1,c=x>>(a+1)&1,b=x>>(a+2)&1;z|=(l^(c|b))<<a;}x=z;}return x;}
 for(let s=0;s<m;s++)for(let bit=0;bit<2;bit++){
  const w=(s<<1)|bit, y=r(w), x=w>>t&1, u=w&(m-1);
  for(let i=0;i<6;i++)if(nxt[x][i]>=0)for(let j=0;j<6;j++)if(nxt[y][j]>=0)A[36*s+6*i+j].push(36*u+6*nxt[x][i]+nxt[y][j]);
 }
 return A;
}
function comp(A){
 const B=A.map(()=>[]);A.forEach((q,i)=>q.forEach(j=>B[j].push(i)));
 let a=new Uint8Array(A.length),ord=[],sets=[];
 for(let i=0;i<A.length;i++)if(!a[i]){
  const stack=[[i,0]];a[i]=1;
  while(stack.length){const top=stack.at(-1),x=top[0];if(top[1]===A[x].length){ord.push(x);stack.pop();continue;}let y=A[x][top[1]++];if(!a[y]){a[y]=1;stack.push([y,0]);}}
 }
 a.fill(0);
 for(let i of ord.reverse())if(!a[i]){
  let q=[i];a[i]=1;for(let j of q)for(let u of B[j])if(!a[u]){a[u]=1;q.push(u);}
  if(q.length>1||A[i].includes(i))sets.push(q);
 }
 return sets.map(q=>{let ids=new Map(q.map((v,i)=>[v,i]));return q.map(i=>A[i].filter(j=>ids.has(j)).map(j=>ids.get(j)));});
}

function compact(t){
 const m=2**(2*t);
 const use=[p.findIndex(([a,b])=>a===0&&b===1),p.findIndex(([a,b])=>a===0&&b===2),p.findIndex(([a,b])=>a===0&&b===3),p.findIndex(([a,b])=>a===1&&b===2)];
 const good=new Set(use), ids=new Map(),K=[],G=[];
 function go(n,state,s,mid){
  if(n===t)mid=state;
  if(n===2*t){for(let j of use){const k=s*36+6*mid+j;if(!ids.has(k)){ids.set(k,K.length);K.push(k);}}return;}
  for(let b=0;b<2;b++)if(good.has(nxt[b][state]))go(n+1,nxt[b][state],2*s+b,mid);
 }
 for(const s of use)go(0,s,0,-1);
 function r(x){for(let j=0;j<t;j++){let z=0,k=2*(t-j)-1;for(let a=0;a<k;a++){let l=x>>a&1,c=x>>(a+1)&1,b=x>>(a+2)&1;z|=(l^(c|b))<<a;}x=z;}return x;}
 for(const key of K){
  const s=Math.floor(key/36),i=Math.floor(key/6)%6,j=key%6, A=[];
  for(let b=0;b<2;b++){
   let w=2*s+b,x=w>>t&1,y=r(w),a=nxt[x][i],l=nxt[y][j],z=ids.get((w%m)*36+6*a+l);
   if(a>=0&&l>=0&&z!==undefined)A.push(z);
  }
  G.push(A);
 }
 return G;
}

function cert(B,p,q){
 let x=Array(B.length).fill(1);
 for(let j=0;j<2500;j++){
  let y=B.map(a=>Math.max(1,Math.ceil(q*a.reduce((s,k)=>s+x[k],0)/p)));
  if(y.every((z,i)=>z===x[i])){
   if(B.some((a,i)=>q*a.reduce((s,k)=>s+x[k],0)>p*x[i]))throw Error("certificate");return [j,Math.max(...x)];
  }
  if(y.some(k=>k>1e7))return null;x=y;
 }
 return null;
}

function checkSigns(){
 const ss=fm.map(f=>p.map(([a,b])=>f[a]>f[b]?1:0)), A=R(144).map(()=>[]);
 for(let s=0;s<4;s++)for(let bit=0;bit<2;bit++){
  const w=2*s+bit,x=w>>1&1,y=bit^(x|(w>>2&1)),u=w&3;
  for(let i=0;i<6;i++)for(let j=0;j<6;j++){let a=nxt[x][i],b=nxt[y][j];if(a>=0&&b>=0)A[36*s+6*i+j].push([36*u+6*a+b,ss[x][i]]);}
 }
 let f=new Uint8Array(144);f[110]=1;
 for(let n=0;n<9;n++)f=Uint8Array.from(A.map(R=>R.reduce((a,[j,s])=>a|(s?((f[j]&1)<<1)|((f[j]&2)>>1):f[j]),0)));
 if(f[110]!==3)throw Error("opposite 9-cycles");
}
checkSigns();

const exact=(()=>{

const ss=fm.map(f=>p.map(([a,b])=>f[a]>f[b]?1:0));
const A=R(144).map(()=>[]);
for(let s=0;s<4;s++)for(let loc=0;loc<2;loc++){
 let w=2*s+loc,b=w>>1&1,y=loc^(b|(w>>2&1)),u=w&3;
 for(let i=0;i<6;i++)for(let j=0;j<6;j++){let a=nxt[b][i],d=nxt[y][j];if(a>=0&&d>=0)A[36*s+6*i+j].push([36*u+6*a+d,ss[b][i]?-1:1]);}
}
function char(sign){
 let k=9, T=R(k+1).map(()=>0n);for(let i=0;i<144;i++){let f=Array(144).fill(0n);f[i]=1n;for(let n=1;n<=k;n++){f=A.map(a=>a.reduce((s,[j,v])=>s+f[j]*BigInt(sign?v:1),0n));T[n]+=f[i];}}
 let e=[1n];for(let n=1;n<=k;n++){let r=0n;for(let j=1;j<=n;j++)r-=e[n-j]*T[j];if(r%BigInt(n))throw Error("newton");e[n]=r/BigInt(n);}
 return {e:e.map(String),T:T.slice(1).map(String)};
}
return {plus:char(false),minus:char(true)};

})();
if(exact.plus.e.join()!=="1,-1,0,-1,0,0,1,0,0,0"||
 exact.minus.e.join()!=="1,-1,0,-1,2,-2,1,0,0,0")throw Error("determinants");
const both=(()=>{

const P=p, ord=R(4).flatMap(a=>R(4).filter(b=>a!==b).map(b=>[a,b]));
const ix=(a,b)=>ord.findIndex(([x,y])=>a===x&&b===y);
const z=Array.from({length:ord.length*36},()=>[]);
const sF=fm.map(f=>P.map(([a,b])=>f[a]>f[b]?1:0));
for(let k=0;k<ord.length;k++)for(let i=0;i<6;i++)for(let j=0;j<6;j++)for(let bit=0;bit<2;bit++){
 const [a,b]=ord[k], c=fm[bit][a],d=fm[bit][b],q=ix(c,d),u=nxt[a>>1][i],v=nxt[b>>1][j];
 if(q<0||u<0||v<0)continue;
 z[k*36+i*6+j].push([q*36+u*6+v,2*sF[a>>1][i]+sF[b>>1][j]]);
}
const L=comp(z.map(x=>x.map(t=>t[0]))).map(x=>x.length);
let parity=new Set();
for(let i=0;i<z.length;i++){
 let seen=new Set([4*i]),q=[4*i];
 for(let loc of q){let a=loc>>2,b=loc&3;for(let [x,c] of z[a]){let h=4*x+(b^c);if(!seen.has(h)){seen.add(h);q.push(h);}}}
 for(let b=1;b<4;b++)if(seen.has(4*i+b))parity.add(b);
}
return {L,parity:[...parity]};

})();
if(both.L.join()!=="3,3"||both.parity.length)throw Error("two missing parents");
const cap=[];
for(let j=1;j<=11;j++){
 const S=comp(compact(j)), C=S.map(B=>cert(B,3,2));
 if(C.some(x=>!x))throw Error("lag "+j+" not certified");
 cap.push([j,S.map(B=>B.length),C]);
}
const small=(()=>{

function roll(X,n){let Y=0;for(let i=0;i<n;i++)Y|=((X>>((i+n-1)%n)&1)^((X>>i&1)|(X>>((i+1)%n)&1)))<<i;return Y;}
function pair(X,n){let c=0;for(let i=0;i<6;i++){let s=i;for(let j=n-1;j>=0&&s>=0;j--)s=nxt[(X>>j)&1][s];if(s===i)c++;}return c;}
const tab=[];
for(let k=1;k<=5;k++){
 let sets=comp(compact(k));
 let prev=null;
 for(let n=1;n<=11;n++){
  const N=1<<n, roll1=R(N).map(x=>roll(x,n)), q=R(N).map(x=>pair(x,n));
  let trace=0;
  for(let x=0;x<N;x++){let y=x;for(let i=0;i<k;i++)y=roll1[y];trace+=q[x]*q[y];}
  let z=0;for(let B of sets)for(let i=0;i<B.length;i++){
   let a=Array(B.length).fill(0);a[i]=1;
   for(let j=0;j<n;j++)a=B.map(x=>x.reduce((s,k)=>s+a[k],0));
   z+=a[i];
  }
  if(z!==trace)throw Error(JSON.stringify({k,n,z,trace}));prev=z;
 }
 tab.push([k,prev]);
}
for(let n=1;n<=14;n++){
 const N=1<<n,F=R(N).map(x=>roll(x,n)),Fibre=new Uint8Array(N);F.forEach(y=>Fibre[y]++);
 const D=R(N).filter(x=>!Fibre[x]),size=[];
 let I=R(N);for(let t=1;t<=8;t++){
  I=[...new Set(I.map(x=>F[x]))];
  const A=D.filter(x=>{for(let j=1;j<t;j++){x=F[x];if(Fibre[x]!==1)return false;}return true;});
  const missing=N-I.length;
  if(missing>t*D.length||missing<t*A.length)throw Error("iterate");
 }
}
return tab;

})();
console.log({exact,both,cap,small});

~~~

## All twelve age cohorts

The same argument applies at each fixed age \(j=0,\ldots,11\). Among rows missing by tick \(t\le12\), let the age label be \(j\) when the row is still in the image at tick \(j\) but not at \(j+1\). The label tends to uniform on \(0,\ldots,t-1\). Conditional on age \(j\), the zero fraction concentrates at \(p_j\), the Perron probability that a marked allowed block of \(2j+1\) scan bits gives a zero at the center after \(j\) local updates. Thus the zero fraction converges in distribution to the equally weighted mixture of the first \(t\) probability atoms. The twelve evaluated centers are, in order:


```
0.43662796, 0.60959621, 0.43247913, 0.54458897, 0.50520328, 0.52087928, 0.48066241, 0.51249452, 0.48906613, 0.51050554, 0.49448711, 0.50215062
```

The exact algebraic specification is \(p_j=\ell^\top Q_j r/(\rho^{2j+1}\ell^\top r)\), with \(Q_j\) the integer matrix of those blocks by initial and final pair states. These values are not a claim about convergence as the age grows. This small independent snippet returns every \(Q_j\) and its numerical read:
~~~js

const R=n=>Array.from({length:n},(_,i)=>i);
const fm=[[0,2,3,3],[2,0,1,1]],p=R(4).flatMap(i=>R(4).filter(j=>j>i).map(j=>[i,j]));
const nxt=fm.map(f=>p.map(([a,b])=>p.findIndex(([x,y])=>Math.min(f[a],f[b])===x&&Math.max(f[a],f[b])===y)));

const data=(()=>{

const use=[0,1,2,3],rho=1.695620769559862, ell=[1,2/rho,rho,rho],v=[1,rho/2,rho/2,1/rho];
const r=ell.reduce((s,x,i)=>s+x*v[i],0);
function check(t){
 const q=use.map(()=>use.map(()=>0));
 function get(x){for(let j=0;j<t;j++){let y=0, n=2*(t-j)-1;for(let i=0;i<n;i++)y|=((x>>i&1)^((x>>(i+1)&1)|(x>>(i+2)&1)))<<i;x=y;}return x;}
 function g(n,a,w,i){if(n===2*t+1){if(!get(w))q[i][a]++;return;}for(let b=0;b<2;b++){let z=nxt[b][a];if(use.includes(z))g(n+1,z,2*w+b,i);}}
 for(let a of use)g(0,a,0,a);
 const z=q.reduce((s,x,i)=>s+ell[i]*x.reduce((s,a,j)=>s+a*v[j],0),0);
 return {t,p:z/(r*rho**(2*t+1)),q};
}
return R(12).map(check);

})();
console.log(data);
~~~
