# The 3–5–7 wheel gives exact global distance two between seed words

[Cauchy's one-seed-bit audit](https://github.com/eliottcassidy2000/math/blob/92087be86982497e61e0a3e49aa09967ad980fa8/research/cauchy-gilbreath-row110-one-seed-bit-wheel-obstructions.md) compares to the actual prime tape. Here compare **any two** completions of the same opposite-parity raw bins {1,2},{3,4},… and starting prime 3, with no exact raw magnitudes, checkpoint primes, or supplied seed. On the 262,144-gap prefix, mod 3 allows pairs at output Hamming distance one at precisely **27 output coordinates**, all in the final 144 output coordinates. Mod 3 and 5 leave **one**, at index 261,918. The combined wheel {3,5,7} excludes all distance-one pairs. By the [global mod-3 injectivity theorem](https://github.com/eliottcassidy2000/math/blob/b764de413d3cb5269a74caaf0067cfced93ef5eb/research/hadamard-gilbreath-mod3-bins-global-seed-injectivity.md), distinct tapes cannot be at distance zero either.

Distance two is attained with that wheel. On the actual tape, make the following four half-gap changes, using zero-based raw indices:
```
262044: 6 -> 5
262046: 5 -> 6
262076: 6 -> 5
262078: 15 -> 16
```
The modified tape stays in the bins, passes the wheel, keeps the right endpoint 3,681,151 and the earlier leading wall. The two **full integer** depth-110 rows differ only at 261,934 (0→1) and 261,950 (1→0); the cap stays at 2. Thus the minimum is exactly two for integer row distance as well. A single wrong parity bit is detectable, but no one-error correction guarantee can hold in this wheel model. This does not assert that the modified tape consists of consecutive primes.

## Eliminate a unit output change without knowing either tape

Write e for the raw parity difference and let the requested output difference be one at i and zero elsewhere. Every possible e has a 128-periodic homogeneous component u plus a particular component f. Set h=i+110. Before h the particular component is zero. At and after h its nonzero phases relative to h are 0,2,16,18, since the formal inverse of (1+z)^110 over F2 is (1+z)^18/(1+z^128). The homogeneous component satisfies the cyclic depth-110 Pascal kernel condition.

At every adjacent pair of switch bins (lower endpoint 1 mod 3 after the anchor), the two corresponding raw flip bits must agree. Therefore each witnessed phase edge fixes the XOR of the two neighboring u-bits to the XOR contributed by f at its witness position. Only eight phase edges can change labels at this fault: the first affected witness positions are h−1,h,h+1,h+2,h+15,h+16,h+17,h+18, respectively. If an edge has witnesses on both sides of its switch position, the two labels conflict and the fault is impossible. Earliest and latest witnesses suffice. This leaves 139 candidates. The phase graph is connected, so each consistent edge assignment leaves at most two u, complements of one another. Check the homogeneous kernel and then run a two-track residue automaton with the flip mask fixed, allowing both tracks to choose their own legal gaps. This is a census over all pairs, not a test against a single privileged tape. For a stronger wheel, only the surviving candidates need to be retested.

```js
function oneFault(N=262144,d=110){
const P=128,S=new Uint8Array(Math.ceil(2*N*Math.log(2*N))),p=[];
for(let v=3;v<S.length&&p.length<N+1;v+=2)if(!S[v]){p.push(v);for(let j=v*v;j<S.length;j+=2*v)S[j]=1;}
const a=Uint8Array.from({length:N},(_,i)=>{const g=(p[i+1]-p[i])/2;return g-1+(g&1);}),lo=Array(P).fill(Infinity),hi=Array(P).fill(-1);
for(let i=1;i<N-1;i++)if(a[i]%3===1&&a[i+1]%3===1){lo[i%P]=Math.min(lo[i%P],i);hi[i%P]=i;}
if(lo.some(x=>!Number.isFinite(x)))throw Error("phase edge missing");
const S0=[0,2,16,18],D0=S0.flatMap(v=>[v-1,v]),q=[...Array(d+1).keys()].filter(j=>(j&d)===j),phase=[],kern=[],out=[],dp=[];
for(let m=0;m<3;m++){
 dp[m]=[];
 for(let flip=0;flip<2;flip++){
  const T=[];
  for(let state=0;state<9;state++){let k=0;
   for(let e=0;e<2;e++){
    const x=(state%3+2*(m+e))%3,y=(Math.floor(state/3)+2*(m+(e^flip)))%3;
    if(x&&y)k|=1<<(x+3*y);
   }T.push(k);
  }
  const M=new Uint16Array(512);
  for(let mask=1;mask<512;mask++){const lowest=mask&-mask;M[mask]=M[mask^lowest]|T[31-Math.clz32(lowest)];}
  dp[m].push(M);
 }
}
for(let i=0;i<N-d;i++){
 const h=i+d,edge=new Uint8Array(P);
 let ok=true;
 for(const off of D0){
  const j=h+off,r=(j+P)%P;
  if(lo[r]<j&&hi[r]>=j){ok=false;break;}
  edge[r]=+(hi[r]>=j);
 }
 if(!ok)continue;phase.push(i);
 if(edge.reduce((x,v)=>x^v,0))continue;
 const u=new Uint8Array(P);for(let r=0;r<P-1;r++)u[r+1]=u[r]^edge[r];
 if([...Array(P).keys()].some(r=>q.reduce((x,k)=>x^u[(r+k)&127],0)))continue;
 kern.push(i);
 for(let c=0;c<2;c++){
  let M=1;
  for(let j=0;j<N&&M;j++){
   let s=j-h,dx=+(s>=0&&((s&127)&18)===(s&127));
   M=dp[a[j]%3][u[j&127]^c^dx][M];
  }
  if(M)out.push([i,c]);
 }
}
return {phase,kern,out};
}
function screen(out,N=262144,d=110){
const S=new Uint8Array(Math.ceil(2*N*Math.log(2*N))),p=[];
for(let v=3;v<S.length&&p.length<N+1;v+=2)if(!S[v]){p.push(v);for(let j=v*v;j<S.length;j+=2*v)S[j]=1;}
const a=Uint8Array.from({length:N},(_,i)=>{const g=(p[i+1]-p[i])/2;return g-1+(g&1);});
const lead=out[0][0]+d,xmap=[];
for(const tests of [[3],[3,5],[3,7],[3,11],[3,13],[3,5,7]]){
const Q=tests.reduce((a,b)=>a*b,1),good=s=>tests.every(q=>s===q||s%q);
let H=[3];
for(let j=0;j<lead;j++){
 const safe=3+2*j>tests.at(-1),L=new Set();
 for(const u of H)for(let e=0;e<2;e++){
  const v=u+2*(a[j]+e);
  if(safe?tests.every(q=>v%q):good(v))L.add(safe?v%Q:v);
 }H=[...L];
}
const kept=[];
for(const [i,c] of out){
 if(c)throw Error("nonzero background");
 let Z=H.map(x=>[x,x]),h=i+d;
 for(let j=lead;j<N&&Z.length;j++){
  const M=new Map(),s=j-h,flip=+(s>=0&&((s&127)&18)===(s&127));
  for(const [u,v] of Z)for(let e=0;e<2;e++){
   const x=(u+2*(a[j]+e))%Q,y=(v+2*(a[j]+(e^flip)))%Q;
   if(tests.every(q=>x%q&&y%q))M.set(x+Q*y,[x,y]);
  }
  Z=[...M.values()];
 }if(Z.length)kept.push(i);
}
xmap.push([tests,H.length,kept]);
}
return xmap;
}
function shortFault(N=262144,d=110){
const S=new Uint8Array(Math.ceil(2*N*Math.log(2*N))),p=[];
for(let v=3;v<S.length&&p.length<N+1;v+=2)if(!S[v]){p.push(v);for(let j=v*v;j<S.length;j+=2*v)S[j]=1;}
const h=Uint8Array.from({length:N},(_,i)=>(p[i+1]-p[i])/2),Q=[3,5,7],known=100;
const s=N-known,rows=[];
function rec(j,u,w){
 if(j===N){rows.push([w,u]);return;}
 for(let flip=0;flip<2;flip++){
  const z=u+2*(h[j]+flip*(h[j]&1?1:-1));
  if(Q.every(q=>z%q))rec(j+1,z,w|(BigInt(flip)<<BigInt(j-s)));
 }
}
rec(s,p[s],0n);
const signs=[...Array(d+1).keys()].filter(k=>(k&d)===k);
const signatures=rows.map(([w])=>{let y=0n;for(let j=0;j<known;j++)if((w>>BigInt(j))&1n)for(const k of signs){const i=s+j-k;if(i>=0&&i<N-d)y^=1n<<BigInt(i-(s-d));}return y;});
const lookup=new Map();
for(let j=0;j<rows.length;j++)lookup.set(signatures[j],j);
for(let j=0;j<rows.length;j++)for(let i=0;i<known;i++)for(let k=i+1;k<known;k++){
 const z=lookup.get(signatures[j]^(1n<<BigInt(i))^(1n<<BigInt(k)));
 if(z!==undefined){const M=w=>Array.from({length:known},(_,j)=>j).filter(j=>(w>>BigInt(j))&1n).map(j=>[s+j,h[s+j],h[s+j]+(h[s+j]&1?1:-1)]);
 return {nrows:rows.length,changes:[M(rows[j][0]),M(rows[z][0])],end:[rows[j][1],rows[z][1]],out:[s-d+i,s-d+k]};
 }}
return {nrows:rows.length};
}
const R=oneFault(), S=screen(R.out), T=shortFault();
if(R.phase.length!==139||R.out.length!==27||
   S[1][2].join(",")!=="261918"||S[5][2].length||T.out.join(",")!=="261934,261950")
   throw Error("checkpoint");
```
