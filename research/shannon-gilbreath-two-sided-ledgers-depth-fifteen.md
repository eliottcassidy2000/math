# A two-sided loss-ledger upper bound at depth fifteen

For an absolute-difference cone of real depth 15 and cap M, let δ=M−apex, and let d_L,d_R be the distances of its two base endpoints to {0,M}. Then
```
min(d_L,d_R) ≤ (6156/55) δ.
```
This is an upper bound, not a sharpness claim. It extends the depth-13 [two-sided ledger](https://github.com/eliottcassidy2000/math/blob/f75903a9f0dd502d29c94b5e3cd5ec22a5d37c31/research/gilbreath-two-sided-loss-ledgers-depth-thirteen.md). At depth 14 this particular six-selector bank gives 966/13; [Gauss's later mixed-endpoint bank](https://github.com/eliottcassidy2000/math/blob/ca527fb3fdf3c9487347f491bc734a007f686486/research/gauss-gilbreath-mixed-endpoint-loss-ledgers-depth-fourteen.md) has the stronger 8253/115 there. The depth-15 result here is from the simpler bank, leaving mixed-endpoint improvements open.

Each fixed larger-parent turn word is covered by reflection with first turn 0. In the regime δ<M/T, each ledger carries the same nonnegative n+1 loss entries, which sum to δ. At a cap-one child the inward and outward distances sum to the child distance, and its opposite bit is certified if the inward bit is known. At other children use the two circle-triangle lower options or zero, never taking a coordinatewise maximum. A cap-zero child forces like bits when the three distances together are <M, as bounded either by the common coefficient sum or by the three named-site upper bounds. Use the six displayed scalar selectors only to choose valid lower forms. An upper pair gives a convex hull of n+1 pairs of coefficients as the loss proportions vary. The largest minimum of its coordinates occurs at a vertex or a segment crossing the diagonal; all pairwise crossings suffice. For each path keep the best of the six pairs, then maximize over paths. For δ≥M/T use the trivial endpoint bound Tδ/2, and δ=0 follows from exact cap rigidity. At depth 15 use T=70.

Archive lenses: [exact named-site bounds](https://github.com/eliottcassidy2000/math/blob/d47417a262c1273e2b22f989b4f9aba7c11bb915/research/gilbreath-real-cap-sharp-position-by-position-stability.md) provide the cap-bit fallback; [one shared observer](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) motivates keeping a vector common to both endpoints; and [synchronized phase costs](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) separate valid per-ledger choices from invalid coefficientwise mixing. The result does not concern actual prime windows.

## Replay (JavaScript)

```js
function led(n,T,MODE){
const cc=Array.from({length:n+1},(_,j)=>Array.from({length:j+1},(_,i)=>{if(!j)return 1;let N=Math.max(i,j-i)-1,k=N>>1,y=1;for(let x=1;x<=k;x++)y=y*(N+1-x)/x;return y}));const Z=Array(n+1).fill(0);
let out=[T,2,0];const I=x=>{if(!Number.isSafeInteger(x))throw Error('integer overflow');return x}; const add=(a,b)=>a.map((x,i)=>I(x+b[i])),sub=(a,b)=>a.map((x,i)=>I(x-b[i]));
const mods=MODE.map(m=>a=>a.reduce((sum,x,i)=>sum+(m===0?x*Math.abs(x):m===1?x:m===2?x*(i+1):m===3?x*(n+1-i):m===4?x*Math.abs(x)*(i+1):x*Math.abs(x)*(n+1-i)),0));
const pick=(f,...a)=>a.reduce((x,y)=>f(x)>=f(y)?x:y);
for(let w=0;w<(1<<(n-1));w++){
 let best=[Infinity,1];
 for(let f of mods){
 let U=[Z],L=[Z],bits=[1],p=0;
 for(let k=0;k<n;k++){
  let step=k?((w>>(k-1))&1):0,m=p+step,s=2*p+1-m,u=[],l=[],bt=Array(k+2).fill(-1);
  u[m]=l[m]=Z.map((_,r)=>+(r>k));u[s]=l[s]=Z.map((_,r)=>+(r===k));bt[m]=1;bt[s]=0;
  function site(i,j,h){
    if(bits[h]===1){u[i]=sub(U[h],l[j]);l[i]=pick(f,Z,sub(L[h],u[j]));if(bt[j]>=0)bt[i]=1-bt[j];}
    else{u[i]=add(u[j],U[h]);l[i]=pick(f,Z,sub(l[j],U[h]),sub(L[h],u[j]));
      if(bits[h]===0&&bt[j]>=0&&(Math.max(...add(add(u[i],u[j]),U[h]))<=T||Math.min(Math.max(...u[i]),cc[k+1][i])+Math.min(Math.max(...u[j]),cc[k+1][j])+Math.min(Math.max(...U[h]),cc[k][h])<=T))bt[i]=bt[j];}
  }
  for(let i=p-1;i>=0;i--)site(i,i+1,i);for(let i=p+2;i<k+2;i++)site(i,i-1,i-1);
  U=u;L=l;bits=bt;p=m;
 }
 let [X,Y]=[U[0],U[n]],pair=[0,1];
 for(let i=0;i<=n;i++){let x=X[i],y=Y[i];if(I(Math.min(x,y)*pair[1])>pair[0])pair=[Math.min(x,y),1];for(let j=i+1;j<=n;j++){let z=X[j],v=Y[j];if((x-y)*(z-v)<0){let a=I(I(x*(v-z))+I(z*(x-y))),b=I(x-y-z+v);if(b<0){a=-a;b=-b;}if(I(a*pair[1])>I(b*pair[0]))pair=[a,b];}}}
 if(best[0]===Infinity || I(pair[0]*best[1])<I(best[0]*pair[1]))best=pair;
 }
 if(I(best[0]*out[1])>I(out[0]*best[1]))out=[...best,w];
}
return out;
}
const modes=[0,1,2,3,4,5];
for (const [n,T,P,Q] of [[13,45,6160,137],[14,45,966,13],[15,70,6156,55]]) {
  const [a,b]=led(n,T,modes);
  if(a*Q!==b*P) throw Error([n,a,b]);
}
```
