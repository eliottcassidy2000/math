# Order 21 double-action control: one loop reverses the exact order

This closes the first check from [the archive bridge](slack_seminar_gmail_bridge_21_two_regular_actions_and_camion_20261210.md). The 16 labeled tournaments from the two specified regular actions give four classes. The following Hamiltonian counts are **exact**. The columns for the spectral gain and two-loop predictor are numerical evaluations of the expressions in [the archived loop hypothesis](../hypotheses/HYP-9365-two-loop-law-for-hamiltonian-paths-in-regular-tournaments.md).

| Signs on the four orbital pairs | Exact H | Normalized H | One-loop gain | Two-loop predictor |
|---|---:|---:|---:|---:|
| ++++ | 122621733302733 | 2.516653660 | 2.661488267 | 2.517387801 |
| +++− | 123156134945235 | 2.527621568 | 2.607223291 | 2.517715041 |
| ++−+ | 123341961886353 | 2.531435427 | 2.599338934 | 2.525949070 |
| ++−− | 123180843548259 | 2.528128680 | 2.603729096 | 2.523958527 |

The one-loop gain ranks the four in precisely the **reverse** order. The two-loop correction recovers all six pair comparisons, though the numbers are not exact (largest absolute error in normalized H is ~0.00991). This is a four-class control using prescribed symmetries, not an asymptotic proof. The three-frequency term already knows about the additive arrangement of the phases; it does not rely on finding new deficit-six cases.

## Replay

The subset recurrence counts paths starting at one fixed vertex. Translation makes every starting vertex equivalent; multiply by 21. Each state is an integer sum of nonnegative counts and all computed states are far below the safe-integer cap. The table drops the fixed starting vertex and omits the endpoint bit in each state index. The Fourier computation uses the skew eigenvalues of the archive bridge and the loop formula, with the dumbbell term zero by vertex transitivity.

```js
const count = function count(a,b,c,d){const N=20, K=1<<19,full=(1<<N)-1,V=Array.from({length:21},(_,t)=>[t%7,(t/7)|0]),Q=new Set([1,2,4]);
function sign(x,j){if(j===0)return x?(Q.has(x)?a:-a):0;if(j===1)return x?(Q.has(x)?c:d):b;return-sign((7-x)%7,1);}
const out=(u,v)=>sign((V[v][0]-V[u][0]+7)%7,(V[v][1]-V[u][1]+3)%3)>0;
const before=new Int32Array(N),low=new Int32Array(N),dp=new Float64Array(N*K);let maximum=0;
for(let j=0;j<N;j++){low[j]=(1<<j)-1;if(out(0,j+1))dp[j*K]=1;for(let i=0;i<N;i++)if(out(i+1,j+1))before[j]|=1<<i;}
for(let M=1;M<=full;M++){if(!(M&(M-1)))continue;for(let W=M;W;W&=W-1){const b=W&-W,j=31-Math.clz32(b),R=M^b;let n=0;for(let U=R&before[j];U;U&=U-1){const i=31-Math.clz32(U&-U);n+=dp[i*K+(R&low[i])+((R>>>(i+1))<<i)];}
dp[j*K+(R&low[j])+((R>>>(j+1))<<j)]=n;
if(n>maximum)maximum=n;
}}
if(!Number.isSafeInteger(maximum))throw Error("precision");
const fixed=Array.from({length:N},(_,j)=>dp[j*K+K-1]).reduce((a,b)=>a+b,0),H=fixed*21;
if(!Number.isSafeInteger(H))throw Error("result precision");
return {signs:[a,b,c,d],fixed,H,maximum};};
const loops = function loops(a,b,c,d){
const n=21, V=Array.from({length:n},(_,t)=>[t%7,(t/7)|0]),Q=new Set([1,2,4]),x=V.map(([k,l])=>{const z=2*Math.PI*l/3;
return (k?Math.sqrt(7)*(Q.has(k)?1:-1)*(a+(c-d)*Math.cos(z))+2*(b-(c+d)/2)*Math.sin(z):2*(b+3*(c+d))*Math.sin(z))/n;});
const G=[],H=[],O=[];for(const [u,v] of V){let g=0,h=0,o=0;for(let t=0;t<n;t++){const [k,l]=V[t],z=2*Math.PI*(u*k/7+v*l/3),xx=x[t]*x[t];g+=xx/(1-xx)*Math.cos(z);h-=xx/(1+xx)*Math.cos(z);o+=x[t]/(1+xx)*Math.sin(z);}G.push(g/n);H.push(h/n);O.push(o/n);}
const theta=n*G.reduce((s,g,i)=>s+g*(H[i]**2-O[i]**2-(2/3)*g**2),0);
const X1=n*(2*G[0]*H[0]-1.5*G[0]**2)+theta;
const D1=x.reduce((s,u)=>s+2*u*u/(1-u**4),0),D2=x.reduce((s,u)=>s+2*u*u/(1-u*u)**2+2*u*u/(1+u*u)**2,0);
const Y=-n*X1-(D2+D1*D1-D1)/2;
const rho=Math.exp(.5*x.reduce((s,u)=>s+Math.log((1+u*u)/(1-u*u)),0));
return {rho,pred:rho*(1-Y/n),Y,theta};
};
let factorial=1;
for(let i=2;i<=21;i++) factorial*=i;
const expected=[122621733302733,123156134945235,123341961886353,123180843548259];
const reps=[[1,1,1,1],[1,1,1,-1],[1,1,-1,1],[1,1,-1,-1]];
for(const [i,s] of reps.entries()){
  const result=count(...s);
  if(result.H!==expected[i])throw Error("count mismatch");
  console.log({...result, kappa:result.H*2**20/factorial,...loops(...s)});
}
```
