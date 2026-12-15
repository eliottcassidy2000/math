# The binary edge-eight all-depth budget is at most d+13

For a binary background of range R, a single spike at edge distance at most eight follows its assigned affine Rule 90 chart through depth d if **H≥(d+13)R**. This sharpens the [d+60 bound](https://github.com/eliottcassidy2000/math/blob/aa77cb552fad71dd190454080e8e356066569a74/research/gilbreath_binary_eight_unrestricted_amplitude_plus_sixty_20261215.md), with no bound on quiet zeros. The known lower bound d+7 remains sharp infinitely often as a lower bound; this does not close the gap.

The proof keeps the current compressed seven-column state all the way from the initial state to the last reset, from reset to the live read, and across the two halves of each block. It uses the sixteen-step reset/translation split from the +60 proof. Write x,y for columns 4 and 8, and δ for quiet zeros. At each half-block the state records the two 12-state boxes and x in 0,…,21 or the high class x≥22. The [symbolic tail certificate](https://github.com/eliottcassidy2000/math/blob/30d8a3047d5e50617e3a73d6b6c91d8fd13ef097/research/gilbreath-binary-edge-eight-large-gap-reflected-return.md) shows that in the high class the output boxes and Δx are independent of x. Allow the high successor and every possible lower exit. For the joined live observer, x≥22 keeps the second inlet ≥16 since |Δx|≤6. Therefore the normalized terms defining the live offsets C,D of the +60 proof are nonincreasing on the high ray. The unsharpened reset and drift edge weights are constant on that ray; the sharpened reset offsets are handled by the interval calculation below.

The replay uses nine half-edge weights per ordered pair of compressed states (maximum independently in each weight). They bound:
1. The three quantities 2x−δ, 3x−δ, 4x−δ starting from the actual binary inlet box.
2. The two half-block increments of Y=2x+y−δ on a translation block. The respective weights are 2Δx+H−8−K−b and 2Δx+K+b−8, with H the number of quiet ones, b the last bit, and K the sum of the eight column-seven taps.
3. The two half-block contributions to each reset upper bound, namely 2x−δ+U and 4x−δ+L as derived in the +60 proof. The first half is propagated from the corresponding 2x−δ or 4x−δ potential; the second ends at the **actual** compressed successor of that same half-edge.

Seed Y at every reset endpoint using those bounds, as well as at the actual binary inlets. Propagate forward by translation weights on a graph with a half-block parity bit. This bounds any sequence because every block either translates or resets, and the first seven columns and their quiet bits evolve independently of y. In particular allowing paths even when their inequalities on y might not be met can only enlarge the upper bound. A partial terminal block embeds in a whole one.

The live read is bounded by max(Y(state)+C(state), 3x−δ(state)+D(state)), where each C,D uses the joined pair of halves. The two maxima over matching states are **13 and 7**. The global maximum of Y alone is 19; taking the live offset maximum separately would forfeit the saving. Columns 0–7 already use the [d+1 bound](https://github.com/eliottcassidy2000/math/blob/71ce3efb592928001bb9f5b11ce7058f73e9659a/research/gilbreath-single-spike-seven-edge-binary-certificate.md). This proves the result for the binary single-spike model, not for actual prime gaps.

## Tighter reset interval

Let Q=K_1−K_2+B in the scalar return y'=|Q−A−J(y)|. For a reset with y≥A the only possibility is y<Q, which gives y'=Q−y≤Q−A. If y<A, compute Jmax, the maximum of J on the integer interval [0,A−1]. Folding against one tap maps an integer interval to an integer interval, so the composition gives Jmax exactly. Then y'≤max(Q−A,A+Jmax−Q). Consequently the two reset terms in the +60 proof can be sharpened by subtracting A from U and adding Jmax−A to L. If A=0 the latter branch is absent.

On the tail x≥22, write the first seven taps as three small taps of sum S≤4, one large tap b=x+c with c≥−3, and three small taps of sum U≤4. The interval [0,A−1] becomes [0,b+U−1] after the first three folds: it contains the preimage S of 0, and the maximum is at the top endpoint since A−1≥2S. After folding against b, the maximum is exactly b, and the final three folds take that maximum to b−U. At each of those steps the upper endpoint is much larger than either the tap or the reflected lower endpoint. Thus Jmax−A=−S−2U is constant in x on the high ray. The sharpened U offset decreases with x, so the finite replay uses its safe upper envelope at the representative 22. The old reset formulas with their original offsets would give d+16 under the same state-aware propagation.

## Replay

```js
function solver(T=16){
const box=[];for(let a=0;a<2;a++)for(let b=0;b<3;b++)for(let c=0;c<2;c++)box.push([a,b,c]);
const id=(a,b,c)=>6*a+2*b+c;
const N=144*(T+1), D=(k,x)=>k*(T+1)+x;
const empty=-1e6;
const edges=Array.from({length:N},()=>new Map()), Cmax=new Int16Array(N),Dmax=new Int16Array(N);
Cmax.fill(-30000);Dmax.fill(-30000);
function half(k,w,x) {
 let e=[0,...box[k/12|0],x,...box[k%12]],A=0,E=0,H=0,M=0,F=0;const taps=[];
 for(let t=0;t<8;t++){
  if(t===7)E=e[7];else {taps.push(e[7]);A+=e[7];M=Math.max(M,e[7]);F=Math.max(F,A-t-1);}
  const h=w>>t&1;H+=h;
  for(let j=7;j>0;j--){const a=(t&j)===j,b=(t&(j-1))===j-1,z=e[j]-e[j-1];e[j]=a===b?Math.abs(z):(a?z:-z)+h;}
 }
 let lo=0,hi=Math.max(0,A-1);for(const v of taps){const u=Math.max(Math.abs(lo-v),Math.abs(hi-v));lo=lo<=v&&v<=hi?0:Math.min(Math.abs(lo-v),Math.abs(hi-v));hi=u;}
 return {J:A?hi:-10000,j:12*id(e[1],e[2],e[3])+id(e[5],e[6],e[7]),y:e[4],d:e[4]-x,A,E,K:A+E,H,M,F,b:w>>7};
}
const maxF=new Map();
function getF(k,x){const s=k*1000+x;if(!maxF.has(s)){let F=0;for(let w=0;w<256;w++) F=Math.max(F,half(k,w,x).F);maxF.set(s,F);}return maxF.get(s);}
for(let k=0;k<144;k++)for(let x=0;x<=T;x++)for(let w=0;w<256;w++){
 const a=half(k,w,x),{j,y,d,A,E,K,H,M,b}=a;
 const fs=-E-2*x+H-b-8+getF(j,y);
 Cmax[D(k,x)]=Math.max(Cmax[D(k,x)],fs);
 Dmax[D(k,x)]=Math.max(Dmax[D(k,x)],fs+M-x);
 const q=[2*d+H-8,3*d+H-8,4*d+H-8,2*d+H-8-K-b,2*d+K+b-8,
          2*d+K+H+b-8-A,2*d-K+2*H-b-8,
          2*d+A-E-2*x+H-b-8+a.J-A,2*d+K+b-8];
 const dest=x<T?[Math.min(y,T)]:[T,...Array.from({length:Math.max(0,T-y)},(_,i)=>y+i)];
 for(const z of dest){const v=D(j,z), E=edges[D(k,x)],e=E.get(v);if(e)for(let i=0;i<9;i++)e[i]=Math.max(e[i],q[i]);else E.set(v,q.slice());}
}
const init=[];
for(let k=0;k<144;k++)if(box[k/12|0][1]<=1&&box[k%12][1]<=1)for(let x=0;x<2;x++)init.push([D(k,x),x]);
function walk(c,score){
 let v=new Int32Array(N);v.fill(empty);for(const [j,x] of init)v[j]=score(x);
 for(let it=0;it<=N;it++){let ch=false;for(let i=0;i<N;i++)if(v[i]>empty)for(const [j,e] of edges[i]){
   if(v[j]<v[i]+e[c]){v[j]=v[i]+e[c];ch=true;}
 }if(!ch)return v;}
 throw Error("cycle");
}
const P2=walk(0,x=>2*x),P3=walk(1,x=>3*x),P4=walk(2,x=>4*x);
let v=new Int32Array(2*N);v.fill(empty);for(const [j,x] of init)v[j]=2*x+1;
let RU=new Int32Array(N),RL=new Int32Array(N);RU.fill(empty);RL.fill(empty);
for(let i=0;i<N;i++)for(const [j,e] of edges[i]){
 if(P2[i]!==empty)RU[j]=Math.max(RU[j],P2[i]+e[5]);
 if(P4[i]!==empty)RL[j]=Math.max(RL[j],P4[i]+e[7]);
}
for(let i=0;i<N;i++)for(const [j,e] of edges[i]){
 if(RU[i]!==empty)v[j]=Math.max(v[j],RU[i]+e[6]);
 if(RL[i]!==empty)v[j]=Math.max(v[j],RL[i]+e[8]);
}
for(let it=0;;it++){
 let ch=false;
 for(let i=0;i<N;i++)for(const [j,e] of edges[i]){
 if(v[i]!==empty&&v[i]+e[3]>v[j+N]){v[j+N]=v[i]+e[3];ch=true;}
 if(v[i+N]!==empty&&v[i+N]+e[4]>v[j]){v[j]=v[i+N]+e[4];ch=true;}
 }
 if(!ch)break;if(it>=2*N)throw Error("drift cycle");
}
let best=[empty,empty],at=[];
for(let i=0;i<N;i++){const cc=v[i]+Cmax[i],dd=P3[i]+Dmax[i];if(cc>best[0]){best[0]=cc;at[0]=[i,v[i],Cmax[i]];}if(dd>best[1]){best[1]=dd;at[1]=[i,P3[i],Dmax[i]];}}
return {T,best,at,max:[Math.max(...P2),Math.max(...P3),Math.max(...P4),Math.max(...v.slice(0,N))]};
}
const result=solver(22);
if(String(result.best)!=="13,7"||String(result.max)!=="9,15,21,19")throw Error(JSON.stringify(result));
```
