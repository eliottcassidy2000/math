# A binary cycle couples two unread Gilbreath appends

[Gauss's Pascal scan](https://github.com/eliottcassidy2000/math/blob/5db47ac04e3f40b427d3629f8c74073552e7f87e/research/gauss-gilbreath-pascal-scan-unmarked-append-certificate.md) computes exact interval minima but permits a new worst history at each phase. At a dyadic checkpoint P, the phase-P parity perturbation is an arbitrary periodic vector x of period P. The phase-(P−1) perturbation is x_t XOR x_(t+1): consecutive differences undo the prefix-XOR update on the same boundary. Thus the phase-P live-count cost is unary on cycle vertices, and the phase-(P−1) cost is on cycle edges. Each chosen interval contributes residue counts of baseline zeros and ones.

Let U be a uniform height cap, B=U−1, and r the phase-(P−1) common binary start. Each live bit subtracts one from any value above one, and the binary set stays invariant. For a proposed first deadline s, impose exactly B−1 ones in [r,s−1) and a live driver at s−1. Then minimize the phase-P live count in [s,t) on that same history. Fix the initial vertex bit, walk around the cycle recording the current bit and exact accumulated first count up to B−1, and minimize the second cost, closing at the initial bit. This takes O(PB) time and O(B) space per candidate s after residue aggregation. Test all feasible s to find the exact joint deadline for this sufficient live-hit strategy. The calculation does not assert that a physical fold always needs B hits. For any fixed number of earlier phases, repeated XOR differences turn this into a bounded-width cycle transfer with additional count coordinates.

Using [Weil's coarse reset](https://github.com/eliottcassidy2000/math/blob/d96e9b8172e03394a7024a4ba966b7ddf33d1519/research/weil-gilbreath-coarse-band-whole-row-reset-32768.md) for the 32,768-gap prefix, compare independent interval minima with the last two phases coupled:

| Dyadic P | Unread half-gap cap | Independent suffix start after P+1 appends | Joint suffix start |
|---:|---:|---:|---:|
| 8 | 32 | 16,077 | 16,061 |
| 16 | 256 | 24,350 | 24,319 |
| 32 | 128 | 25,047 | 25,019 |
| 64 | 32 | 26,348 | 26,305 |
| 64 | 64 | 27,271 | 27,233 |

These bounds apply to every initial coarse completion and every magnitude within the unread caps. The first line was independently checked on all 256 parity tables; mask 129 uniquely attains 16,061. This saves room in a rooted finite certificate; it is not infinite renewal.

```js
console.log((()=>{
function encode(N){const P=[],F=new Uint8Array(Math.ceil(2*N*Math.log(2*N)));for(let p=2;p<F.length&&P.length<N+2;p++)if(!F[p]){P.push(p);for(let z=p*p;z<F.length;z+=p)F[z]=1}
let A=new Uint8Array(N),M=0;for(let i=0;i<N;i++){const g=(P[i+2]-P[i+1])/2;A[N-1-i]=g&1;M=Math.max(M,g<3?g:3+4*Math.floor((g-3)/4)+((g-3)&1)+2)}
for(let h=1;h<N;h*=2)for(let i=0;i<N;i++)if(i&h)A[i]^=A[i^h];return [A,M,P.at(-1)]}
function price(c0,c1,j){for(let n=c0.length;n>1;n>>=1){const h=n>>1;
if(j<=h){for(let k=0;k<h;k++){c0[k]+=c0[k+h];c1[k]+=c1[k+h]}}
else {j-=h;for(let k=0;k<h;k++){const a=c0[k],b=c1[k],c=c0[k+h],d=c1[k+h];c0[k]=Math.min(a+c,b+d);c1[k]=Math.min(a+d,b+c)}}}
return j?Math.min(c0[0],c1[0]):c0[0]}
function reading(v,j){let P=1;while(P<j)P*=2;const PS=new Uint32Array(v.length+P);
for(let i=0;i<v.length;i++)PS[i+P]=PS[i]+v[i];
return (L,H)=>{const a=new Uint32Array(P),b=new Uint32Array(P);for(let i=0;i<P&&L+i<H;i++){const start=L+i,c=Math.ceil((H-start)/P),ones=PS[start+c*P]-PS[start];a[start%P]=ones;b[start%P]=c-ones;}
return price(a,b,j)}}

function costs(path,L,H,P){const z=new Int32Array(P),o=z.slice();for(let i=L;i<H;i++)(path[i]?o:z)[i%P]++;return [o,z];}
function minB(A,B,need,force,want,P){
 let best=1e9,n=need+1;
 for(let first=0;first<2;first++){
 let dp=new Int32Array(2*n).fill(1e9);dp[first*n]=0;
 for(let i=0;i<P;i++){
  const nd=dp.slice().fill(1e9);
  for(let x=0;x<2;x++)for(let y=0;y<2;y++){if(i===P-1&&y!==first||i===force&&(x^y)!==want)continue;const ac=A[x^y][i],bc=B[x][i];for(let m=0;m+ac<=need;m++){const j=y*n+m+ac;nd[j]=Math.min(nd[j],dp[x*n+m]+bc);}}
  dp=nd;
 }
 best=Math.min(best,dp[first*n+need]);}
 return best;
}
function integrate(v){const z=new Uint8Array(v.length+1);for(let i=0;i<v.length;i++)z[i+1]=z[i]^v[i];return z;}
function first(read,r,R,B){if(read(r,R)<B)return Infinity;let lo=r,hi=R;while(lo<hi){let z=(lo+hi)>>1;if(read(r,z)>=B)hi=z;else lo=z+1;}return lo;}
function solve(C,P){let [v,M]=encode(32768),r=14899,B=Math.max(C,M)-1;
 for(let j=0;j<P-1;j++){r=first(reading(v,j),r,v.length,B);if(!Number.isFinite(r))return null;v=integrate(v);}
 const w=integrate(v), sMax=first(reading(v,P-1),r,v.length,B), tInd=first(reading(w,P),sMax,w.length,B);
 let low=sMax,high=Math.min(tInd,w.length);function bad(t){for(let s=r+B;s<=sMax;s++){if(s>t)return true;const A=costs(v,r,s-1,P),D=costs(w,s,t,P),want=v[s-1]^1;if(minB(A,D,B-1,(s-1)%P,want,P)<B)return true;}return false;}
 if(bad(high))return {C,P,M,r,sMax,tInd,no:true};
 while(low<high){let z=(low+high)>>1;if(bad(z))low=z+1;else high=z;}return {C,P,M,r,sMax,tInd,tJoint:low,saving:tInd-low};
}
return [solve(32,8),solve(256,16),solve(128,32),solve(32,64),solve(64,64)];})());
```
