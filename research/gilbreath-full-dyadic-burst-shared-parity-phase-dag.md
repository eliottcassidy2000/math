# Couple every append in a dyadic Gilbreath burst

[Euler tied the last three phases together](https://github.com/eliottcassidy2000/math/blob/5b5a0f0a560a45644e1142308d6f6753ade1b7f5/research/euler-gilbreath-three-append-shared-parity-cycle.md). Here is the exact full-burst version on the same coarse 32,768-gap rooted prefix. No new parities are supplied.

For period P=2^m let V_j be the span of the first j Pascal columns, 0≤j≤P, and put D x_i=x_i XOR x_(i+1). The unknown perturbation at phase j is x∈V_j; its predecessor is **uniquely D x** in V_(j−1). This uses the periodic Pascal identity, valid across the wrap since every bit of the binomial column uses only the low m address bits. Thus any two histories with the same current marked phase had the same earlier perturbations, not just identical current counts.

Let H_j(L,x) be the first boundary after L collecting the required B live hits in the baseline driver with perturbation x. Starting at the known reset, tabulate

    E_0(0) = H_0(reset,0),
    E_j(x) = H_j(E_(j−1)(D x), x).

A missing first hit is infinity. For each fixed history, taking the earliest allowed boundary is optimal because H_j is nondecreasing in its start. Induction now shows every table entry is the exact first-hit deadline for its history; taking the maximum gives the common certified binary suffix. This is exact for the stated sufficient first-hit strategy, not for the original integer recurrence with more detailed heights.

The point of the computation is that there are only 2^j histories to visit at stage j and each has one named predecessor. A whole burst uses **2^(P+1)−1 states**, not P·2^P separately replayed histories. At P=16 there are 131,071 states, and the direct and prefix-sum versions agree. Larger periods still have an exponential state count; this is not a polynomial-time assertion.

## Verified common suffix starts

```
period   cap   last three coupled   entire burst   saved sites
8         32          16045             15997          48
8         64          16162             16106          56
8        128          17322             17288          34
16        64          17463             17211         252
16       128          19704             19471         233
16       256          24267             23893         374
```

The winning numeric masks in period 16 are 37973, 1434, 58439 respectively, all unique. The three-stage implementation from Euler also agrees with restarting this recurrence at stage P−2 with the conservative earlier boundary. In particular maximizing over partially identified histories does not buy an illegitimate choice of clocks on successive bands.

The same operation appears as the guarded Ferrers-address quotient, the Pascal syndrome pairing, and the marked Rule 90 ancestor: retain the lowest-dimensional current register from which the history relevant to the next test can still be reconstructed. The remaining obstacle is an all-height renewal inequality, not a need to read the 16 parity bits.

## Direct replay

Each output stores [boundary, first winning mask, number of winners] at each stage.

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


function full(C,P){
 let [v,M]=encode(32768), start=14899,B=Math.max(C,M)-1,N=1<<P,phase=[0],r=new Int32Array(N).fill(start),stat=[];
 for(let j=0;j<=P;j++){
 if(j){let q=0;for(let i=0;i<P;i++)if((i&(j-1))===j-1)q|=1<<i;phase=phase.concat(phase.map(x=>x^q));}
 const n=new Int32Array(N);let best=0,win=-1,count=0;
 for(let x of phase){let k=r[x^((x>>>1)|((x&1)<<(P-1)))],b=B;for(;k<v.length&&b;k++)b-=v[k]^((x>>(k&(P-1)))&1);if(b)throw Error("no");n[x]=k;if(k>best){best=k;win=x;count=1}else if(k===best){win=Math.min(win,x);count++}}
 r=n;stat.push([best,win,count]);v=integrate(v);
 }
 return {P,C,B,stat};
}
return [[8,[32,64,128]],[16,[64,128,256]]].flatMap(([P,V])=>V.map(C=>full(C,P)));})());
```
