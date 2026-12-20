# Exact two-row boxes in the streaming Gilbreath reset

The exact shared-middle step lowers the certified reset from 1904 to 1275 at 4096 half-gaps. It does **not** improve the reset at the later checkpoints below, even with thousands of stricter local bounds. This is a finite certificate, not an indefinite renewal theorem.

## Exact local rule

Write D(a,b)=|a−b|. Then D²(a,b,c)=min(|a−c|,|a+c−2b|). Given three independent parity progressions A,B,C, the minimum is the smaller of the distances to zero of A−C and A+C−2B. The second progression has spacing 2 unless both A and C are singletons, in which case its spacing can be taken as 4. For the maximum, for each fixed a,c the quantity is nondecreasing with the distance of b from (a+c)/2. Thus it suffices to use the two endpoints of B. For each endpoint b the maximum is max(far(A,b)−near(C,b), far(C,b)−near(A,b)). Here far and near are exact largest and smallest distances to the given progression. This gives the exact extrema over the box, not a claim that the whole box is jointly attainable.

Intersect the bounds with the one-step parity box and the usual two-stride upper bound; every concrete triple remains in the intersection. This combines [Gauss's shared-parent box](https://github.com/eliottcassidy2000/math/blob/dc6d97c5630a92123976802af48298b660e5770b/research/gauss-gilbreath-shared-parent-exact-two-row-staircase-bound.md) with [Shannon's streaming scheme](https://github.com/eliottcassidy2000/math/blob/594ef5f1141c15264e0d74bef0d0d3d0ecfbcca9/research/shannon-gilbreath-streaming-two-stride-reset-65536.md).

## Rooted audit

Start with the half-gaps from 3 to 5 onward. Keep 1 and 2 exact and replace each larger value by its two choices in the block of four beginning at 3,7,11,… with its observed parity. Start with a single half-gap (no assumed base certificate). At each append try the previous full binary row. At greater depths the older diagonals already have exact binary values, obtainable by the submask XOR formula; only the newest cell at each depth needs testing. If a row becomes entirely binary before or when that newest cell reaches the left side, the previously certified leading values are unchanged and the new terminal one follows: starting from the gap 3−2=1, the neighboring cells are twice the half-gap values, so either 0 or 2 keeps the leading value equal to 1.

| Half-gaps | Coarse reset | Exact-box reset | Exact-box binary width |
|---:|---:|---:|---:|
| 4096 | 1904 | 1275 | 2821 |
| 8192 | 2022 | 2022 | 6170 |
| 16384 | 4805 | 4805 | 11579 |
| 24576 | 11541 | 11541 | 13035 |
| 32768 | 14899 | 14899 | 17869 |

Through prime 386119, the result holds simultaneously for the 2^25395 allowed completions. The exact run made 217663044 cell updates and in 9411 of them tightened at least one endpoint versus the coarse update **on the same inputs**. It raised the streaming reset on 8292 appends, versus 8328 for the coarse run. These are comparisons of particular certificates, not of the best possible resets.

Next target: measure the effect of a tighter box at the last nonbinary gateway before entering the old certified binary suffix, rather than counting all local tightenings equally. Also separate the interval approximation loss from the remaining joint dependence between adjacent boxes.

## Replay (plain JavaScript)

```js
function run(N, exact) {
 const S=new Uint8Array(900000),P=[];
 for(let p=2;p<S.length&&P.length<N+2;p++)if(!S[p]){
   P.push(p);for(let j=p*p;j<S.length;j+=p)S[j]=1;
 }
 if(P.length!==N+2)throw Error("sieve");
 const lo=[],hi=[],par=[];let colors=0;
 for(let i=0;i<N;i++){
  const x=(P[i+2]-P[i+1])/2;
  lo[i]=x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1);
  hi[i]=lo[i]+(x>=3?2:0);par[i]=x&1;colors+=+(x>=3);
 }
 const L=Array.from({length:3},()=>new Int16Array(N)),H=Array.from({length:3},()=>new Int16Array(N)),seen=[-1,-1,-1];
 function parity(j,r){let v=0;for(let b=r;;b=(b-1)&r){v^=par[j-b];if(!b)return v}}
 function fill(j,to){if(j<0)return;const z=j%3;if(to<=seen[z])return;
  for(let r=seen[z]+1;r<=to;r++)L[z][r]=H[z][r]=parity(j,r);seen[z]=to;
 }
 const dist=(a,b,q)=>a>0?a:b<0?-b:(-a)%q===0?0:Math.min((-a)%q,q-(-a)%q);
 let d=0,raises=0,work=0,wins=0;const checks=[];
 for(let j=0;j<N;j++){
  const z=j%3,i=(j+2)%3,k=(j+1)%3,A=L[z],B=H[z],l=L[i],h=H[i],l2=L[k],h2=H[k];
  A[0]=lo[j];B[0]=hi[j];seen[z]=0;
  function step(r){
   const p=(l[r-1]^A[r-1])&1;
   let D=Math.max(p,l[r-1]-B[r-1],A[r-1]-h[r-1]),U=Math.max(h[r-1]-A[r-1],B[r-1]-l[r-1]);
   if(r>1){
    const s=r-2,a=l2[s],b=h2[s],c=A[s],e=B[s];
    U=Math.min(U,Math.max(b-c,e-a));
    if(exact&&U>D){
     const f=l[s],g=h[s];
     function ub(x){
      const an=x<a?a-x:x>b?x-b:(x-a)&1,cn=x<c?c-x:x>e?x-e:(x-c)&1;
      return Math.max(Math.max(x-a,b-x)-cn,Math.max(x-c,e-x)-an);
     }
     const u=f===g?ub(f):Math.max(ub(f),ub(g));
     const m=Math.min(dist(a-e,b-c,2),dist(a+c-2*g,b+e-2*f,a+c===b+e?4:2));
     if(u<U||m>D)wins++;
     U=Math.min(U,u);D=Math.max(D,m);
    }
   }
   if(U<D||(U&1)!==p||(D&1)!==p)throw Error([j,r,D,U]);
   A[r]=D;B[r]=U;work++;
  }
  const stop=Math.min(d,j);fill(j-1,stop-1);fill(j-2,stop-2);
  for(let r=1;r<=stop;r++)step(r);seen[z]=stop;
  const old=d;
  while(B[d]>1&&d<j){const r=++d;fill(j-1,r-1);fill(j-2,r-2);step(r);seen[z]=r}
  if(B[d]>1)throw Error(["unproved",j+1,P[j+2],d]);
  if(d>old)raises++;
  if((j+1)%8192===0||j===4095||j+1===N)checks.push([j+1,d,j+1-d,P[j+2],raises]);
 }
 return {checks,work,wins,colors};
}
console.log(run(32768,false));
console.log(run(32768,true));
```
