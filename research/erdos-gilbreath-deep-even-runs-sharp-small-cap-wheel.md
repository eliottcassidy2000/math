# Deep even runs have sharp small-cap prime-wheel ceilings

The [first-row divisible rails](https://github.com/eliottcassidy2000/math/blob/ef6635564cb07af403983e4c193bf6d2eefee04e/research/littlewood-gilbreath-divisible-rail-sharp-wheel-cutoffs.md) keep the underlying half-gaps on one residue rail. In deeper rows, parity allows nonconstant rails. Here are exact all-prime-admissible ceilings, also unconditional upper bounds for actual consecutive primes above 19. Entry counts include zeros.

| cap on underlying half-gaps | depth 2 | depth 3 | depth 4 |
|---|---:|---:|---:|
| 3 | 5 | 4 | 6 |
| 4 | 10 | 9 | 9 |

At cap four, the depth-two and depth-three ceilings use an **alternating** odd/even half-gap rail, not a constant one. For depth four, an even/odd/odd/odd rail does better: 14 prime sites rather than 13 on the alternating rail. Thus a deeper row can remain even for as long as the preceding one despite needing one more input for every cell.

## Proof

Modulo two, absolute differencing equals forward differencing. A consecutive length-L depth-d even run therefore constrains the parity of precisely L+d half-gaps. At depth two the parity period divides two, since the polynomial is 1+X². At depth three the relation is 1+X+X²+X³; subtract two consecutive equations to get period four, and the four-bit block must have even weight. At depth four the parity period divides four, with no weight restriction. These descriptions hold on a finite interval without padding: the respective recurrence starts with the first d values and propagates every available constraint; extend the word periodically if the interval ends.

On the odd-prime wheel through 19, translate the normalized site coordinate to put the forbidden residue at zero at each wheel prime, by CRT. A wheel gap longer than the cap cannot be crossed even when wheel sites can be skipped. In each component, keep a longest-path state (current allowed site, next phase in the repeated parity word); an edge advances by a positive gap ≤cap with the prescribed parity. Start every phase and compare all components, retaining one maximizing witness per word. For depths two, three, four use respectively all primitive binary necklaces of length dividing two, those of length dividing four whose repeated length-four block has even weight, and all of them. The necklaces for depth four are 0, 1, 01, 0001, 0011, 0111. Subtract d+1 from the maximizing site count. Every winning witness for caps three and four has fewer than 19 sites, so no larger prime can cover every residue. This makes the ceilings sharp for admissibility, not necessarily attained by actual primes.

A separate direct prime census through 10,000,000 at cap four gave observed maxima **7,6,5** at depths 2,3,4. The first witnesses all run from **55,793 to 55,843**. This is a finite observation, not an upper bound beyond the census.

## Replay

```js
const P=[3,5,7,11,13,17,19],W=P.reduce((a,b)=>a*b,1),wall=new Uint8Array(W);
for(let p of P)for(let i=0;i<W;i+=p)wall[i]=1;
function wheel(cap,words){let cut=-1,L=-1,last=-1,first=-1;for(let x=0;x<W;x++)if(!wall[x]){if(first<0)first=x;if(last>=0&&x-last>cap){cut=x;break;}last=x;}if(cut<0){for(let x=W-1;x>=0;x--)if(!wall[x]){L=x;break;}if(first+W-L>cap)cut=first;}if(cut<0)throw Error("no barrier");
const hist=new Map();let A=[],prev=-Infinity;
function take(){if(!A.length)return;const a=A.map(x=>x-A[0]),key=a.join();if(!hist.has(key))hist.set(key,a);}
for(let t=0;t<W;t++){const x=cut+t;if(!wall[x%W]){if(x-prev>cap){take();A=[];}A.push(x);prev=x;}}take();
return words.map(s=>{let best=[];for(let a of hist.values()){
const k=s.length, dp=a.map(()=>new Uint16Array(k)), from=a.map(()=>new Int16Array(k).fill(-1));
for(let i=0;i<a.length;i++)for(let h=0;h<k;h++){dp[i][h]=1;const p=(h+k-1)%k;for(let j=i-1;j>=0&&a[i]-a[j]<=cap;j--)if((a[i]-a[j])%2===Number(s[p])&&dp[j][p]+1>dp[i][h]){dp[i][h]=dp[j][p]+1;from[i][h]=j;}if(dp[i][h]>best.length){best=[];for(let j=i,z=h;j>=0;[j,z]=[from[j][z],(z+k-1)%k])best.push(a[j]);best.reverse();best=best.map(x=>x-best[0]);}}
}return [s,best.length,best];});}
const words=["0","1","01","0001","0011","0111"];
const D=[[0,1,2],[0,1,2,4],[0,1,2,3,4,5]];
for (let c of [3,4]) {const R=wheel(c,words), B=D.map((I,k)=>Math.max(...I.map(i=>R[i][1]))-k-3);
  if(B.join()!==(c===3?"5,4,6":"10,9,9"))throw Error("upper bound");
  for(const I of D){const [s,n,a]=I.map(i=>R[i]).sort((a,b)=>b[1]-a[1])[0];
    if(n>19||P.some(p=>new Set(a.map(x=>x%p)).size===p))throw Error("witness");}
  console.log(c,B,R);
}
function actual(N){
const S=new Uint8Array(N+1);for(let p=2;p*p<=N;p++)if(!S[p])for(let j=p*p;j<=N;j+=p)S[j]=1;
let prev=0,A=[],B=Array.from({length:3},()=>[null,null,null]);
function take(){if(A.length<2)return;let t=A.slice(1).map((x,i)=>(x-A[i])/2),d=t;
for(let k=1;k<=4;k++){d=d.slice(1).map((x,i)=>Math.abs(x-d[i]));if(k<2)continue;for(let i=0,j=0;i<d.length;i++){j=d[i]%2?0:j+1;const b=B[k-2][0];if(j>(b?.[0]??0))B[k-2][0]=[j,A[i-j+1],A[i+k+1]];}}
}
for(let p=23;p<=N;p+=2)if(!S[p]){if(p-prev>8){take();A=[];}A.push(p);prev=p;}take();return B.map(a=>a[0]);}
if(JSON.stringify(actual(10000000))!==JSON.stringify([[7,55793,55843],[6,55793,55843],[5,55793,55843]]))throw Error("prime census");
```
