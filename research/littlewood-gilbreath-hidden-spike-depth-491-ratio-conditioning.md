# A depth-491 hidden-spike witness has a very narrow amplitude-ratio chamber

[Neményi's sharp cap-twelve two-spike depth](https://github.com/eliottcassidy2000/math/blob/89c18d63a5fa3617ca3f1d18a18a0169065385ca/research/nemenyi-gilbreath-cap-twelve-two-hidden-spikes-sharp-491.md) uses offsets 164,327 and weights (13,46). The homogeneous apex divided by the right amplitude is a continuous, piecewise-affine function F(x) of the left/right ratio. At x=13/46 it equals 1/23. We computed both adjacent affine pieces exactly:

| Direction from 13/46 | Distance to the nearest sign-wall of the full cone | Derivative of F |
|---|---:|---:|
| Left | 1/48,543,648,845,930,574 | 1,333,593,976,706,530 |
| Right | 1/6,615,951,745,362,590 | −137,300,858,569,146 |

Thus the ratio is a strict local maximum, not a broad flat witness. Even over the single left chamber, a change of approximately 2.06e−17 changes the normalized apex by approximately 0.02747. The endpoints delimit strict-interior sign choices for the entire cone, not necessarily the next kink of F itself. A plateau or an exact reset for the actual prime tape is not claimed.

## Exact one-sided continuation

Every homogeneous input is affine in x. At a specified rational p/q, choose the sign of a comparison by its integer value a p+b q. On equality choose its derivative sign in the direction under study. Each selected inequality a x+b≥0 cuts a half-line. Intersect all of them to get the precise common interval where that stencil is valid; propagate the selected affine forms to obtain the apex. This is the two-source version of retaining the signed phase rather than just an output hull.

The endpoints here are rational Farey neighbors of 13/46 (the cross products differ by exactly one). Exact integer evaluation at the left neighbor `298236027881426/1055296714041969` gives scaled height 16891292421248; at the right neighbor `40646206375101/143825037942665` it gives 3268461246004. These large numerator values are divided by their respective denominators to obtain F. The dyadic-bit cancellation of either isolated source says nothing about this conditioning of their joint response.

```js
function chamber(p,q,side=1){
const d=491,i=164,j=327,A=Array(d+1).fill(0n),B=A.slice();A[i]=1n;B[j]=1n;
let [l,m,r,s]=[0n,1n,1n,1n], bound=[0,0];
for(let n=d;n;n--)for(let k=0;k<n;k++){
let a=A[k+1]-A[k],b=B[k+1]-B[k];const v=a*p+b*q;
if(v<0n||(v===0n&&BigInt(side)*a<0n)){a=-a;b=-b;}
if(a<0n&&b*s< -a*r){r=b;s=-a;bound=[d-n+1,k];}
if(a>0n&&-b*m>a*l){l=-b;m=a;}
A[k]=a;B[k]=b;}
return {p,q,l,m,r,s,a:A[0],b:B[0],z:A[0]*p+B[0]*q,bound};
}

const L=chamber(13n,46n,-1),R=chamber(13n,46n,1);
if(L.a!==1333593976706530n||R.a!==-137300858569146n||L.z!==2n||R.z!==2n||
 L.l!==298236027881426n||L.m!==1055296714041969n||
 R.r!==40646206375101n||R.s!==143825037942665n||
 13n*L.m-46n*L.l!==1n||46n*R.r-13n*R.s!==1n)throw Error("chambers");
for(const [p,q,want] of [[L.l,L.m,16891292421248n],[R.r,R.s,3268461246004n]]){
 let W=Array(492).fill(0n);W[164]=p;W[327]=q;
 while(W.length>1)W=W.slice(1).map((b,i)=>b>=W[i]?b-W[i]:W[i]-b);
 if(W[0]!==want)throw Error("endpoint");
}
```
