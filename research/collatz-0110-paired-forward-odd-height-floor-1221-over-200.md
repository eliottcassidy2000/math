# The two 0110 probes force an odd-height spread of at least 1221/200

This is a continuation of the [sharp thirteen-predecessor test](https://github.com/eliottcassidy2000/math/blob/86a9b63926a52bf7da25a50d1d40278428cbaf0a/research/collatz-144-1440-0110-paired-backward-sharp-height-collar.md). Its two named sites are $m=25339+24576t$ and $p=45217+49152t$, where $t\ge0$. The new certificate covers all such parameters even without imposing $t=0\bmod 8$ up front, because the first three binary levels reproduce that narrowing. This is an odd-height bound for this least-gap adjacency chart only; nothing here excludes taller cycles or cycles outside the chart.

## Stronger forward exit screen: the same chart needs height at least 6.105

The reverse collar is sharp for that inverse test, not for the entire chart. Re-run the two forward traces from [the paired descent certificate](https://github.com/eliottcassidy2000/math/blob/745c2eb2edf52b8416e6ec30f5d2673749813bfc/research/collatz-0110-fifth-split-double-descent-to-depth-30.md) and reject each cylinder if either trace drops below $m$ **or** exceeds a trial cap at an **odd** site. Never reject an even site for being high: that would prove a different bound. On affine data $x+a s$ versus $m+b s$, a guaranteed high exit at a known odd site means $200x\ge1221m$ and $200a\ge1221b$. These two componentwise comparisons suffice for all $s\ge0$; they are not assumed necessary. At depth 11 **no cylinders survive**. Thus any cycle in the named chart must have an odd site at least $1221m/200=6.105m$. The earlier binary-plus-ternary density is computed using forward *descent only*, not with this stronger forward ceiling check.

```js
function run(D,A=8388608n,C=1594323n){
function F(x,a,m,b){
while(!(a&1n)){
 if(x<m&&a<=b||(x&1n)&&x*C>=A*m&&a*C>=A*b)return null;
 if(x&1n){x=(3n*x+1n)/2n;a=3n*a/2n;}else{x/=2n;a/=2n}
}
if(x<m&&a<=b)return null;
return [x,a];}
let L=[[25339n,24576n,25339n,24576n,45217n,49152n,0n]],out=[];
for(let d=0;d<=D;d++){
 const H=[];let cnt=0;
 for(const [m,b,x,a,y,c,t] of L){
   const P=F(x,a,m,b),Q=F(y,c,m,b);if(!P||!Q)continue;
   cnt++;if(d<D)for(const e of [0n,1n])H.push([m+b*e,b*2n,P[0]+e*P[1],2n*P[1],Q[0]+e*Q[1],2n*Q[1],t+(e<<BigInt(d))]);
 }
 out.push([d,cnt]);L=H;if(!cnt||L.length>1000000)break;
}
return out;}
const z=run(11,1221n,200n);
if(String(z.map(([,v])=>v))!=="1,2,2,1,1,1,2,2,1,1,1,0")throw Error(z);
```
