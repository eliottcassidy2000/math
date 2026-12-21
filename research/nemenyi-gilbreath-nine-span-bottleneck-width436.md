# 436 reads at the original nine-gap span bottleneck

At the actual prime prefix ending at **9,739,309**, the whole positive nine-gap simplex with total at most the actual nine-gap half-span can be certified from **436** old right-edge entries. No individual future gap cap, no ranked endpoint guards, and no use of the withdrawn skip-matching inequality. This improves the previously reported width 484 *at this particular prefix*. It is not a sharp lower bound or a new full-panel maximum.

Use the [endpoint-span simplex branch method](https://github.com/eliottcassidy2000/math/blob/3cab4f2bbae1d2435e204d6427bec0353951cd27/research/gilbreath-eight-gap-single-span-simplex-three-prime-wheel.md) with nine variables. Start each phase at the minimum positive gaps of that parity. Upper limits are intersected with the shared residual total in each branch. The interval fold keeps the fixed integer parity at each cell, but loses other dependencies and is only an upper bound; split until every box is safe or is a singleton with an exact value. There are 512 input phases. At width 436, the initial boxes resolve 167 immediately; the 345 others require a total of 45,995 branch visits. Every phase verifies binary exits for all nine new leading values at the truncation.

Binary exits at a cut persist through every unread binary suffix, by the [exact exit transfer](https://github.com/eliottcassidy2000/math/blob/8b0114214271e1106387a898f2ed0789f6bc6fbf/research/weil-gilbreath-empty-cut-is-universal-binary-suffix.md). The [existing nine-gap full-panel replay](https://github.com/eliottcassidy2000/math/blob/855afdf7eaea84c74c638dd573baf7a2b71cc76c/research/shannon-gilbreath-nine-gap-span-and-three-wheel.md) supplies the old binary horizon at row 146, below 436. Consequently this is a certificate for the full edge on the stated prefix. No infinite renewal is implied.

## Exact replay

```js
function phaseRun(w,l,h){let a=l.slice(),z=h.slice(),k=a.length;
 for(let b of w){let l=b,h=b;for(let j=0;j<k;j++){let x=a[j],y=z[j],q=(x^l)&1,m=Math.max(0,x-h,l-y);a[j]=m+((m^q)&1);z[j]=Math.max(y-l,h-x);l=x;h=y}}
 let max=0;for(let i=0;i<k;i++){max=Math.max(max,z[0]);for(let j=0;j<k-i-1;j++){let q=(a[j]^a[j+1])&1,m=Math.max(0,a[j]-z[j+1],a[j+1]-z[j]);z[j]=Math.max(z[j]-a[j+1],z[j+1]-a[j]);a[j]=m+((m^q)&1)}}return max}

function solve(w,S,ph,limit=1e6){let lo=Array.from({length:9},(_,j)=>ph>>j&1?1:2),hi=lo.map(x=>x+2*Math.floor((S-lo.reduce((s,x)=>s+x,0))/2)),Q=[[lo,hi]],nodes=0;
while(Q.length){let [l,h]=Q.pop();if(++nodes>limit)return {st:"limit",nodes};let sum=l.reduce((s,x)=>s+x,0);if(sum>S)continue;h=h.map((x,j)=>Math.min(x,l[j]+2*Math.floor((S-sum)/2)));if(phaseRun(w,l,h)<=1)continue;let widths=h.map((x,j)=>x-l[j]),max=Math.max(...widths),j=widths.lastIndexOf(max);if(!max)return {st:"bad",nodes,x:l};let mid=l[j]+2*Math.floor((h[j]-l[j])/4),h0=h.slice(),l1=l.slice();h0[j]=mid;l1[j]=mid+2;Q.push([l,h0],[l1,h])}
return {st:"safe",nodes}}

const p=9739309,W=436,K=9,first=p-20000,last=p+1000,s=new Uint8Array(last-first+1),P=[];
for(let j=2;j*j<=last;j++){let prime=true;for(let q=2;q*q<=j;q++)if(j%q===0){prime=false;break;}
 if(prime)for(let h=Math.max(j*j,Math.ceil(first/j)*j);h<=last;h+=j)s[h-first]=1;}
for(let n=first;n<=last;n++)if(!s[n-first])P.push(n);
const at=P.indexOf(p),S=(P[at+K]-p)/2,d=[];let a=P.slice(at-W,at+1).slice(1).map((x,i)=>(x-P[at-W+i])/2);
while(a.length){d.push(a.at(-1));a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));}
let b=0,nodes=0;
for(let ph=0;ph<(1<<K);ph++){
 const l=Array.from({length:K},(_,i)=>ph>>i&1?1:2),ss=l.reduce((a,b)=>a+b,0);
 if(ss>S)continue;
 const h=l.map(x=>x+2*((S-ss)>>1));
 if(phaseRun(d,l,h)>1){b++;const r=solve(d,S,ph,100000);nodes+=r.nodes;
  if(r.st!=="safe")throw Error(JSON.stringify({ph,...r}));}
}
if(b!==345||nodes!==45995||d.length!==436)throw Error(JSON.stringify({p,S,b,nodes}));
console.log({p,S,b,nodes});
```
