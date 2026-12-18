# Strict width-seven three-moment collision: sharp admissible span 150

Use half-gap units so that the candidate prime offsets are twice the displayed offsets. Call a board admissible if these offsets miss at least one residue modulo every prime. The exact minimum span for two admissible boards with the same pins, strict tape, and first three moments but different apices is **150**; two unordered pairs attain it. One is
```
0,1,25,36,124,142,145,150    apex 3
0,1,22,40,121,144,145,150    apex 1
```
Common free moments are (327,37461,4832193). The signs of right minus left in successive rows are `+-+--+ / -+--- / +-+- / +-- / +- / -`. Both boards omit a residue at 3, 5, 7, and no other odd prime can be covered by only eight sites. They have even more agreement: **the full residue histograms coincide at 3, 5, and 7 separately**, although they differ modulo 15. Thus 150 is also sharp with equal separate histograms on this three-prime bank. The example is not a pair of actual consecutive-prime windows.

The [unfiltered minimum is 113](https://github.com/eliottcassidy2000/math/blob/ac48f5a1673bf377119dad68f77864ae0412e001/research/gilbreath-width-seven-strict-moment-collision-minimum-span-113.md); a [previous admissible span was 337](https://github.com/eliottcassidy2000/math/blob/cc90bae63cbb43bc5541a7740f21b88a4a741030/research/gilbreath-width-seven-strict-minimum-span-113.md). For completeness the same centered-quartet and border search is replayed here, rejecting a candidate precisely when either board covers all residues at 3, 5, or 7. The search goes through 150, and a witness attains the upper bound; all lower spans are thereby excluded.

```js
console.log(((cap)=>{
function extend(a,b,u,v,left){let x=[u],y=[v];for(let i=0;i<a.length;i++){let z=u-a[i],w=v-b[i];if(!z||!w||(z>0)!=(w>0))return null;u=Math.abs(z);v=Math.abs(w);x.push(u);y.push(v)}return [x,y]}
function pack(q){let g=q.slice(1).map((v,i)=>v-q[i]),t="",L=[g[0]],R=[g.at(-1)];while(g.length>1){g=g.slice(1).map((v,i)=>{let z=v-g[i];t+=z>0?"+":z<0?"-":"0";return Math.abs(z)});L.push(g[0]);R.push(g.at(-1))}return [t,L,R]}
let bank=new Map,pairs=0,best=cap+1,n=0,ex;
for(let d=3;d<=Math.min(cap,best)-4;d++)for(let c=2;c<d;c++)for(let b=1;b<c;b++){
 if(d===b+c)continue;
 const s=b+c+d,X=[-s,4*b-s,4*c-s,4*d-s],q=X.reduce((a,b)=>a+b*b,0),r=X.reduce((a,b)=>a+b*b*b,0),k=[s%4,q,r].join(",");
 const T=[0,b,c,d];let pool=bank.get(k);
 if(!pool){bank.set(k,[[T,s]]);continue}
 for(let [U,us] of pool){let ash=Math.max(0,(s-us)/4),bsh=Math.max(0,(us-s)/4),V=U.map(x=>x+ash),W=T.map(x=>x+bsh),width=Math.max(V[3],W[3]);if(width+4>best)continue;
 let [h,l1,r1]=pack(V),[j,l2,r2]=pack(W);if(h!==j||h.includes("0"))continue;
 pairs++;
 for(let g=1;g+width+3<=best;g++){
 const e=extend(l1,l2,g+V[0],g+W[0]);if(!e)continue;
 for(let f=1;f+g+width+2<=best;f++){
 const z=extend(e[0],e[1],f,f);if(!z)continue;
 const R1=[...r1,e[0].at(-1),z[0].at(-1)],R2=[...r2,e[1].at(-1),z[1].at(-1)];
 for(let k0=width+1;f+g+k0+1<=best;k0++){
 const E=extend(R1,R2,k0-V[3],k0-W[3]);if(!E)continue;
 for(let h0=1;f+g+k0+h0<=best;h0++){
 const Z=extend(E[0],E[1],h0,h0);if(!Z||Z[0].at(-1)===Z[1].at(-1))continue;
 const D=f+g+k0+h0;const a=[0,f,...V.map(x=>x+f+g),f+g+k0,D],b=[0,f,...W.map(x=>x+f+g),f+g+k0,D];if([3,5,7].some(p=>[a,b].some(c=>new Set(c.map(x=>x%p)).size===p)))continue;if(D<best){best=D;n=0;ex=[[0,f,...V.map(x=>x+f+g),f+g+k0,D],[0,f,...W.map(x=>x+f+g),f+g+k0,D],Z.map(x=>x.at(-1))]}
 n++;
 }
 }
 }
 }
 }
 pool.push([T,s]);
}
return {best,n,ex,pairs};
})(150))
```
