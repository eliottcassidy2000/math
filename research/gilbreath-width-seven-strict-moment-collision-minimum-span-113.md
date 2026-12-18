# The least strict span for a width-seven three-moment collision is 113

Pin the first gap, last gap and total span. Record all comparison signs in the absolute-difference triangle; disallow every tie. Two integer offset lists with these same readings and the same first three power sums can have different apices. The **least span is 113**, with exactly **four unordered pairs** at equality. One is
```
0,14,52,55,78,86,101,113   apex 5
0,14,50,58,76,87,101,113   apex 1
```
The free quartets have common moments (271,19209,1417591) and comparison tape `+-+-+- / +---- / +-+- / +-+ / +- / +`. This sharpens the [strict existence proof](https://github.com/eliottcassidy2000/math/blob/a458fae534b3b2b32998e796f7b9ef69b1b34f49/research/riemann-gilbreath-width-seven-unit-apex-three-moment-collision.md) in span, not the [separate sharp separation of two](https://github.com/eliottcassidy2000/math/blob/adc6427489804e47a19f6d3db3e976a3c380de8a/research/gilbreath-width-seven-minimal-apex-separation-and-first-moment-parity.md). Without strictness the [sharp span is 63](https://github.com/eliottcassidy2000/math/blob/78f22f3875ac0b13fc267f57108dfebcfbb97962/research/hardy-gilbreath-width-seven-sharp-span-and-mod-four.md).

## Why the reduced search covers every pair
Translate each quartet to the form (0,b,c,d). Write s=b+c+d and u_i=4x_i−s. Matching raw moments after integral translation is equivalent to matching the key (s mod 4, Σu_i², Σu_i³); the first coordinate lets us align means integrally, while the centered moments certify the remaining two raw moments. After the alignment put the lesser minimum at zero. A symmetric quartet may be discarded: its three internal gaps have form (a,b,a), forcing a tie in the following difference row regardless of pins. For each non-symmetric pair, first require the sign tapes on the three internal gaps to coincide and be strict. Then grow by the two left and two right gaps. Appending or prepending a value changes only a new border: its successive values are obtained by absolute difference against the corresponding old border. Any unequal sign or tie rejects immediately. Parameters f,g,k,h in the search give the common pinned offsets 0,f,f+g+k,f+g+k+h, with the shifted quartet starting no earlier than f+g; the aggregate span is f+g+k+h. Thus the pruning only removes impossible completions. All arithmetic is exact in the replay (integer intermediates below 2^53); 113 is a checked finite bound and the witness attains it.

These are templates, not an assertion that the two patterns occur among consecutive primes. For a fixed finite wheel, dilate both by a common even multiple of the wheel and the primes ≤16; the equal moments and strict signs survive and the combined marked pattern is admissible.

## Replay
```js
console.log(((cap)=>{
function extend(a,b,u,v,left){let x=[u],y=[v];for(let i=0;i<a.length;i++){let z=u-a[i],w=v-b[i];if(!z||!w||(z>0)!=(w>0))return null;u=Math.abs(z);v=Math.abs(w);x.push(u);y.push(v)}return [x,y]}
function pack(q){let g=q.slice(1).map((v,i)=>v-q[i]),t="",L=[g[0]],R=[g.at(-1)];while(g.length>1){g=g.slice(1).map((v,i)=>{let z=v-g[i];t+=z>0?"+":z<0?"-":"0";return Math.abs(z)});L.push(g[0]);R.push(g.at(-1))}return [t,L,R]}
let bank=new Map,pairs=0,best=cap+1,n=0,ex;
for(let d=3;d<=cap-4;d++)for(let c=2;c<d;c++)for(let b=1;b<c;b++){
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
 const D=f+g+k0+h0;if(D<best){best=D;n=0;ex=[[0,f,...V.map(x=>x+f+g),f+g+k0,D],[0,f,...W.map(x=>x+f+g),f+g+k0,D],Z.map(x=>x.at(-1))]}
 n++;
 }
 }
 }
 }
 }
 pool.push([T,s]);
}
return {best,n,ex,pairs};
})(113))
```
