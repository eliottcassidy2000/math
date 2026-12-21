# The right-edge aperture certificate extends through 2,097,152 prime appends

The [last-overload criterion](https://github.com/eliottcassidy2000/math/blob/2bde3009d022b9a6c77089067b7e29c33a89973f/research/fermat-gilbreath-last-overload-exact-right-interval.md) and the [one-million sharp replay](https://github.com/eliottcassidy2000/math/blob/9828de10f4cba8509585559588dd4059efb6f739/research/cauchy-gilbreath-million-right-edges-sharp-146-and-151.md) extend to **2,097,152 actual consecutive gaps beginning at 3**. The first common binary row is now **161**, and the shortest fixed mass window for this certificate is **170**, as opposed to 146 and 151 on the first million. No edge overloads, and every smaller hypothetical final half-gap is safe with its actual prior prefix held fixed. This is an actual finite prime replay, not an infinite moving-depth or parity-run estimate.

## Three different budgets

At a right edge d, let S_w be the sum of its first w entries, and P_i the sum strictly before its depth i. The right-end quantity T=max_{d_i>1}(P_i+2d_i) is the largest overload demand, or zero if absent. For an actual next half-gap g, the precise prefix width needed for this mass certificate is the least w with 1+S_w≥max(T,g). Reading the nonbinary head to obtain T and certifying the binary row are separate steps; w is not the total number of reads. Once row 161 is binary, all deeper drivers are binary too, so computing a finite window beyond that row cannot miss a nonbinary overload.

- **Cooling depth 161 is sharp.** At the edge ending at prime 17,051,981, the value at depth 160 is 2. Every entry of row 161 is at most one.
- **Overload width 170 is sharp.** At the edge ending at prime 20,831,761 the demand is T=878, attained at depth 151. The first 169 entries give 1+S=877; the 170th brings it to 878. The next actual half-gap there is only 21.
- **Paying the next gap alone** needs at most 160 entries, first attained at the edge ending at prime 20,831,323, with next half-gap 105. The longest demand does not come from the next gap itself.

Shortest mass-window percentiles (rounded up to an observed integer width):
```
prefix size    median   90%  99%  99.9% 99.99%  maximum
1,048,576      17      38      72      105      130      151
2,097,152      18      40      75      109      138      170
```
The sharp widths at dyadic prefix sizes 16,384 through 2,097,152 are 65,96,96,111,120,137,151,170. Thus the moving maximum is not represented by a typical edge. The [binary-tail mass criterion](https://github.com/eliottcassidy2000/math/blob/3c8255f4727a0aa0f481f4476e3cc446d8ffb115/research/lagrange-gilbreath-right-edge-binary-tail-renewal-mass.md) is one way to turn that demand into a parity question; the [fixed-wheel collapse](https://github.com/eliottcassidy2000/math/blob/e9e7e4ed001953a0630f82a52d372139c9cbe3c1/research/hardy-gilbreath-wheel-admissible-dyadic-mass-collapse.md) shows why a wheel alone cannot guarantee payment throughout a long run. The [two-parity sharp edge](https://github.com/eliottcassidy2000/math/blob/483bdbc8e21d151a5b317fe750e2117a0c7a7c19/research/cauchy-gilbreath-sharp-edge-two-parities-optimal-fault-budget.md) is a local physical-read result at the older first-million extremum.

## Exact replay

The sieve includes all consecutive primes from 3 through the last required append. The recurrence stores the first 170 entries of the literal right edges; no parity or probabilistic proxy is used. The first append has half-gap one and no old drivers. Every subsequent append is tested from the immediately preceding edge, so the verified leading 1 persists inductively. The last edge is checked for overload but its unused following gap is set to zero.

```js
const replay=(Q=>{
const N=Math.ceil(2*(Q+10)*Math.log(Q+10)),s=new Uint8Array(N+1),p=[];
for(let i=2;i*i<=N;i++)if(!s[i])for(let j=i*i;j<=N;j+=i)s[j]=1;
for(let i=3;i<=N&&p.length<=Q;i+=2)if(!s[i])p.push(i);
let e=new Int32Array(170), ps=new Int32Array(171),mxH=0,maxW=0,maxA=0,maxO=0,tw,th,ta,to,hist=new Uint32Array(171),cens=[],bad=0;
for(let j=0;j<Q;j++){
 let x=(p[j+1]-p[j])/2,y=x,peak=0,at=-1,w=Math.min(j+1,170),h=0;
 for(let k=0;k<w;k++){const u=e[k];e[k]=y;
  if(y>1){h=k+1;const v=ps[k]+2*y;if(v>peak){peak=v;at=k;}}
  ps[k+1]=ps[k]+y;y=Math.abs(y-u);
 }
 if(h>mxH){mxH=h;th=[j+1,p[j+1],h,e[h-1]];}
 const next=j+1<Q?(p[j+2]-p[j+1])/2:0;
 if(Math.max(peak,next)>ps[w]+1){bad++;continue;}
 const len=t=>{let a=0,b=w;while(a<b){const c=(a+b)>>1;if(ps[c]+1>=t)b=c;else a=c+1;}return a;};
 const wo=len(peak),wa=len(next),z=Math.max(wo,wa);
 hist[z]++;
 if(z>maxW){maxW=z;tw=[j+1,p[j+1],z,wo,wa,peak,next,at,h,ps[z-1]+1,ps[z]+1];}
 if(wo>maxO){maxO=wo;to=[j+1,p[j+1],wo,peak,at];}
 if(wa>maxA){maxA=wa;ta=[j+1,p[j+1],wa,next];}
 if((j+1&(j))===0)cens.push([j+1,mxH,maxW,maxA,maxO]);
}
return {Q,mxH,th,maxW,tw,maxA,ta,maxO,to,cens,bad,hist:[...hist]};
});
const r=replay(2097152);
if(r.bad||r.mxH!==161||r.maxW!==170||r.maxA!==160||String(r.tw)!=="1319955,20831761,170,170,2,878,21,151,152,877,878")throw Error("certificate");
console.log(r);
```
