# A short-return bound inside the first Collatz band

Let m≥7 be the least odd site of a primitive positive cycle of the accelerated odd Collatz map, and k its number of odd sites. Fewer than **log₂(4/3)·k** of them lie in the inner band [m,(4m−1)/3). This deterministic statement does not need the period computation. Combined with [the suffix-halving gap budget](https://github.com/eliottcassidy2000/math/blob/430495ad8ca436658b8875565a913f5556ce807f/research/hardy-collatz-dyadic-gap-suffix-halving-budget.md) and [the one-halving image-height charge](https://github.com/eliottcassidy2000/math/blob/bd3b06bb66208cf6af286370466c8a84ca315a65/research/littlewood-collatz-suffix-and-image-height-combined-447.md), it gives at least **44,990,833,510,047** odd sites at or above twice the minimum on Banthia's stated period inputs. This is not an exclusion of a period by itself.

## The inner-band return price

Mark each visit to the inner band and look at the next marked visit along the cycle. There is no return in one step: a halving exponent a≥2 would send the site below m, while a=1 goes above the inner band.

- A return in two odd steps has three total halvings, hence word (1,2), and its multiplicative factor is strictly greater than 9/8. Indeed for at most two halves the homogeneous part is already ≥9m/4; for four or more halves the homogeneous part is <3m/4 and the additive correction is at most 5/4.
- A three-step return has exactly five total halvings. Four or fewer give homogeneous part ≥27m/16; six or more give homogeneous part <9m/16 plus an additive correction at most 19/8. Its factor is therefore strictly greater than 27/32.
- Any longer return has factor greater than 3/4 since both endpoints are in the same inner band.

Let A=log(9/8), B=log(32/27), r be the number of marked returns, and u the number taking two steps. The return lengths sum to k, so u≥r−(k−2r). A two-step return contributes strictly more than A to the log of the factor; any other return of length ℓ contributes more than −B(ℓ−2). For ℓ≥4 this follows from 2B>log(4/3). The log factors sum to zero, so 0>A u−B(k−2r)≥A r−(A+B)(k−2r). Rearranging gives r/k < (A+B)/(3A+2B)=log(4/3)/log 2. This return-word argument is an independent use of the archive's [cycle excursion clocks](https://github.com/eliottcassidy2000/math/commit/5203e9bb98bdf3dead96ba22bd6c200ef16e1ff2), not an assumption about independent parity bits.

## Put both marks in the same reciprocal budget

Write s for the number of sites ≥2m. For the period inputs in question, m≥188 and h/k<1.585. As in the image-height note, at least 2k−h>0.415k sites are >3m/2 (they are distinct images of one-halving steps). The inner-band mark accounts for fewer than 0.416k sites. Outside it, the reciprocal weight in units of 1/m is at most 0.751; at the image-height mark it is at most 2/3, and at the outside mark it is at most 1/2. The last mark is a subset of the image-height region, so count only its additional saving:
`m Σ 1/x ≤ 0.751k + 0.249r + (2/3−0.751)(2k−h) − s/6 < 0.82k−s/6.`
Thus for a lower rational bound D/S on h log 2−k log 3, the suffix width W must satisfy `900DW < (246k−50s)S`.

For binary search note that W(s+1)≤(1−1/n)W(s) when n=k−s−1>0. Remove one gap from a largest chain in an optimal partition (its marginal cost is at least W/n by convexity), then allow the new, weakly greater chain budget. Meanwhile 246k−50s loses a fraction smaller than 1/n. Thus the normalized W decreases. The exact check through all 447 periods gives the minimum above. Beyond the list the [Rhin tail argument](https://github.com/eliottcassidy2000/math/blob/430495ad8ca436658b8875565a913f5556ce807f/research/hardy-collatz-dyadic-gap-suffix-halving-budget.md) still works with the new numerical bound (replace its tested cap by 44,990,833,510,046 and keep 520 and 7.6·10^16).

### Independent local return-word check

```javascript
function T(n){let x=3*n+1,a=0;while(x%2===0){x/=2;a++}return [x,a]}
let tw=0,th=0,words={}
for(let m=7;m<2000;m+=2)for(let x=m;3*x<4*m-1;x+=2){
 let y=x,w=[];
 for(let j=1;j<=3;j++){
   const [z,a]=T(y);y=z;w.push(a)
   if(y<m)break
   if(3*y<4*m-1){
    if(j===1)throw Error([m,x,y])
    if(j===2){tw++;if(w.join()!=='1,2')throw Error(w)}
    if(j===3){th++;if(!['1,1,3','1,2,2'].includes(w.join()))throw Error(w)}
    words[w.join()]=(words[w.join()]??0)+1;break
   }
 }
}
const alpha=Math.log(9/8),beta=Math.log(32/27)
return {tw,th,words,maximum:1/(2+alpha/(alpha+beta))}
```

### Exact 447-period replay

```javascript
const S=10n**65n;
function logI(d){let x=0n;for(let j=0n;j<70n;j++)x+=2n*S/((2n*j+1n)*d**(2n*j+1n));const den=141n*d**139n*(d*d-1n);return [x,x+70n+(2n*S+den-1n)/den]}
const [lo2,hi2]=logI(3n),[lo3,hi3]=logI(2n)
const p=766512153894657n,q=483615324366283n,P=6815479227973696n,Q=4300088629776831n,N=P+Q,M=p+q,cap=200000000000000000n
const F=[0n]
for(let l=1;l<=201;l++){const r=3n**BigInt(l-1),f=1n<<BigInt(r.toString(2).length-1);F.push(3n*F.at(-1)+2n*f)}
let best=null,count=0,first=[]
for(let u=1n;N*u<=cap;u++)for(let v=0n;N*u+M*v<=cap;v++){
 const k=Q*u+q*v,h=P*u+p*v,z=N*u+M*v;
 const D=h*lo2-k*hi3,Dhi=h*hi2-k*lo3;
 if(D<=0n){if(Dhi>=0n)throw Error('log sign');continue}
 if(3n*D*F[200]<=k*S)throw Error('cost cutoff')
 const can=s=>{
  const n=k-s-1n;if(n<=0n)return true;
  const cut=3n*s+1n,b=cut<n?cut:n,a=n/b,r=n%b;
  if(a>=200n)return false;
  const w=(b-r)*F[Number(a)]+r*F[Number(a+1n)];
  return 900n*D*w<(246n*k-50n*s)*S;
 };
 let l=0n,r=k-1n;while(l<r){const m=(l+r)>>1n;if(can(m))r=m;else l=m+1n}
 if(best===null||l<best[1])best=[z,l];
 if(z<2n*N)first.push([z,l]);count++;
}
if(count!==447)throw Error(count);
return JSON.parse(JSON.stringify({count,best,first},(_,v)=>typeof v==='bigint'?v.toString():v));
```
