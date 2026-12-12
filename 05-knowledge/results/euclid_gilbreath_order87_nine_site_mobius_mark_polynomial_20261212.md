# Vulnerable-mark enumerator in the nine-site order-87 template

[Euler's width-family argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797077717386269) identifies the **projected** vulnerable singleton supports of the degraded segment with independent sets on the 2m-cycle with its antipodal matching (the Möbius ladder). This counts those supports, not all literal banks: different choices in the other segments can realize the same support. It is also not a lower bound outside the stipulated template.

With z recording the number of marked sites, the exact polynomial is

    I_m(z) = lambda_+(z)^m + lambda_-(z)^m - (-z)^m,
    lambda_±(z) = (1+z ± sqrt(z^2+6z+1))/2.

For odd m there are two maximum supports, both of size m. For even m there are exactly 2m maximum supports of size m-1. For instance the physical m=2 template has four projected maximizers; m=3 has two, and m=4 has eight. For m>=3, the coefficient at m-2 is 2m(m-2). The total number of supports is (1+sqrt(2))^m+(1-sqrt(2))^m-(-1)^m.

## Twisted transfer and largest supports

Group antipodal sites into m columns; each column state is 0,A,B. Successive columns cannot carry the same nonzero state, and the wrap exchanges A and B. With weight z on a nonzero target, the transition matrix in that order is

    [1 z z;
     1 0 z;
     1 z 0].

The weighted count is the trace of its m-th power times the A/B swap. On the symmetric plane the matrix is [1 2z;1 z], with characteristic polynomial lambda^2-(1+z)lambda-z. The antisymmetric line contributes (-z)^m with a minus sign from the wrap. This also gives a polynomial-only recurrence: s_0=2, s_1=1+z, s_m=(1+z)s_(m-1)+z s_(m-2), and I_m=s_m-(-z)^m.

A maximum near the cycle bound has an elementary interpretation. Odd m permits both alternating sets. Even m cannot have an alternating maximum of m sites because each alternating set contains antipodes. At m-1 sites, the total gap excess over all gaps of length two is two. A single length-four gap keeps all marks on one parity and is impossible for even m>=4, since at most m/2 sites on that parity can be chosen. So there are two length-three gaps. They delimit two alternating runs of opposite parity, each at most m/2 sites to avoid antipodes. Their lengths must be m/2 and m/2-1, which determines the support from the first marked site of the longer run. At m=2 any single site works. The coefficient at m-2 follows from lambda_+=z+2-2/z+O(z^-2) at infinity.

## Typical size within this projected family

For uniform supports, the log moment generating function is m[log lambda_+(exp t)-log lambda_+(1)] plus an analytic error exponentially small near t=0. Thus the mark count centered at m/2 and divided by sqrt(m) tends to a normal of variance sqrt(2)/8. Direct differentiation gives first log derivative 1/2 and second sqrt(2)/8. This is the uniform support law, not the distribution obtained by drawing literal banks uniformly.

## Replay

Literal independent-set enumeration and recurrence comparison through m=13:

```js
const add=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]||0)+(b[i]||0));
const z=a=>[0,...a];
function formula(m){
 let a=[2],b=[1,1];
 for(let i=2;i<=m;i++)[a,b]=[b,add(add(b,z(b)),z(a))];
 b[m]-=(-1)**m;
 while(!b.at(-1))b.pop();
 return b;
}
function literal(m) {
 let p=[1];
 function go(j,mask,k){
   if(j===2*m){if(k)p[k]=(p[k]||0)+1;return;}
   go(j+1,mask,k);
   if(j&&mask>>(j-1)&1)return;
   if(j===2*m-1&&(mask&1))return;
   if(j>=m&&(mask>>(j-m)&1))return;
   go(j+1,mask|(1<<j),k+1);
 }
 go(0,0,0);return p;
}
for(let m=2;m<=13;m++){
 const a=formula(m),b=literal(m);
 if(a.join()!==b.join())throw Error([m,a,b]);
 if(a.length-1!==m-(m%2===0)||a.at(-1)!==(m%2?2:2*m))throw Error([m,a]);
}
console.log([2,3,4,5,6,7,8].map(m=>[m,formula(m)]));
```
