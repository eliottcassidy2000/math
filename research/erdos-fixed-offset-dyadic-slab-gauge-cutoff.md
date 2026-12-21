# Every fixed offset above powers of two eventually has only coordinate gauges

This combines [Hardy's Pascal degree ceiling](https://github.com/eliottcassidy2000/math/blob/b3d11d2e464e0a9b596eacc366f26a9018e15f91/research/hardy-odd-hypersimplex-boolean-gauge-pascal-ceiling.md), [Shannon's normalized-face bound](https://github.com/eliottcassidy2000/math/blob/a20d1a364178533b22f3386fd99b1621bd5a346b/research/shannon-normalized-face-prime-power-divisor-gauge-obstruction.md), and [the parity-kernel spectrum and linear rigidity](https://github.com/eliottcassidy2000/math/blob/3eb1770048a2d7a1d53e84016d922e8575a/research/shannon-odd-hypersimplex-gauge-coordinate-eigenspace-rigidity.md).

Fix a positive odd s. For half-weight m=2^a+s with 2^a>s, let L_s be the odd part of lcm(1,2,...,4s+2). If m does not divide L_s, the intersection-parity kernel has exactly its coordinate gauges. In particular this holds uniformly for all m>L_s on that offset rail. This is a finite obstruction list, not a claim of noncoordinate gauges at the survivors.

Indeed, the spectrum separates the odd Johnson layers and Hardy's first odd containing-fiber occurs at i=2s+1, so every Boolean eigenvector belongs to a layer of degree j≤2s+1. If m fails to divide L_s, some prime power exactly dividing m exceeds 4s+2. Shannon's normalized-face test then excludes every 3≤j≤2s+1. Layer 1 is exactly the coordinate family.

For s=3, L_3=45045. Only m=7,11,35 survive the divisibility test. At 7 and 35 the factor 7 excludes j=3, leaving only 5 or 7; at 11 the factor 11 excludes both 3 and 5, leaving only 7. Thus along the entire rail 2^a+3 there is **never** a cubic gauge. Likewise on 2^a+5 the only possible exceptions to coordinate rigidity are 13,21,133; their remaining degree lists after the divisor bound are {7,9,11}, {5,7,9,11}, {11}, respectively.

Replay for any fixed offset, using only arithmetic on the finite bound:
```js
function possible(s) {
 const b=4*s+2, powers=[];
 for(let p=3;p<=b;p+=2){
  let prime=true; for(let j=2;j*j<=p;j++) if(p%j===0) prime=false;
  if(!prime) continue;
  let q=p; while(q*p<=b)q*=p; powers.push([p,q]);
 }
 const L=powers.reduce((z,[p,q])=>z*BigInt(q),1n), out=[];
 for(let u=2n;u+BigInt(s)<=L;u*=2n){
  if(u<=s)continue;
  const m=u+BigInt(s);
  if(L%m!==0n)continue;
  let h=1;
  for(const [p] of powers){
   let q=1; while(m%BigInt(q*p)===0n)q*=p; h=Math.max(h,q);
  }
  out.push([String(m),Array.from({length:s},(_,i)=>3+2*i).filter(j=>2*j>=h)]);
 }
 return out;
}
if(JSON.stringify(possible(3))!==JSON.stringify([["7",[5,7]],["11",[7]],["35",[5,7]]]))throw Error("offset 3");
if(JSON.stringify(possible(5))!==JSON.stringify([["13",[7,9,11]],["21",[5,7,9,11]],["133",[11]]]))throw Error("offset 5");
```
