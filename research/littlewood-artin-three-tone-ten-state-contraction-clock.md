# A certified ten-state exact clock at the three-tone boundary

For the named spectrum {0,δ,2δ}, there is an exact positive correlated clock with **ten states** and normalized phase window below **7.988830160**. Compare the [0.00002-radian continuous bracket](https://github.com/eliottcassidy2000/math/blob/35bc15300d1c44a2100b54ecd13dd234bc3730cb/research/cauchy-three-tone-clock-twenty-microradian-bracket.md), whose exact upper clock has 25 states. This is an off-grid construction; it is not a proof of the exact optimal horizon.

Choose each orbit with the indicated probability and uniformly permute its three entries:
```
(0,a,T−a)       u
(b,b,T−2b)      v
(T/3,T/3,T/3)  1−u−v.
```
The first two entries are the two observation times in phase units; the third is slack. The orbit sizes are 6,3,1. Put F(x,y,z) equal to the unnormalized five real moment sums: cosines and sines at harmonics one and two across the three ports, and cosines of the three pairwise differences. The moment map M(T,a,b,u,v) is the weighted sum of the three F columns. By the symmetry argument in the bracket paper, M=0 is equivalent to exact vanishing of all eighteen off-diagonal multipliers (not just the rays).

## Exact contraction certificate

Use center (7.988830158726786,3.380846624052047,1.300763749756514,0.496293063050804,0.360849794092053) and the sup-norm box of radius 10^(-9). Consider the iteration x↦x−R M(x) for the rational matrix R in the replay (scale 10^6). Its row-sum norm is below 5. Replay checks the residual below 10^(-12) and the deviation of R times the centered finite-difference Jacobian from the identity below 10^(-4), up to fixed-point errors negligible for the following estimates.

On the radius 10^(-5) box, every individual second partial of M is bounded by 200: each of its three terms is an affine weight times a sum of three cosines or sines of linear forms with slopes at most four. Direct differentiation gives the bound including weight derivatives. Thus each centered difference of step 10^(-6) differs from the derivative at the center by at most 100·10^(-6); over the radius 10^(-9) the row-sum change of the true Jacobian is at most 25·200·10^(-9). After multiplying by R the resulting contraction factor is below 0.01, leaving room for the certified arithmetic errors. The iteration maps the box strictly inside itself and has a unique fixed point there. Its zero is exact since R is invertible (R times the central-difference matrix is within 10^(-4) of identity). All orbit weights are positive throughout the box, and T<7.988830160.

```js
const Q=10n**30n, h=Q/1000000n;
const X=[7988830158726786n,3380846624052047n,1300763749756514n,496293063050804n,360849794092053n].map(x=>x*(Q/10n**15n));
const R=[[499996,-1434570,-654517,-615640,977995],[24761,-849280,-555480,41046,766508],[-79799,-560850,-405656,-263562,205535],[-259,-226710,134012,5760,-133688],[145176,151514,-157512,27613,52056]].map(row=>row.map(BigInt));
const abs=x=>x<0n?-x:x;
function cs(x){
 if(abs(x)>17n*Q)throw Error('arg');
 let c=0n,s=0n,t=Q;
 for(let i=0;i<=140;i++){
  if(i%4===0)c+=t;if(i%4===1)s+=t;
  if(i%4===2)c-=t;if(i%4===3)s-=t;
  t=t*x/(BigInt(i+1)*Q);
 }
 return [c,s];
}
function F(x,y,z){
 const w=[x,y,z],f=[0n,0n,0n,0n,0n];
 for(const a of w){const [c,s]=cs(a),[d,t]=cs(2n*a);f[0]+=c;f[1]+=s;f[2]+=d;f[3]+=t;}
 for(let i=0;i<3;i++)f[4]+=cs(w[i]-w[(i+1)%3])[0];return f;
}
function M([T,a,b,u,v]){
 const A=F(0n,a,T-a),B=F(b,b,T-2n*b),C=F(T/3n,T/3n,T/3n);
 return A.map((t,i)=>(u*t+v*B[i]+(Q-u-v)*C[i])/Q);
}
const C=M(X);
const J=X.map((_,j)=>{
 const a=X.slice(),b=X.slice();a[j]+=h;b[j]-=h;
 const F=M(a),G=M(b);return F.map((f,i)=>(f-G[i])*Q/(2n*h));
});
for(let i=0;i<5;i++){
 const mult=c=>R[i].reduce((s,v,k)=>s+v*c[k],0n);
 if(abs(mult(C))*10n**12n>=Q*1000000n)throw Error('residual');
 let d=J.reduce((v,c,j)=>v+abs((i===j?Q*1000000n:0n)-mult(c)),0n);
 if(d*10000n>=Q*1000000n)throw Error('inverse');
}
```

In the replay, all angles have magnitude below 17. The degree-140 Taylor remainder for exp(i x) is below 10^(-60). Fixed-point rounding at each recurrence costs at most 10^(-30), and the total amplification of any one such error is at most exp(17) by the factorial denominator bound. With input rounding this bounds each moment error by 10^(-18); even after taking finite differences this is far below the slack in the 0.01 contraction check.

The geometry suggests a candidate for the exact endpoint: one boundary orbit, one repeated-coordinate interior orbit, and the center. Establishing a global separating polynomial that vanishes precisely there is a separate lower-bound problem.
