# Asymmetric mirror: four-coordinate arithmetic tensor and exact endpoint exclusion

Combines the [mirror height recurrence](https://github.com/eliottcassidy2000/math/blob/ce244cf2e72eddfb26e461476382b4fd82dedece/research/chan-pak-one-apex-mirror-deficit-square-root-carry.md) with [Euler's backward address](https://github.com/eliottcassidy2000/math/blob/0a2f512cb3faf5b069a717cbeb01a52df1b44e11/research/euler-chan-pak-mirror-square-bit-reversal-fluctuation.md). The two Ferrers shores need not have the same marks. The four surviving coordinates have an exact bilinear coupling, and the full asymmetric family still has a forced endpoint gap.

## 1. Exact two-shore formula

Take chain length n=2r+3, N=2^r. The leading mark at 0 is fixed, positions 1 and n−1 unmarked. Independent left/right masks x,y in [0,N) choose positions r+1−a and r+2+a, respectively, for each set bit a. Let R(x) reverse the r bits. Let J(x) be the sum of w(j−i)=2^max(0,j−i−2) among pairs of set bit positions i<j in x. Then H=4N²+1−2D(x,y), where
```
D(x,y)=N(y−x)+R(x)−R(y)+ceil(xy/2)+J(x)+J(y).
```
Indeed the linear inversion gain for a left bit a is N·2^a−2^(r−1−a), and for a right bit its negative. Across shores the pair weight is 2^(a+b−1) except at a=b=0 where it is 1, so cross-correction is ceil(xy/2). Within each shore the correction is J. This is an integer equality, including its one-bit central seam.

On the diagonal the old D(x)=ceil(x²/2)+2J(x); equivalently 2J(x)=E(x)−(x mod2), using the earlier E(x)=D(x)−floor(x²/2).

## 2. Exact asymptotic tensor

Write u=x/N, v=y/N, A=R(x)/N, B=R(y)/N. Euler's exact error estimate for E gives uniformly
```
D(x,y)=N² F(u,v)+N C(u,v,A,B)+O(r),
F=v−u+uv/2,
C=(1+u/2)A−(1−v/2)B.
```
Thus under independently uniform masks the limiting (height, residual) is (F,C) with u,v,A,B four independent uniforms. This follows by the disjoint forward/reverse half-bit blocks, exactly as in the diagonal case. It is a two-shore arithmetic tensor: the leading bilinear form uses forward registers, while the residual transports independent backwards registers with unequal coefficients.

For given u,v the residual has the convolution law of one positive and one negative uniform interval, supported on [−1+v/2,1+u/2]. Every point in that interval is attainable in the fixed coarse forward limit by choosing the trailing bits independently.

The limiting density of the leading height t=F(u,v) is
```
2 log((1+b/2)/(1+a/2)),
a=max(0,−t), b=min(1,2(1−t)), −1≤t≤1.
```
Outside it is zero. Solve v=(t+u)/(1+u/2) then integrate its Jacobian 1/(1+u/2) from a to b. The residual support at fixed t (allowing every forward pair on that level curve) is
```
[−1+max(0,t)/2, 1+min(1,2(1−t))/2].
```
The minimum v occurs at a, maximum u at b; intervals all contain zero.

## 3. Endpoint gap survives the entire asymmetric family

For r≥3 the exact extrema and next largest deficit are
```
min D = −N²+5N/2−2, at (N−1,0);
max D =  N²−3N/2, at (0,N−1),(1,N−1);
next max = max D−3N/4, at least at (0,N−2).
```
Proof. Adding any absent bit a to y strictly raises D, since the linear gain N2^a−N/2^(a+1)>0 and both pair corrections are nonnegative. For x with y=0 each added bit decreases D: its increase in J is bounded above by 2^(a−1)+N/2^(a+2), the sums of all possible incident weights on its two sides (an empty side contributes zero). The same bound for a≥1 and any fixed y shows the change in D is at most −N2^(a−1)+3N/2^(a+2)<0. Thus every x bit above bit0 can be deleted to strictly improve the upper endpoint; at y=N−1 both x0 and x1 tie.

For y not full, removing a bit from full y loses at least N2^a−N/2^(a+1); a≥1 costs >3N/4. If only bit0 is absent, its loss for x0 is N/2+N/4=3N/4; x1 adds one to that loss. If y is full and x has bit a≥2, the negative bound above costs >3N/4 on deleting that bit (then any other high bits can be deleted as well). If only high bit1 occurs, x=2 or3, direct substitution gives loss 3N/4+1 or 3N/4, respectively. These exhaust the cases. The endpoint values use J(N−1)=N/2−1.

So even with all asymmetric choices, the two smallest Hamilton counts in this specific family differ by exactly 3N/2. This is a rigorous obstruction to continuous coverage by this fixed leading-mark chart, not an obstruction to Chan–Pak. The exact next construction target is to superpose a chart whose floor lies in this interval, or to add a second marked apex with a controlled cross term. The four-coordinate law retains the information required to align those charts.

## Replay

```js
for(let r=3;r<=10;r++){
 const N=2**r,n=2*r+3;
 const R=x=>parseInt(x.toString(2).padStart(r,"0").split("").reverse().join(""),2);
 const w=d=>2**Math.max(0,d-2);
 const J=x=>{let s=0;for(let a=0;a<r;a++)if(x>>a&1)for(let b=a+1;b<r;b++)if(x>>b&1)s+=w(b-a);return s};
 const rev=Array.from({length:N},(_,x)=>R(x)), j=Array.from({length:N},(_,x)=>J(x));
 let lo=Infinity,hi=-Infinity,next=-Infinity;
 for(let x=0;x<N;x++)for(let y=0;y<N;y++){
  let d=N*(y-x)+rev[x]-rev[y]+Math.ceil(x*y/2)+j[x]+j[y];
  lo=Math.min(lo,d);
  if(d>hi){next=hi;hi=d}else if(d<hi)next=Math.max(next,d);
  if(r<=6){
   const b=Array(n).fill(0);b[0]=1;
   for(let a=0;a<r;a++){b[r+1-a]=x>>a&1;b[r+2+a]=y>>a&1}
   let Q=0;for(let i=0;i<n;i++)for(let k=i+1;k<n;k++)Q+=b[i]*(1-b[k])*w(k-i);
   if(1+2*Q!==4*N*N+1-2*d)throw Error("direct");
  }
 }
 if(lo!==-N*N+5*N/2-2||hi!==N*N-3*N/2||hi-next!==3*N/4)throw Error("extrema");
}
```

Historical connections: (i) the paired diagonal of the binary-square tournament model is now explicitly two independent bit shores; (ii) the sqrt(2) split and power-of-four height spacing become a bilinear leading register; (iii) the Ferrers/Zeckendorf reverse carry is the residual coordinate, not an error to erase; (iv) the old 1/8 wedge marks the first endpoint gap precisely even after both shores are allowed.
