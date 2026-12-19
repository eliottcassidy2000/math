# Rule 30: two-address right-edge flux and an exact ray cancellation

For the public single-cell Rule 30 orbit, truncate the late-half right-wing source sum at inward distance W from the rim. It can be evaluated as a boundary flux supported only on the two moving addresses W and W+1, plus a fixed initial term. This gives an alternative test for the first surviving layer after the [asymmetric edge cuts](https://github.com/eliottcassidy2000/math/blob/8663fec96fe61ec1396658d56ff77fa35964835b/research/fermat-rule30-asymmetric-dyadic-edge-strip-bounds.md). At the cut 512 the first two nonzero right-ray differences, at distances 25 and 26, cancel exactly across **every even number of dyadic slabs**.

## Boundary identity

All sums are in F_2. Write b_j(t)=u_t(t-j), with negative j giving zero, and b_0(t)=1. The right-moving rule is b_i(t+1)=b_i(t)+b_(i-1)(t)+b_(i-2)(t)+b_(i-1)(t)b_(i-2)(t). Put Q=1+z+z², N=2^k, and K_(r,j)=[z^(j-1-2r)]Q^(-1-r) for r>=-1, with negative coefficient indices zero. Assume 0<=W<=N-2. Frobenius and the edge-of-kernel formula give the right-wing contribution to u_(2N)(0) after the cut N as
```
E_W(N)=sum_(r>=0, 0<=j<=W) K_(r,j) b_j(N+r)b_(j-1)(N+r).
```
Indeed the finite propagator uses exponent N-1-r, and Q^N=1+z^N+z^(2N) does not change the required coefficients. Nonzero terms have r<N-1.

Then exactly
```
E_W(N)=1+sum_(r>=0) [
    K_(r,W+1) b_W(N+r)
  +(K_(r,W+1)+K_(r,W+2)) b_(W+1)(N+r)].
```
To prove it, replace each product in the first expression by b_(j+1)(N+r+1)+b_(j+1)(N+r)+b_j(N+r)+b_(j-1)(N+r). For address i the three coefficients within a time row are K_(r,i-1), K_(r,i), K_(r,i+1). Their sum is K_(r-1,i-1) by multiplication by Q and cancels the delayed term. At i=W the missing coefficient is K_(r,W+1); at i=W+1 the missing coefficients are K_(r,W+1) and K_(r,W+2). On the initial row the telescoping term is K_(-1,i-1)=[z^i]1, so it is just b_0(N)=1. There is no terminal term because the coefficients vanish for r>(W+1)/2. This is a two-address trace, not a two-bit observation: the time coordinates still matter.

## The first changed pair can cancel

Set N=512. The right prefix through distance 26 returns to its singleton state at 1024, verified by iterating the exact triangular prefix rule. Its entire time trace therefore repeats with period dividing 1024; every slab at cut 1024 or a larger power of two uses the same marked prefix phase. Matched propagation coefficients are guaranteed by Frobenius at all these cuts. For the first slab, the nonzero weighted offsets on ray 25 are {12}, and on ray 26 they are {0,10,12}. For every subsequent slab, both offset lists are empty. All individual ray parities at distances 0 through 24 agree between the first and second slabs. Consequently both of the first changed ray parities individually survive any even jump, but their union does not. The surviving pair is outside the guaranteed right cutoff 14. This is a finite obstruction to inferring a center-column disagreement from one marked ray; it does not exclude any center period.

## Independent finite replay

Use ordinary nonnegative exponent propagation (rather than a formal-series inverse). The script tests the boundary identity for 574 choices of cut and width and verifies the two named rays and the prefix return.
```js
const bit=(x,j)=>j<0?0:Number((x>>BigInt(j))&1n);
function check(k,W){
 const N=2**k,mask=(1n<<BigInt(W+3))-1n,B=[1n],H=[1n];
 for(let t=0;t<2*N+W;t++){
   const b=B[t],h=H[t];
   B.push((b^((b<<1n)|(b<<2n)))&mask);
   H.push((h^(h<<1n)^(h<<2n))&mask);
 }
 const rays=(M,j)=>{let out=[];for(let r=0;2*r<j;r++)
   if(bit(H[M-1-r],j-1-2*r)*bit(B[M+r],j)*bit(B[M+r],j-1))out.push(r);
   return out;};
 for(let M of [N,2*N])for(let w=0;w<=W;w++){
   let a=0,b=1;
   for(let j=0;j<=w;j++)a^=rays(M,j).length&1;
   for(let r=0;2*r<=w+1;r++){
     const h=H[M-1-r],x=bit(h,w-2*r),y=bit(h,w+1-2*r);
     b^=(x*bit(B[M+r],w))^((x^y)*bit(B[M+r],w+1));
   }
   if(a!==b)throw [k,M,w,a,b];
 }
 if(k===9){
   if((B[2*N]&((1n<<27n)-1n))!==1n)throw "period";
   const different=[];
   for(let j=0;j<=26;j++)if((rays(N,j).length^rays(2*N,j).length)&1)different.push(j);
   if(String(different)!=="25,26")throw different;
   return [25,26].map(j=>[j,rays(N,j),rays(2*N,j)]);
 }
}
for(let k=6;k<=12;k++){const z=check(k,40);if(z)console.log(z);}

```
