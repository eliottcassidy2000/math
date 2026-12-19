# Rule 30: an exact corner term for moving wing cuts

The [fixed right-wing flux](https://github.com/eliottcassidy2000/math/blob/dab20527e5018cb55bf5529f3e9c1a8fc393c636/research/rule30-right-edge-two-address-flux-and-exact-ray-cancellation.md) extends to **either wing** and to arbitrary changes of width inside the [macroscopic pre-cut wedge](https://github.com/eliottcassidy2000/math/blob/08d05368ec9b21125a267b3218574a34ca64e0f1/research/rule30-precut-macroscopic-wedge-wing-annihilation.md). At each change of width, exactly the swept interval must be included in the formula. Omitting it changes the answer in 235 of 576 replay checks. The assertion concerns the public single-cell orbit.

## Formula

Let M be a power of two, 0<=d<=M/4, |I|<=d, and epsilon=+1 or -1. Read at site I and time 2M-d. Write s=M-d+r, c=d+epsilon I, g(r,j)=u_s(epsilon(s-j)). In the wing mask at row r keep j=0 through W_r, where 0<=r<M and W_r+1<M/2. Define over F_2

    K_(r,j) = [z^(j+c-1-2r)] (1+z+z^2)^(M-1-r).

Use K at r=-1 as well. Every retained source lies on the expected side of I; all negative coefficient indices have value zero. The linear response of the retained sources is exactly the XOR of these three pieces:

1. The fixed bit 1 if c=0 and 0 otherwise.
2. For each r, the two-address trace
       K_(r,W_r+1) g(r,W_r)
      +(K_(r,W_r+1)+K_(r,W_r+2)) g(r,W_r+1).
3. For each r>=1, add K_(r-1,i-1) g(r,i) for every integer
       min(W_(r-1),W_r)+2 <= i <= max(W_(r-1),W_r)+1.

In particular, changing width by one costs exactly one marked corner in the expression; for constant width the third term vanishes. The word “exactly” identifies the support of the formula, not a lower bound on the reads needed on this particular orbit.

## Proof

The source product at spatial site epsilon(s-j) equals

    g(r+1,j+1)+g(r,j-1)+g(r,j)+g(r,j+1).

This is the same on both wings: g(r+1,j+1) is the update at the same spatial site, and the three linear parents are merely in reverse order on the left. Multiply by K_(r,j) and sum over the selected source sites. For any inward address i, the three coefficients from its own row, before truncation, sum to K_(r-1,i-1) by multiplication by 1+z+z^2. The coefficients missing at the high end of that row are precisely the two-address term. On the low end the possibly missing coefficient K_(r,-1) at i=0 need not vanish when c>0. It accounts for the source just *outside* the rim: at j=-1 the source product is zero, and its linear-parent contribution g(r,0)=1 is canceled by g(r+1,0)=1. Formally extend the summed source interval to all j<=W_r before telescoping; all j<0 have zero source, g(r,i)=0 for i<0, and this yields the stated two-address term without a low-end boundary.

The coefficient left at address i on row r is therefore K_(r-1,i-1) times the XOR of its two membership flags i<=W_(r-1)+1 and i<=W_r+1. This is precisely the swept interval. Initially K_(-1,i-1) is the coefficient of z^(i+c) in 1+z^M+z^(2M). For i>=0 in the retained range one has i+c<M, so only i=c=0 contributes. At the final row the degrees i+c-2M are negative, so no endpoint term remains.

This packages a family of cancellation checks without discarding their moving seam marks. If both the traced addresses and the swept intervals agree between aligned cuts, the wing sums agree. There is no claim that the interior response must vanish or that a period is excluded.

## Direct replay

The source-masked full spacetime calculation and the boundary identity agree in every check. The counter records when dropping only the corner term changes the answer.
```js
const O=1200n,B=[1n<<O];
for(let t=0;t<512;t++){const x=B[t];B.push((x<<1n)^(x|(x>>1n)));}
const bit=(t,x)=>Number((B[t]>>(O+BigInt(x)))&1n);
const Q=[1n];
for(let n=0;n<128;n++){const x=Q[n];Q.push(x^(x<<1n)^(x<<2n));}
function trial(M,d,I,e,W){
 const c=d+e*I;
 const K=(r,j)=>{const h=j+c-1-2*r;return h<0?0:Number((Q[M-1-r]>>BigInt(h))&1n);};
 const g=(r,j)=>bit(M-d+r,e*(M-d+r-j));
 let flux=Number(c===0),side=flux, p=0n;
 for(let r=0;r<M;r++){
   const w=W[r], x=K(r,w+1), y=K(r,w+2);
   let source=0n;
   for(let j=0;j<=w;j++){
     const t=M-d+r, i=e*(t-j);
     if(bit(t,i)&bit(t,i+1))source|=1n<<(O+BigInt(i));
   }
   p^=(p<<1n)^(p>>1n)^source;
   const f=(x*g(r,w))^((x^y)*g(r,w+1));
   side^=f;flux^=f;
   if(r>0)for(let i=Math.min(w,W[r-1])+2;i<=Math.max(w,W[r-1])+1;i++)
      flux^=K(r-1,i-1)*g(r,i);
 }
 const direct=Number((p>>(O+BigInt(I)))&1n);
 if(direct!==flux)throw [M,d,I,e,W,flux,direct];
 return direct!==side;
}
let checks=0,corners=0;
for(let M of [32,64,128])for(let d of [0,1,M/8,M/4])for(let I of [-d,0,d])
 for(let e of [-1,1])for(let mode=0;mode<8;mode++){
  const W=Array.from({length:M},(_,r)=>mode===0?6:2+((r*(5+mode)+Math.floor(r/3)*mode+mode*mode+d)%11));
  corners+=trial(M,d,I,e,W);checks++;
 }
console.log({checks,corners});
```
