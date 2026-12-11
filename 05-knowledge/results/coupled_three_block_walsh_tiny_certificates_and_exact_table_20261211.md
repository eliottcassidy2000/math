# Coupled modulo-eight root search and tiny exact three-block Walsh certificates

Use the [exact joint root gluing rule](walsh_parity_rails_joint_root_gluing_exact_20261211.md). Independently matches [Gauss's numerical joint floors](https://github.com/eliottcassidy2000/math/commit/db98fddd775065b57411ddc93fdd415b9ec1f4f0) and Weil's rank-twelve optimum. Here are two short integer certificates with **all weights between -3 and 3**, plus a four-state dynamic program for the coupled bound. The restricted rank-ten minima are 66 and 82; the restricted rank-twelve minima are 436 and 364.

## The exact low-digit search

For three blocks write \(r=(r_1,r_2,r_3)\) for their parities and \(x,y,z\) for their step-two weights. Modulo 8 the root is
\[
 \phi(r,x,y)=A(r)+B(r)x+C(r)y
       +4\big(D\binom{x}{2}+E xy+F\binom{y}{2}\big).
\]
The three quadratic bits are shared across all eight grids. The intercept is arbitrary with prescribed parity. For each odd slope, write \(B=1+2u\) modulo 8. The low bit of \(u\) is affine on the parity cube and its high bit has even XOR across the eight vertices. These are all the constraints on a slope at this precision. Indeed the weighted rule permits a degree-two polynomial for \(u\) modulo 4, with its quadratic coefficients even. For an affine Boolean low bit, take its integer linear lift. The XOR of that lift's carries out of the low column is zero: the carry bit is quadratic in the input parity bits, hence has zero cubic coefficient. The free quadratic correction in the high bit has the same zero XOR, and exhausts the possibilities. Treat the other slope identically.

For each choice of shared quadratic bits and the two affine low-slope bits, each parity grid has four choices of high-slope pair. Precompute its best removable shell weight by maximizing over the intercept of the right parity. Across the eight grids choose the high-slope pairs with both XORs zero, using just four states. When an output rail has several shell addresses in one residue mod 8, count the largest of their weights, which is an upper bound on what one exact root can omit. This gives a rigorous lower bound on paid exterior support.

The resulting minima over all unordered three-block splits are:

```text
10 66 82  (1+1+8; 2+3+5)
12 436 364  (2+5+5; 1+1+10)
14 2103 1821  (4+5+5; 1+1+12)
16 8586 9654  (1+1+14; 4+5+7)
18 38950 42854  (1+1+16; 4+7+7)
20 186166 172084  (6+7+7; 1+1+18)
22 796914 746098  (6+7+9; 1+1+20)
24 3190356 3373740  (1+1+22; 6+9+9)
26 13500228 14164012  (1+1+24; 8+9+9)
28 59081640 56667160  (8+9+11; 1+1+26)
30 245168476 236347100  (8+11+11; 1+14+15)
```

The phases are \(q\) then \(1+q\), with \(q=\binom{k_1+k_2+k_3}{2}\bmod2\).

## Signed small-weight certificates

Let \(R=r+s+t\) be the sum of the three parity bits, let \(x,y,z\) denote their step-two weights, and set \(a=b+\binom R2+x+y\), where \(b=0\) or 1 is the phase. Use \(W=z-\phi\).

* Rank ten, phase \(1+q\), split \(2+3+5\): take
\[
 \phi=a-2+2r+2s-2rs+2t-2rt-4st+y(-2s-2t+4st).
\]
This pays 82 of 496 exterior positions.
* Rank twelve, phase \(q\), split \(3+4+5\): take
\[
 \phi=a-2rt-2x(r+t-2rt).
\]
This pays 436 of 2016 exterior positions.

The active terms have exactly the joint weighted divisibilities. The direct checks below also compute each of the \(2^{10}\) and \(2^{12}\) Walsh coefficients. If nonnegative coefficients are desired, choose the same values modulo \(2^{n-2}\) in the standard nonnegative representatives; the support and divisibilities are unchanged. The other two optima follow from the [66-point simplex witness](https://github.com/eliottcassidy2000/math/commit/551412ba6f1f1e450e242918b3b5ae7aeb17fdff) (fully symmetric, hence valid for a three-block split) (equivalently the fully symmetric quadratic \((k-4)(k-5)/2\)) and the fully symmetric quadratic \((k-6)(k-7)/2\) at rank twelve in the complementary phase, which pays 364 exterior positions. The restrictions on the lower bounds are important: none hold for arbitrary non-block-symmetric repairs.

## Exact replay

```javascript
function jointShell8(n,A,B,C,eps){
 const binom=a=>{const row=[1];for(let i=0;i<a;i++)row.push(Math.round(row[i]*(a-i)/(i+1)));return row;};
 const un=[A,B,C].map(binom), mask=r=>r.toString(2).replace(/0/g,"").length, L=(a,r)=>un[a].filter((_,i)=>i%2===r), tr=(a,r)=>{const out=Array(8).fill(0);const w=L(a,r);for(let j=0;j<w.length;j++)out[j&7]=Math.max(out[j&7],w[j]);return out;};
 const cache=Array.from({length:8},()=>new Int32Array(128));
 let total=0;
 for(let h=0;h<8;h++){
  let rr=mask(h), k=((rr*(rr-1)/2)&1)^eps, X=L(0,h&1),Y=L(1,h>>1&1),Z=L(2,h>>2&1),ZR=tr(2,h>>2&1);
  for(let x=0;x<X.length;x++)for(let y=0;y<Y.length;y++)for(let z=k^((x+y)&1);z<Z.length;z+=2)total+=X[x]*Y[y]*Z[z];
  for(let q=0;q<8;q++)for(let u=0;u<4;u++)for(let v=0;v<4;v++){
   let ans=0;
   for(let a=k;a<8;a+=2){
    let sum=0;
    for(let x=0;x<X.length;x++)for(let y=0;y<Y.length;y++){
      let z=(a+(1+2*u)*x+(1+2*v)*y+4*((q&1)*x*(x-1)/2+(q>>1&1)*x*y+(q>>2&1)*y*(y-1)/2))&7;
      sum+=X[x]*Y[y]*ZR[z];
    }
    ans=Math.max(ans,sum);
   }
   cache[h][16*q+4*u+v]=ans;
  }
 }
 const aff=(f,h)=>(f&1)^(mask((f>>1)&h)&1);
 let best=0;
 for(let q=0;q<8;q++)for(let f=0;f<16;f++)for(let g=0;g<16;g++){
  let dp=[0,-Infinity,-Infinity,-Infinity];
  for(let h=0;h<8;h++){
    const a=aff(f,h),b=aff(g,h),at=cache[h],next=[-Infinity,-Infinity,-Infinity,-Infinity];
    for(let j=0;j<4;j++){
      const w=at[16*q+4*(a+2*(j&1))+b+(j&2)];
      for(let s=0;s<4;s++)next[s^j]=Math.max(next[s^j],dp[s]+w);
    }
    dp=next;
  }
  best=Math.max(best,dp[0]);
 }
 return [total,total-best];
}
for(let n=10;n<=30;n+=2){let best=[Infinity,Infinity];for(let a=1;a<=n;a++)for(let b=a;b<=n-a-b;b++){let c=n-a-b;for(let e=0;e<2;e++)best[e]=Math.min(best[e],jointShell8(n,a,b,c,e)[1]);}console.log(n,best);}
const verify=(A,B,C,eps,ft)=>{
const N=A+B+C,k=1<<N,pc=x=>{let z=0;for(;x;x&=x-1)z++;return z;};
let vec=new Int32Array(k),ex=0,cost=0,bad=0,bound=0;
for(let v=0;v<k;v++){let a=pc(v&((1<<A)-1)),b=pc((v>>A)&((1<<B)-1)),c=pc(v>>(A+B));let r=a&1,s=b&1,t=c&1,x=a>>1,y=b>>1,z=c>>1,R=r+s+t;let parity=(eps+(a+b+c)*(a+b+c-1)/2)&1;const base=eps+R*(R-1)/2+x+y;
let val=z-ft(base,r,s,t,x,y);
if((val&1)!==parity)bad++;if(!parity){ex++;if(val)cost++;}bound=Math.max(bound,Math.abs(val));vec[v]=val;}
for(let d=1;d<k;d*=2)for(let j=0;j<k;j+=2*d)for(let i=j;i<j+d;i++){let A=vec[i],B=vec[i+d];vec[i]=A+B;vec[i+d]=A-B;}
let badWalsh=vec.reduce((a,b)=>a+(b%(k>>2)!==0),0);return [N,ex,cost,bad,badWalsh,bound];};
console.log(verify(2,3,5,1,(a,r,s,t,x,y)=>a-2+2*r+2*s-2*r*s+2*t-2*r*t-4*s*t+y*(-2*s-2*t+4*s*t)));
console.log(verify(3,4,5,0,(a,r,s,t,x)=>a-2*r*t-2*x*(r+t-2*r*t)));
```
