# One boundary bank carries every cut-residue class

The [completed-cut boundary telescope](https://github.com/eliottcassidy2000/math/blob/06be81f12e7f1a3bd80cd29d0ff4913ba97bb0ee/research/rule30-completed-cut-boundary-telescope.md) sums all completed cuts into one parity. The **same support bound holds while retaining all cut residues**: for any modulus q, no more than 24(L+2) actual row-bit addresses suffice for the q parities together. This is a formal identity for the complete region of the public single-cell orbit, not a test that can ignore the incomplete region.

Use the geometry and notation M,l,u,L,K from the linked papers. In the ring F₂[z,z⁻¹], mark an included completed cell by

    V_s(i)=z^(s−M−K) P_K(z²),
    P_0=P_1=1,  P_(K+1)=P_K+z²P_(K−1).

Set it to zero outside the completed region. Reducing modulo z^q−1 sends the coefficient at z^a to the XOR for cuts in class a mod q, exactly as in the [Fibonacci moving-cut formula](https://github.com/eliottcassidy2000/math/blob/a47b23aa7e64b665b48b1f2cf064a0f6c3231a40/research/rule30-moving-center-cuts-fibonacci-residue-kernel.md). Negative powers are valid in this reduction. Using the forced Rule 90 decomposition, the weight transferred to actual row site (s,i) is

    V_(s−1)(i) + V_s(i−1) + V_s(i+1).

For an interior site on either half-line where the three spatially shifted kernels are included, factor out z^(s−M−K−1). The remaining bracket is

    P_K + z²P_(K−1) + P_(K+1) = 0.

Here one neighbor changes K to K−1, the other to K+1; the signs of i simply exchange them. Thus the cancellation holds *before* reduction modulo z^q−1: even keeping every individual completed cut as a distinct formal label only needs the boundary bank. The same endpoint count as in the scalar telescope applies, because the support inclusion is unchanged and no property of polynomial coefficients is needed at the endpoints. The exceptional final layer with parity-restricted K is still counted in the boundary bank rather than assumed harmonic. Values on incomplete cut cells remain a separate contribution, with no equality claim across two slabs.

The replay tracks all q coefficients as a bitmask, for 3,168 displaced windows and residue banks, checking both the direct weighted forcing and the boundary formula.

```js
const O=256n,U=[1n<<O];for(let t=0;t<140;t++){const x=U.at(-1);U.push((x<<1n)^(x|(x>>1n)));}
const one=(u,i)=>Number((u>>(O+BigInt(i)))&1n);
const mod=(i,q)=>(i%q+q)%q;
function w(M,l,u,wl,wr,s,i,q){
 const K=M-1-Math.abs(i);
 if(K<0||s-Math.abs(i)<=(i<0?wl:wr)||s-M-K<l||s-M-(K&1)>u)return 0;
 let v=0;for(let j=0;2*j<=K;j++)if(!((K-2*j)&j))v^=1<<mod(s-M-K+2*j,q);
 return v;
}
let checks=0;
for(const M of [8,16,32,64])for(let l=1-M;l<0;l+=4)for(let u=l;u<0;u+=6){
 if(u-l>M-3)continue;
 for(const [wl,wr] of [[-1,-1],[0,3],[7,2],[12,12]])for(const q of [1,2,3,5,7,11]){
  let a=0,b=0,n=0;
  for(let s=M+l;s<=M+u+2;s++)for(let i=-M;i<=M;i++){
   const g=(t,j)=>w(M,l,u,wl,wr,t,j,q);
   if(one(U[s],i)&&!one(U[s],i+1))a^=g(s,i);
   const d=g(s-1,i)^g(s,i-1)^g(s,i+1);
   if(d){n++;if(one(U[s],i))b^=d;}
  }
  if(a!==b||n>24*(u-l+2))throw Error([M,l,u,wl,wr,q,a,b,n]);
  checks++;
 }
}

if(checks!==3168)throw Error(checks);
```
