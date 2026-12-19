# Rule 30 wing cancellation on a macroscopic window of shifted cuts

In the public singleton orbit, the [period-aligned dyadic comparison](https://github.com/eliottcassidy2000/math/blob/00a46f7b694ef611f3ac7cefd3f6ee85b1a742fe/research/rule30-shifted-row-dyadic-wing-cancellation-period-aligned.md) can start anywhere in an almost full dyadic block, not just a logarithmic window near its end. The edge masks can be unequal and both widths can grow proportionally to k.

Let N=2^k. For fixed 0<β<1 write b=floor(βk), and for sufficiently large k choose the left and right inward radii
```
W_- = 8b−34,   W_+ = floor((3k+1)/2).
```
The radii are inclusive, fixed at their values for the smallest block. For center sites, take **every** starting time C between 2^b and N−1. At each later dyadic cut M=2^jN let δ=C−N, use the slab [M+δ,2M+δ), and remove sources on the two edge strips from the received forcing parity; denote what remains by J(M;δ,I). Then for every t≥1,
```
u_(4^t N+δ)(0) XOR u_(N+δ)(0) = XOR_(j=0)^(2t−1) J(2^j N;δ,0).
```
For a proposed eventual period p=2^a q, q odd, take k≥a and t=ord_q(4) (t=1 for q=1). The two endpoints agree mod p for every starting time C in that window. Thus any eventual period would impose vanishing of an entire macroscopic family of interior parities, not just a single dyadic witness. No vanishing or nonvanishing of these interior parities is asserted.

## Why early shifted cuts work

Write W=max(W_-,W_+). The same identity applies to any read site I satisfying |I|<−δ and |I|+W<N+δ. The latter condition puts both marked rays beyond the read site. Both inherited rim bits in L^M u_(M+δ) vanish, since I±M are outside the old light cone by the strict first inequality. The center or marked-site value itself survives as usual.

A ray at time s=M+δ+r, at i=ε(s−j), contributes through coefficient degree h=j−δ−1−2r+εI. Negative degrees vanish. Otherwise h<N≤M by the second geometric inequality, so the characteristic-two Frobenius identity gives coefficient [z^h](1+z+z²)^(−1−r), independently of M. Also r<M for all possible contributing degrees. Thus at each slab exactly the same named relative (j,r) sources are counted with the same coefficients. It remains only to match their actual wing phases.

The right-hand prefix through W_+ has period dividing N from time zero by the [no-three-doublings result](https://github.com/eliottcassidy2000/math/blob/8663fec96fe61ec1396658d56ff77fa35964835b/research/fermat-rule30-asymmetric-dyadic-edge-strip-bounds.md). Right sources at depth j use only depths j and j−1. Left sources need depths j and j+1. For a left prefix through J≥8 set e=2+floor((J−8)/8). The [eight-site exclusion](https://github.com/eliottcassidy2000/math/blob/9e503f3c767d7c9039284e82657582563145b33d/research/rule30-low-wing-eight-site-period-doubling-exclusion.md) gives period dividing 2^e. Its preperiod is **less than 16·2^e**, sharpening the bound J·2^e: sum the earlier-prefix period bounds, with the first three indices at most 1, the next five at most 2, and at most eight indices at each subsequent exponent. With J=W_-+1 this is at most 2^b. Slabs therefore start in the eventual phase of both wings. Successive cuts differ by a multiple of their periods, so both edge-strip contributions agree exactly. An even number of slabs cancels them and proving the identity just uses the Duhamel sum. At I=0 all geometric conditions hold throughout the displayed window for large k.

## Finite check

The replay compares 9,576 shifted reads at k=6,7,8, using representative widths satisfying the conservative preperiod bound. It propagates the true split source field directly, not the coefficient formula.

```js

const top=1024,O=1050n,R=[1n<<O];
for(let t=0;t<top;t++)R.push((R[t]<<1n)^(R[t]|(R[t]>>1n)));
const bit=(x,i)=>Number((x>>(O+BigInt(i)))&1n), L=x=>x^(x<<1n)^(x>>1n);
function get(M,d,Wp,Wm){
 let E=0n,J=0n;
 for(let s=M+d;s<2*M+d;s++){
  const src=R[s]&(R[s]>>1n);
  const mask=(((1n<<BigInt(Wp+1))-1n)<<(O+BigInt(s-Wp)))|
             (((1n<<BigInt(Wm+1))-1n)<<(O-BigInt(s)));
  E=L(E)^(src&mask);J=L(J)^(src&~mask);
 }
 return [E,J];
}
let count=0;
for(let k=6;k<=8;k++){
 const N=1<<k,Wp=k-1;
 let Wm=7;
 while((Wm+2)*2**(2+Math.floor((Wm+2-8)/8))<=N/2)Wm++;
 for(let d=-N/2;d<=-1;d++){
  const [A,J]=get(N,d,Wp,Wm),[B,K]=get(2*N,d,Wp,Wm);
  for(let i=-Math.min(N/8,-d-1);i<=Math.min(N/8,-d-1);i++){
   if(N+d<=Math.abs(i)+Math.max(Wp,Wm))continue;
   if(bit(A^B,i)||bit(J^K^R[N+d]^R[4*N+d],i))throw Error([N,d,i]);
   count++;
  }
 }
}
if(count!==9576)throw Error(count);

```
