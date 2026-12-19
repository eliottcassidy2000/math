# A shifted row window cancels the Rule 30 wings at period-aligned reads

For the public single-cell Rule 30 orbit, [Fermat's late-half cancellation](https://github.com/eliottcassidy2000/math/blob/c24ba7aa82f7cbbb15c860f51196ca0d04925855/research/fermat-rule30-late-dyadic-half-edge-annihilator.md) compares center values at N and 4N. The cancellation in fact holds on a growing diamond of time and space shifts, including when the Duhamel cut is shifted along with the final read. The result is an identity for the interior-source contribution, not an evaluation of it.

Let N=2^k, k≥4, and |δ|+|I|≤k−1. Put W=k−2. At any dyadic M≥N let J_W(M;δ,I) be the contribution to site I at time 2M+δ of sources at times M+δ≤s<2M+δ, except those at i=±(s−j) with 0≤j≤W. As usual L=1+X+X⁻¹ and S_s(i)=u_s(i)u_s(i+1), over F₂. Then

    u_(4N+δ)(I) + u_(N+δ)(I) = J_W(N;δ,I) + J_W(2N;δ,I).

In particular, for any proposed time period p=2^a q with q odd and k≥a, set t=ord_q(4) (t=1 if q=1). The endpoints N+δ and 4^t N+δ coincide mod p, and the same identity telescopes to

    u_(4^t N+δ)(I) + u_(N+δ)(I) = Σ_{b=0}^{2t−1} J_W(2^b N;δ,I).

All blocks retain the same deleted width W, which can grow with k. An eventual period for a fixed site would force these period-aligned interior parities to vanish eventually. Showing otherwise is still open here.

## Inherited boundary and forced boundary cancel separately

The inherited term from the cut at M+δ is L^M u_(M+δ), so the two extra bits read at I±M are either off-support or have inward distances δ∓I in [0,k−1]. At M=N and M=2N the distances agree. The two wings have period dividing 2^j through bit j, and transient at most 2^j−1, by the wing recursion in the linked paper. Both times have the same phase and exceed the necessary transient since M+δ≥N−(k−1)≥2^(k−1). Thus the extra inherited bits agree, even when they do not cancel within an individual half.

For the source term put s=M+δ+r. At position ε(s−j), ε=±1, the relevant degree in the edge kernel is h=j−δ−1−2r+εI: a negative degree gives zero. Otherwise h≤2k−4<M and the coefficient is [z^h](1+z+z²)^(M−1−r). Frobenius makes this the coefficient of the same degree in (1+z+z²)^(−1−r), independent of M. The small h also ensures r<M and the ray is farther out than I. Both source bits lie in the required wing through W+1≤k−1, except an off-support bit that is zero. Again s values for the two halves have the same phase past the transient. So the two source-strip terms agree, independently of the inherited terms. Adding the two Duhamel identities proves the result. The same bounds apply to all later blocks in the telescoping sum.

## Replay

Each of the 325 shifted site/time comparisons below uses direct propagation with the two source strips masked off.

```js
const O=2500n,max=1050,rows=[1n<<O];
for(let s=0;s<max;s++)rows.push((rows[s]<<1n)^(rows[s]|(rows[s]>>1n)));
const bit=(x,i)=>Number((x>>(O+BigInt(i)))&1n);
const L=x=>x^(x<<1n)^(x>>1n);
function bulk(M,d,I,W){
 let v=0n;
 for(let s=M+d;s<2*M+d;s++){
   let src=rows[s]&(rows[s]>>1n);
   const width=(1n<<BigInt(W+1))-1n;
   src&=~((width<<(O+BigInt(s-W)))|(width<<(O-BigInt(s))));
   v=L(v)^src;
 }
 return bit(v,I);
}
let checks=0;
for(let k=4;k<=8;k++){
 const N=2**k;
 for(let d=1-k;d<=k-1;d++)for(let I=1-k+Math.abs(d);I<=k-1-Math.abs(d);I++){
   const W=k-2,actual=bit(rows[4*N+d],I)^bit(rows[N+d],I);
   if(actual!==(bulk(N,d,I,W)^bulk(2*N,d,I,W)))throw Error([k,d,I]);
   checks++;
 }
}

if(checks!==325)throw Error(checks);
```
