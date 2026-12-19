# Two slabs suffice for a period-aligned comparison in singleton Rule 30

In the public singleton orbit write u_(s+1)=Lu_s+v_s over F₂, where L=z+z⁻¹ is Rule 90 and v_s(i)=u_s(i)(1+u_s(i+1)). The [Rule 150 macroscopic comparison](https://github.com/eliottcassidy2000/math/blob/1f6bc413f339487f4b90a80ebf80902ff6528837/research/rule30-period-aligned-macroscopic-cut-window-asymmetric-wings.md) telescopes through an even number of slabs. With Rule 90 as the linear part, only the first and last slabs are needed.

Let N=2^k, δ=C−N, M=2^jN and use the slab [M+δ,2M+δ). At |I|<−δ the inherited term L^M u_(M+δ) is zero: L^M=z^M+z⁻ᴹ and both read points are outside the singleton light cone. Thus the endpoint u_(2M+δ)(I) is the received forcing parity of that slab alone.

For a source at time M+δ+r at site ε(M+δ+r−a), its coefficient is [z^h](1+z²)^(M−1−r) with h=a−δ−1−2r+εI. For 0≤h<2M, Frobenius replaces the exponent by −1−r without changing this coefficient. Negative or odd h contributes zero; for h=2d≥0 the coefficient is binom(r+d,d) mod 2, so it is one exactly when the bitwise AND of r and d is zero. This sparsifies the wing depth by parity and then by the Pascal/Lucas mask also seen in mod-2 Gilbreath.

Keep the same widths and cut range as in the linked macroscopic comparison. Its geometric condition |I|+max(widths)<C gives h<N for the wing sources. The new forcing uses the very same two adjacent sites as the old one, so its marked edge phases match across all the dyadic slabs by the same two period bounds. For K(M) the remaining interior forcing parity we get

    u_(2^(t+1)N+δ)(I) XOR u_(2N+δ)(I) = K(2^t N) XOR K(N).

For a proposed eventual period p=2^a q with q odd, take k≥a and t=ord_q(2) (t=1 for q=1). The endpoints now coincide modulo p. In contrast to telescoping the Rule 150 comparison, this matches two interior parities even when the dyadic separation is odd. It does not show that they differ for some cut, so it is not a prize proof.

Direct replay:
~~~js
const O=1024n,R=[1n<<O],bit=(x,i)=>(x>>(O+BigInt(i)))&1n;
for(let t=0;t<512;t++)R.push((R[t]<<1n)^(R[t]|(R[t]>>1n)));
const L=x=>(x<<1n)^(x>>1n);
function split(M,d){
 let E=0n,J=0n;
 for(let s=M+d;s<2*M+d;s++){
  const src=R[s]&~(R[s]>>1n);
  const mask=(31n<<(O+BigInt(s-4)))|(15n<<(O-BigInt(s)));
  E=L(E)^(src&mask);J=L(J)^(src&~mask);
 }
 return [E,J];
}
for(const N of [32,64,128])for(let d=-N/2;d<0;d++){
 const [E,J]=split(N,d),[D,K]=split(2*N,d);
 for(let i=1+d;i< -d;i++){
  if(Math.abs(i)+4>=N+d)continue;
  if(bit(E^D,i)||bit(E^J^R[2*N+d],i)||bit(D^K^R[4*N+d],i))throw Error([N,d,i]);
 }
}
~~~
