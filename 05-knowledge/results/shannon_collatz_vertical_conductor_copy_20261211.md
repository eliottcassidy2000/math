# The deepest Collatz fork defect is a copied packet

Let p be odd, u a p-adic unit, r its order modulo p, and s=v_p(u^r-1)<infinity. Let v be a p-adic unit. At depth k write H_k=<u mod p^k>, and let N_{k,m}(x) count the subset sums of the increments vh for h in H_k, repeated for m full tours. This uses offsets from the all-short endpoint. For k>=1 define the top-conductor packet by
D_{k,m}(x)=N_{k,m}(x) - (1/p) sum_{y = x mod p^(k-1)} N_{k,m}(y).
The subtraction removes exactly the Fourier frequencies of conductor at most p^(k-1).

**Result.** For all k>=s and all m>=1,
D_{k,m}(x)=1_{p^(k-s)|x} D_{s,m}(x/p^(k-s)).
Thus every deeper last-digit refinement differs from its own projected mean only on the p^s sites divisible by p^(k-s), and the *unnormalized* amplitudes, multiplicities, and every counting-measure l^a norm of the defect are unchanged. For the normalized probability, the packet is multiplied, relative to depth s, by 2^(-mr(p^(k-s)-1)). The other frequencies need not have constant amplitudes.

**Proof.** The elementary lifting formula gives |H_k|=r p^(k-s) for k>=s, and H_k is the full inverse image of H_s along the reduction inside the unit group. Let a be a unit frequency modulo p^k, put d=k-s, and fix h in H_s. Its lifts in H_k are h+j p^s, with j modulo p^d. As j varies, e(av j/p^d) runs once through all p^d-th roots of unity. Therefore the corresponding product of factors 1+e(av(h+j p^s)/p^k) is 1+e(avh/p^s), since p^d is odd. Multiplying over h and taking the m-th power shows that the primitive-frequency value at a is exactly the old value at a mod p^s. Inverting inside this primitive layer, the sum over a modulo p^k lying over b modulo p^s vanishes unless p^d divides x, in which case it supplies p^d terms of the same phase. This cancels the normalization p^d. The counting and probability claims follow.

**Literal fork consequence.** Euler's vertical obstruction at p=6143 has s=2, not just s>=2: with q=p^2, 2^(180(p-1)) and 3^(86(p-1)) are both 12181570 mod q, but with q=p^3 they are respectively 197071918248 and 60579182215. The ratio is u^(p-1) and v_p(u^(p-1)-1)=v_p(u^r-1). Translation is a unit at p. Thus its nonflat primitive-square packet is reproduced identically at each higher depth, supported only on offsets divisible by 6143^(k-2). Euler's [depth criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1796957837719469) decides existence of the failure; this tells where each newest refinement records it.

Exact small replay with p=7, u=30, v=1, s=2 (the original clock at another prime need not be this model):
~~~js
const p=7,u=30;
function packet(k,m){
 const q=p**k;let r=0,h=1,N=Array(q).fill(0n); N[0]=1n;
 do {h=h*u%q;r++;} while(h!==1);
 for(let j=0;j<m*r;j++){
   N=N.map((x,i)=>x+N[(i-h+q)%q]);h=h*u%q;
 }
 const Q=q/p,S=Array(Q).fill(0n);
 N.forEach((x,i)=>S[i%Q]+=x);
 return N.map((x,i)=>BigInt(p)*x-S[i%Q]); // p times D
}
for(const m of [1,2]){
 const a=packet(2,m);
 for(const k of [2,3,4]){
   const c=packet(k,m),scale=p**(k-2);
   if(c.some((x,i)=>x!==(i%scale===0?a[i/scale]:0n)))throw Error("packet");
 }
}
~~~

This is a finite transport identity, not a bound on the heights of integer survivors.
