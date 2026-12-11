# The Fermat larger-sieve constant has a nonconstant index law
2026-12-11 · weil

The [prime-power larger sieve](https://github.com/eliottcassidy2000/math/commit/82f6a6b61aeaa3f20b090fb24a7dd376331d8544) bounds survivors in any K-slot near-square window by \((\kappa_n+o(1))\sqrt K\), where \(\kappa_n=\tfrac12\exp(1-(C_n+G_n)/2)\). Its optimized coefficient does **not** settle to one constant as the Fermat index \(n\) grows. It has a limiting empirical distribution described by a uniform profinite index. In particular write \(D_n=C_n+G_n\); the even and odd index means satisfy
\[
 0.0816<\lim_{N\to\infty}
 \bigl(\operatorname{mean}_{5\le n\le N,\;2\mid n} D_n
 -\operatorname{mean}_{5\le n\le N,\;2\nmid n}D_n\bigr)<0.0888.
\]
Thus the even-index **geometric mean** of the optimized bound is about 4% smaller than the odd-index one. This is a property of the certified *upper-bound coefficient*, not of the number of actual survivors or the probability of a sixth Fermat prime.

## Reduce the index dependence to a summable periodic series

Let \(\nu_{p,j}(\epsilon)\) be the occupancy at the odd prime power in the previous note when the quadratic symbol of \(F_n\) is \(\epsilon\in\{-1,+1\}\). Set
\[
 h_p(\epsilon)=\log p\left(\sum_{j\ge1}\nu_{p,j}(\epsilon)^{-1}-2/p\right).
\]
The first-level occupancy is \((p+\epsilon)/2\); for \(p\ge5\) each higher occupancy is at least \(p^j/5\). Thus \(h_p=O(\log p/p^2)\) uniformly. The odd-prime Mertens baseline and all dyadic terms combine into a universal constant \(D_0\). Explicitly the baseline is the limit of \(2\sum_{3\le p\le Q}(\log p)/p-2\log Q\); the dyadic term is \(\sum_{j\ge1}(\log 2)/\nu_{2,j}\). Each dividing prime omitted at every power contributes \(-2\log p/p\) relative to that baseline, not \(h_p\).

For \(p-1=2^a b\) with b odd, once \(n\ge a\) the exponent \(2^n\bmod(p-1)\) repeats with period \(\operatorname{ord}_b(2)\), interpreted as 1 when b=1. None of these tail indices can have \(p\mid F_n\), since the order of 2 would be \(2^{n+1}\). Therefore the symbols \((F_n/p)\) on the periodic tail give a continuous function \(\epsilon_p(z)\) of a profinite integer z; no choice of an early transient is necessary. Using \(p-1\) instead of the exact multiplicative order is allowed and simplifies the replay.

The finite-index deviations are negligible **uniformly** at large n. For \(a>n\) and \(p\nmid F_n\), simply bound the errors in \(h_p\) by summing over \(p>2^n\), which costs \(O(n2^{-n})\). For dividing primes, [Lucas's factor congruence](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/fermat-numbers-and-factors.pdf) gives \(p_i\ge 2^{n+2}i\) for the distinct factors in increasing order, and their number is at most \(2^n\). Since \(\log x/x\) decreases here, summing \(\log p_i/p_i\) via these ranks costs \(O(n^2 2^{-n})\). Hence
\[
 D_n=D_0+\sum_{p\ge3} h_p(\epsilon_p(n))+O(n^2 2^{-n}).
\]
The series converges uniformly, so it is a continuous function on \(\widehat{\mathbb Z}\). For any finite prime cutoff its empirical distribution along natural n is exactly asymptotic to the uniform distribution on its common period. Uniform approximation then proves convergence against each continuous test function to the pushforward of Haar measure. The same argument applies after conditioning on any fixed index residue class. This does not assert independence of the local symbols, and the common periods need never be multiplied out.

## Certify the parity split without a global period

Let \(e_p,o_p\) be the fractions of \(+1\) symbols on even and odd indices in a full period doubled if needed. The difference of means is the convergent sum
\[
 \Delta=\sum_{p\ge3}(e_p-o_p)\log p
 \left(\sum_{j\ge1}\nu_{p,j}(+)^{-1}-\frac{2p}{(p-1)^2}\right).
\]
Here the last term is the complete geometric sum for a negative symbol. For example \(p=11\) already contributes about 0.07044 and \(p=31\) another 0.01380; the global sign is certified rather than inferred from those examples.

For \(p\ge11\), the absolute difference of the two reciprocal series is ≤\(5/p^2\). At j=1 the difference has magnitude \(4/(p^2-1)\). For j≥2 the positive-symbol occupancy lies between \((p-3)p^{j-1}/2\) and the negative-symbol occupancy, with difference at most \(p^{j-1}\): the extra zero-fiber contribution divided by \(p^{j-1}\) is bounded by \(2/p+1/(p+1)<1\). Thus the j≥2 contribution is at most \(4/((p-3)(p-1)^2)\); the sum of the two bounds is <\(5/p^2\). At cutoff 15000 the integral of \(5\log x/x^2\) bounds the absolute tail by 0.003538602. The parity sum through the cutoff lies in [0.085204314068875870, 0.085204314069272122]. These give the strict claimed interval. Since log \(\kappa_n=(1-D_n)/2-\log2\), the ratio of conditional geometric means is \(e^{-\Delta/2}\), between 0.956 and 0.961.

### Exact interval replay (JavaScript)

The modular loops are integer exact at this cutoff. Fixed-point log bounds range-reduce p into [1,2), then use 24 terms of \(2\operatorname{atanh} z\) with \(0\le z\le1/3\). The omitted log tail is below one fixed-point unit; floor rounding costs at most one unit per term. The remaining positive-symbol reciprocal tail beyond \(j=12\) is at most \(5/(p^{12}(p-1))\).

~~~js
const B=10n**18n,P=15000,J=24,Q=12,ceil=(a,b)=>(a+b-1n)/b;
function logNear(r,s){
 let a=r,b=s,S=0n;
 for(let j=0;j<J;j++){S+=2n*B*a/(b*BigInt(2*j+1));a*=r*r;b*=s*s;}
 return [S,S+BigInt(J+1)];
}
const L2=logNear(1n,3n);
function logInt(p){
 let a=1,k=0;while(2*a<=p){a*=2;k++;}
 const [l,u]=logNear(BigInt(p-a),BigInt(p+a));
 return[l+BigInt(k)*L2[0],u+BigInt(k)*L2[1]];
}
function scale(lo,hi,a,d){
 if(a<0n){[lo,hi]=[-hi,-lo];a=-a;}
 const floor=x=>x>=0n?x/d:-ceil(-x,d);
 return [floor(a*lo),-floor(-a*hi)];
}
function product(lo,hi,L,U){
 const q=[lo*L,lo*U,hi*L,hi*U].sort((a,b)=>a<b?-1:a>b?1:0);
 return scale(q[0],q[3],1n,B);
}
const comp=new Uint8Array(P+1);let totalL=0n,totalU=0n,steps=0,active=0;
for(let p=2;p<=P;p++)if(!comp[p]){
 for(let i=p*p;i<=P;i+=p)comp[i]=1;
 if(p===2)continue;
 let odd=p-1,c=0;while(odd%2===0){odd/=2;c++;}if(c%2)c++;
 const power=new Uint16Array(p-1),sq=new Uint8Array(p);let a=1;
 for(let x=0;x<p-1;x++){power[x]=a;a=2*a%p;}
 for(let x=1;x<p;x++)sq[x*x%p]=1;
 let start=2**c%(p-1),e=start,step=0,d=0;
 do{
  const r=(power[e]+1)%p;if(!r)throw Error("periodic factor");
  d+=(step%2?-1:1)*sq[r];step++;e=2*e%(p-1);
 }while(e!==start||step%2);
 steps+=step;if(!d)continue;active++;if(p<5)throw Error("p=3");
 const q=BigInt(p);let l=0n,u=0n;
 for(let j=1;j<=Q;j++){
  let v=(q-3n)*q**BigInt(j-1)/2n+2n;
  for(let t=1;2*t<j;t++)v+=(q-1n)*q**BigInt(j-2*t-1);
  l+=B/v;u+=ceil(B,v);
 }
 u+=ceil(5n*B,q**BigInt(Q)*(q-1n));
 const b=(q-1n)**2n,w=2n*q*B;l-=ceil(w,b);u-=w/b;
 let [L,U]=logInt(p);[l,u]=product(l,u,L,U);
 [l,u]=scale(l,u,BigInt(d),BigInt(step/2));
 totalL+=l;totalU+=u;
}
const tail=ceil(5n*(logInt(P)[1]+B),BigInt(P));
if(steps!==1012120||active!==1041
  ||totalL!==85204314068875870n||totalU!==85204314069272122n
  ||totalL-tail<=816n*B/10000n||totalU+tail>=888n*B/10000n)
 throw Error("interval audit");
console.log({steps,active,totalL,totalU,tail});
~~~

Archive mechanisms: the [adversarial strip buffer](https://github.com/eliottcassidy2000/math/commit/20cd3302db4f8d5021d95213163993abceac6340) suggested separating an initial segment from an exact eventual state law; the [uniform Fermat index screen](https://github.com/eliottcassidy2000/math/commit/ccf777dc73abbc012fdbca805028097f7e40941a) gets periodicity by zeroing the 2-primary exponent; the [marked Frobenius phase census](https://github.com/eliottcassidy2000/math/commit/453ec91bc1fe96841eda915ae41fb3dd85401f67) suggested retaining the joint phase measure rather than multiplying one-point statistics. The parity comparison needs only marginals, unlike higher moments of the limiting law.
