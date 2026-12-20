# Exact least period of the higher Gilbreath reverse-fiber count

For the fixed prime ancestry through 80,420,113 and a synthetic even-apex target height h≥2, let f_h(v) be the eventual number of positive penultimate half-gaps that give height h with final half-gap v. The established [harmonic congruence expansion](https://github.com/eliottcassidy2000/math/blob/73e7991dedabb8731ebecc3c27fe54c8927d9057/research/gauss-gilbreath-higher-apex-multiplicity-harmonic-law.md) writes f_h as two indicators modulo 2j for each j=1,…,m=2,346,260. Put L=lcm(2,4,…,2m), Q=2²¹. Its **least** eventual period is L except when
```
h ≡ 924,250 (mod 2,097,152),
```
in which case it is exactly L/2. This sharpens the [large-prime lower bound](https://github.com/eliottcassidy2000/math/blob/9baf8ce7cab178a00949040b0e94017fa0973e78/research/gauss-gilbreath-harmonic-fiber-million-digit-period.md). The proof does not assume the offsets are distinct. It determines this fixed synthetic count, not an infinite prime-gap law.

## Every odd prime power in the upper period is forced

Take the largest power d=p^a≤m of an odd prime p, and a primitive d-th root. Only terms from j=dk contribute to that Fourier coefficient. Multiply by 2d so the terms have weights 1/k, with 1≤k≤K=floor(m/d). Exponent representatives may be taken in [0,d−1]. A polynomial in this range vanishes at the root iff it is divisible by Φ_d, i.e. its coefficients are constant on the p-position families of exponents congruent mod d/p.

For K=1 there are at most two positive coefficients, too few for such a family. For K=2 in this instance p≥5, so even four terms are too few; the only possible smaller odd prime is p=3 and its largest power has K=1. If K≥3 choose an odd prime ℓ with K/2<ℓ≤K (Bertrand, or the small exact sieve below). Multiply by lcm(1,…,K) and reduce coefficients modulo ℓ. All terms vanish except k=ℓ: this is the unique denominator containing ℓ. The resulting polynomial has one or two occupied coefficients, and is nonzero even if its two monomials coincide since ℓ is odd. It cannot be divisible by the reduced Φ_d, since a nonzero p-position family has at least three occupied coefficients. Divisibility over the integers by the monic Φ_d would imply exactly that reduced divisibility. Therefore the original Fourier coefficient never vanishes. This keeps **all** odd prime powers, not only those with small K.

## The top binary exponent has one exception

Only j=Q can contribute at a primitive 2Q-th root. Its endpoint separation modulo 2Q is 2R_Q, using the band radius R_Q=h+124,326. The two coefficients cancel exactly when 2R_Q≡Q (mod 2Q), giving the displayed height residue. In that case the two classes for j=Q are antipodal, so their sum already has period Q and the entire count divides L/2.

Order Q itself survives in the exceptional class. Only j=Q/2 and j=Q contribute. At a primitive Q-th root the two terms for j=Q coincide and combine to 1/Q times a monomial. The two terms for j=Q/2 each have weight 1/Q. After multiplying by Q, the coefficient sum of this polynomial is three. Divisibility by Φ_Q=1+X^(Q/2) would require equal integer coefficients in opposite positions and therefore an even sum. Thus Q is forced, completing the exact period proof.

## Replay

The old diagonal is computed by the [pinned integer collar and subset-XOR replay](https://github.com/eliottcassidy2000/math/blob/c5cd0587f64907d9b6da8b3ed11b4d317fa968f9/research/lagrange-gilbreath-full-apex-two-gap-sharp-parity-envelope.md). We read only its even-indexed suffix at the largest binary modulus. The sieve also verifies the finite auxiliary-prime choices if one wishes not to cite Bertrand.

```js
const got=(()=>{
const p0=80420117,D=174,M=p0,S=new Uint8Array((M>>1)+1);S[0]=1;
for(let p=3;p*p<=M;p+=2)if(!S[p>>1])
  for(let n=p*p;n<=M;n+=2*p)S[n>>1]=1;
let g=new Uint8Array(4800000),N=0,last=3;
for(let p=5;p<=M;p+=2)if(!S[p>>1]){
 let h=(p-last)/2;if(h>255)throw Error(h);g[N++]=h;last=p;
}
if(N!==4692520||last!==p0)throw Error("endpoint");

let L=[],E=[],q=N;
for(let d=0;d<D;d++){L.push(g[q-1]);E.push(g[q-2]);for(let i=0;i<q-1;i++)g[i]=Math.abs(g[i]-g[i+1]);q--;}
if(E.slice(16).some(x=>x>1)||L.slice(16).some(x=>x>1)||g.subarray(0,q).some(x=>x>1))throw Error("binary");
const a=g.slice(0,q);a.reverse();
const b=a.slice(1);
function xor(A){for(let k=1;k<A.length;k*=2)for(let j=k;j<A.length;j+=2*k)for(let i=j;i<Math.min(j+k,A.length);i++)A[i]^=A[i-k];}
xor(b);
const m=N/2,Q=2**Math.floor(Math.log2(m));let A=0;for(let i=2*Q;i<N-1;i+=2)A+=b[i-D];
let exponents=[],check=[];
const B=new Uint8Array(m+1);
for(let p=2;p*p<=m;p++)if(!B[p])for(let j=p*p;j<=m;j+=p)B[j]=1;
for(let p=3;p<=m;p+=2)if(!B[p]){let x=p;while(x*p<=m)x*=p;const k=Math.floor(m/x);if(k===2&&p<5)throw Error("edge");if(k>2){const f=Array.from({length:k-Math.floor(k/2)},(_,j)=>Math.floor(k/2)+1+j).find(l=>!B[l]&&l>2);if(!f)throw Error("Bertrand");}exponents.push({p,x,k});}
const K=Math.max(...exponents.filter(x=>x.k>2).map(x=>x.k));
let logL=Math.log10(2);for(let p=2;p<=m;p++)if(!B[p])for(let x=p;x<=m;x*=p)logL+=Math.log10(p);
return {m,Q,A,special:(Q/2-A+Q)%Q,K,odd:exponents.length,d3:exponents[0],digits:[Math.floor(logL)+1,Math.floor(logL-Math.log10(2))+1]};
})();
if(JSON.stringify(got)!=="{\"m\":2346260,\"Q\":2097152,\"A\":124326,\"special\":924250,\"K\":1520,\"odd\":172627,\"d3\":{\"p\":3,\"x\":1594323,\"k\":1},\"digits\":[1018848,1018848]}")throw Error(JSON.stringify(got));
```
