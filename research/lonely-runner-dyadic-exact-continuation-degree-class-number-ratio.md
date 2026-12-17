# The exact degree is three from N=64 onward: a cyclotomic class-number ratio

For the physical quarter-band on a dyadic grid N≥16, the minimum degree of continuation reads needed to span the integer phase lattice is **two at N=16,32 and three at every N≥64**. The upper bound is [the all-scale cubic theorem](https://github.com/eliottcassidy2000/math/blob/eb9e80bedfd451296088ce2ffe3105d99b1feb2f/research/lonely-runner-dyadic-cubic-continuation-all-scales.md). The missing lower bound has a number-field explanation: the normalized pivot determinant is exactly the relative class-number ratio of consecutive 2-power cyclotomic fields.

## Dictionary: quarter-band signs are primitive odd special values

Let n=N/4, m=N/8, c=1+N/4 and let f(a)=+1 on the middle half, −1 outside. Let χ be a primitive even Dirichlet character modulo N. The numbers a≡1 mod 4 are the representatives 5^i, 0≤i<n; by antiperiodicity the sign sum over those representatives is twice F(χ(5)), for the sign polynomial F of length m. Let χ₄ be the odd character modulo 4, and put ψ=χχ₄. This gives a bijection from primitive even to primitive odd characters modulo N, since χ₄ is trivial on the kernel of reduction from N to N/2.

On a≡1 mod 4 multiplication by c adds N/4 modulo N. Thus f(a) is −sign(sin(2πca/N)), and changing variables contributes the factor −χ(c)^−1. On these representatives ψ=χ. The product of sine sign and ψ is unchanged by negation, so the sum on these representatives is half the sum over all odd residues; equivalently it is Σ_(0<b<N/2) ψ(b). Pairing b with b+N/2 and using ψ(b+N/2)=−ψ(b) in the standard formula L(0,ψ)=−Σ_b bψ(b)/N gives

    F(χ(5)) = −χ(c)^−1 L(0,ψ).

The determinant is the norm of these values, divided by 2^(m−1). By the [relative class-number formula, Washington §4](https://link.springer.com/book/10.1007/978-1-4612-1934-7), the Hasse unit index is one in these prime-power fields and the roots-of-unity number doubles in passing from N/2 to N. All imprimitive factors cancel. Therefore

    |det D_N| = h^−(Q(ζ_N)) / h^−(Q(ζ_(N/2))).

The first jumps are 17, 21121, 29102880226241. The odd-prime defects of degree two are exactly the prime divisors of this ratio. In fact, if p divides the odd determinant, then a primitive odd Fourier index is missing. Two odd indices sum to an even index, so degree two cannot supply the missing odd index. Conversely if the ratio is a unit all odd characteristics have all odd modes and hence all even modes by pairing; characteristic two is settled by the pivot bank.

## Certify a nonunit at every N≥64

For N≥2^20, all primitive odd ψ are nonquadratic (their value at 5 has order N/4). The functional equation gives |L(0,ψ)|=√N·|L(1,bar ψ)|/π. The explicit [Mossinghoff–Starichkova–Trudgian lower bound](https://arxiv.org/abs/2107.09230) implies |L(1,bar ψ)|>1/(10 log N). At N=2^20 we have √N>20π log N (use π<22/7 and log 2<7/10), and √N/log N increases thereafter. Thus every individual |L(0,ψ)|>2, proving the normalized determinant is greater than one throughout the infinite tail.

For 64≤N≤2^19 evaluate the same normalized norm modulo the prime 786433 by a twisted radix-two transform. It contains the primitive n-th roots for all these n. The normalized norm residues below are never 0 or ±1 from N=64 onward. The two small exact determinants are units; degree one fails already over Q because singletons and the constant have no nonconstant even Fourier mode.

```js
const norm=(N)=>{
const p=786433;const pow=(a,k)=>{let z=1;while(k){if(k&1)z=z*a%p;a=a*a%p;k=Math.floor(k/2)}return z};
let g=2;while(pow(g,(p-1)/2)===1||pow(g,(p-1)/3)===1)g++;
const m=N/8,t=pow(g,(p-1)/(2*m));if(pow(t,m)!==p-1)throw Error("root");
const A=[];for(let x=1,z=1,i=0;i<m;i++,x=x*5%N,z=z*t%p)A.push(Math.min(x,N-x)>N/4?z:(p-z)%p);
for(let i=1,j=0;i<m;i++){let k=m>>1;for(;j&k;k>>=1)j^=k;j^=k;if(i<j)[A[i],A[j]]=[A[j],A[i]];}
for(let len=2;len<=m;len*=2){const w=pow(t,2*m/len);for(let i=0;i<m;i+=len)for(let z=1,j=0;j<len/2;j++,z=z*w%p){const x=A[i+j],y=A[i+j+len/2]*z%p;A[i+j]=(x+y)%p;A[i+j+len/2]=(x-y+p)%p;}}
let result=pow((p+1)/2,m-1);for(const x of A)result=result*x%p;
return result;
};
const p=786433;
for(let f=2;f*f<=p;f++)if(p%f===0)throw Error("modulus");
const R=[];for(let N=16;N<=524288;N*=2)R.push(norm(N));
if(R.join()!=="1,1,17,21121,643167,258385,399552,245248,658341,370364,144257,546277,227852,219913,89397,388803")throw Error("NTT replay");
if(R.slice(2).some(x=>x===0||x===1||x===p-1))throw Error("nonunit");
```

This identifies where the arithmetic obstruction comes from and settles the full-bank continuation degree for every dyadic scale. It neither constructs a universal unimodular square bank nor proves Lonely Runner itself.
