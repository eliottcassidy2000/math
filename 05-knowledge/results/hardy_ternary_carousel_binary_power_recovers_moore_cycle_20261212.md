# A power of a binary carousel matrix recovers its directed Moore cycle

The [27-clock note](https://github.com/eliottcassidy2000/math/blob/4856645a84e8ae972f9adb802b08cde938714842/05-knowledge/results/hardy_collatz27_catalan_cyclic_torsion_moore_binary_clocks_20261212.md) found that the regular cyclic tournament on 27 vertices has binary matrix order 13,797, whereas Paley(27) has order three. [Riemann's common-neighbor test](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/riemann_collatz_27_pythagorean_elliptic_moore_dictionary_20261212.md) recovers the directed Moore successor by testing pair counts. Here it is instead an explicit power of the adjacency matrix itself.

Let n=3^k with k≥1, h=(n−1)/2, L=3^(k−1), and let P be the forward shift on Z/n. Over F₂ set T=P+⋯+P^h, the binary adjacency of the carousel tournament (use the same row convention as P). On the mean-zero subspace,

    T^(2^L−1) = P^h.

For k odd this holds on the whole space, and for k even the left side on the full space is P^h+J where J is all ones. Since h≡−1/2 mod n, it follows that ((T^{2^L−1})^{n−2}=P) on the mean-zero space, and on the whole space for k odd. In particular at 27,
     
    T^511=P^13,        T^12775=P.
     
Thus a Boolean matrix power recovers the actual directed degree-two Moore cycle, without a coordinate sort or a comparison of rows. If the cycle was identified with the Catalan curve subgroup as in the earlier note, this recovers translation by the marked generator, with the same local forward-step convention.

## Frobenius explains the exponent

The roots λ of X^n−1 are simple. For λ≠1 put y=λ^((n+1)/2), so y²=λ and λ^h=y⁻¹. At that mode,
     
    T(λ)=λ(1+λ^h)/(1+λ)=y/(1+y).
     
The exact identity v₃(2^(3^(k−1))+1)=k follows by repeatedly factoring a³+1. Thus y^{2^L}=y⁻¹. If z=y/(1+y), then z^{2^L}=1/(1+y)=1+z. Dividing by z gives z^{2^L−1}=y⁻¹=λ^h. The constant vector contributes eigenvalue h modulo two for T and eigenvalue one for P. Since n is odd, the constant projection over F₂ is exactly J. This proves all the formulas including the even-k qualification (T is singular on constants in that case).

In particular the order on the mean-zero space has exact 3-part n and divides n(2^L−1). The factor coprime to 3 is the least common multiple of the orders of the mode norms z^{2^L+1}=y/(1+y)² in F_(2^L). This expresses the residual order without assuming those norms are primitive. The exact orders at sizes 3,9,27,81 are 3,63,13,797,10,871,635,887; in these four examples the norm part is as large as possible.

By contrast, for Paley(q) with q=3^k and k odd the integer two-walk identity A²=((q−3)/4)A+((q+1)/4)Aᵀ gives A²=Aᵀ over F₂, hence A³=I. For q≥27 neither A nor A² is a permutation matrix (their rows have (q−1)/2 ones). Their powers therefore cannot recover a nontrivial shift by this method. This does not say other matrix statistics cannot recover the Paley affine lines.

## Replay

Use cyclic bit polynomials and test the upper bound and each prime divisor. Factorizations used are 2³−1=7, 2⁹−1=7·73, and 2²⁷−1=7·73·262657. Prime factors are checked by trial division in the replay.

```js
function cert(n, primes){
 const bit=BigInt(n),mask=(1n<<bit)-1n, J=mask,k=(n-1)/2;
 const T=(1n<<BigInt(k+1))-2n, goal=k%2?1n:1n^J;
 function mul(a,b){
  let z=0n;for(let i=0;i<n;i++)if(b>>BigInt(i)&1n)z^=(a<<BigInt(i)&mask)|(a>>BigInt(n-i));return z;
 }
 function pow(a,b){let x=1n;for(;b;b>>=1n){if(b&1n)x=mul(a,x);a=mul(a,a);}return x;}
 let L=n/3, q=1n<<BigInt(L),d=BigInt(n)*(q-1n);
 const S=1n<<BigInt(k);
 if(pow(T,q-1n)!==(k%2?S:S^J))throw Error('inverse Frobenius identity');
 if(pow(T,d)!==goal)throw Error("upper bound");
 for(const p of primes)while(d%p===0n&&pow(T,d/p)===goal)d/=p;
 return [n,L,String(d),String(d/BigInt(n)),primes.filter(p=>d%p===0n).map(p=>[String(p),String(pow(T,d/p))])];
}
const prime=p=>{for(let d=2n;d*d<=p;d++)if(p%d===0n)return false;return p>1n;};
const specs=[[3,[3n]],[9,[3n,7n]],[27,[3n,7n,73n]],[81,[3n,7n,73n,262657n]]];
for(const [n,ps] of specs){
 let e=BigInt(n)*((1n<<BigInt(n/3))-1n);
 for(const p of ps){if(!prime(p))throw Error('nonprime');while(e%p===0n)e/=p;}
 if(e!==1n)throw Error('missing factor');
}
console.log(specs.map(([n,ps])=>cert(n,ps)));
```
