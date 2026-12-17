# One oriented norm reads the A5 order-five class in the original quintic

The [Dedekind-only bank](https://github.com/eliottcassidy2000/math/blob/c6c05f540bab2bff4035b6f216c85534519adb6d/research/erh-rational-frobenius-hard-windows-dedekind-only-and-a5-minimum.md) necessarily pools the two A5 order-five classes. For an oriented monic integral A5 quintic, one additional *finite-field norm inside the quintic* gives the signed class at every good irreducible prime. This does not require building a global degree-12 or degree-60 field, and does not strengthen the analytic error or decide the critical endpoint sign.

Fix a rational square root D of the polynomial discriminant. It names the global orientation: a root ordering is positive if its Vandermonde equals D. For an odd p not dividing the discriminant at which f is irreducible, set A=F_p[X]/(f), θ=X mod f. Then the sign that separates the two classes is
```
σ_p = − Norm_(A/F_p)((θ^p−θ)(θ^(p²)−θ)) / (D mod p)   ∈ {+1,−1}.
```
The norm can be evaluated as a single resultant or multiplication determinant in the degree-five quotient algebra. The sign depends on the globally fixed orientation, not a choice of θ among the five roots.

## Proof

Put α_i=θ^(p^i) for i=0,…,4. Arithmetic Frobenius in this order is the standard five-cycle. Its two A5 conjugacy classes correspond exactly to even versus odd conjugating permutations from a globally positive frame, because the S5 centralizer of a five-cycle is its even cyclic subgroup. Cyclically shifting the starting α_i is even. The Vandermonde Δ=∏_(i<j)(α_j−α_i) thus gives the desired orientation by comparing Δ to D mod p. The product of directed differences α_(i+1)−α_i and α_(i+2)−α_i over all i uses each unordered pair exactly once; relative to increasing indices the wrapped steps have exactly 1+2=3 minus signs. Therefore the product is −Δ and is precisely the displayed norm. A globally different reduction prime changes the global root labels by an even permutation, so the result stays fixed. Choosing −D instead of D swaps the two names everywhere.

This works for every odd degree n=2m+1 with G contained in A_n, on irreducible primes, with all the steps d=1,…,m in one product before taking the norm. The sign correction is (−1)^(m(m+1)/2). The centralizer of a full odd cycle is even, so this identifies its A_n orientation; for a proper subgroup of A_n it need not distinguish every finer conjugacy class. It does not apply at p=2 because the sign collapses in the residue field.

## Exact A5 example

The polynomial X^5+20X+16 has discriminant 32000² by the trinomial discriminant formula. Modulo 3 it has no root and X^(3^5)=X in the quotient, proving irreducibility there. Modulo 7 it has exactly two roots (4 and 5), so its other factor has degree three. Thus its Galois group lies in A5 and contains elements of orders five and three; no proper subgroup of A5 has order divisible by 15, so it is A5. With D=32000, primes 3 and 19 give the negative sign, and 31 and 47 the positive sign. All four have identical ordinary quintic splitting, the irreducible type.

This is a concrete arithmetic mark for the [signed contrast of the two named windows](https://github.com/eliottcassidy2000/math/blob/7b03b4c12b14199fd9fed61898d85b3c0c97a400/research/erh-prime-order-generator-band-obstruction-and-a5-pooling.md): the difference of their reciprocal masses is Σ σ_p/p over the pooled primes. In the [ramified Frobenius atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/ramified-frobenius/README.md) terminology, the frame supplies a mark ordinary splitting discards. One binary sign is necessary and sufficient after the irreducible type is known; adding more ordinary resolvent splitting types cannot recover it.

## Integer replay

```js

const prime=p=>p>=2&&!Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).some(q=>p%q===0);
const list=[];
for(let p=3;p<=250;p++)if(prime(p)&&32000%p){
 const mod=x=>(x%p+p)%p,x=[0,1,0,0,0],one=[1,0,0,0,0];
 function mul(a,b){const t=Array(9).fill(0);for(let i=0;i<5;i++)for(let j=0;j<5;j++)t[i+j]=mod(t[i+j]+a[i]*b[j]);
 for(let i=8;i>=5;i--){t[i-4]=mod(t[i-4]-20*t[i]);t[i-5]=mod(t[i-5]-16*t[i]);}return t.slice(0,5);}
 function pow(a,n){let y=one;for(;n;n>>=1n,a=mul(a,a))if(n&1n)y=mul(y,a);return y;}
 const roots=Array.from({length:p},(_,i)=>i).filter(i=>mod(i**5+20*i+16)===0);
 if(roots.length===2)list.push([p,"3-cycle",roots]);
 const P=BigInt(p);
 if(roots.length||pow(x,P**5n).some((v,i)=>v!==x[i]))continue;
 const sub=(a,b)=>a.map((v,i)=>mod(v-b[i]));
 const N=pow(mul(sub(pow(x,P),x),sub(pow(x,P**2n),x)),(P**5n-1n)/(P-1n));
 const D=mod(-N[0]);
 if(N.slice(1).some(Boolean)||mod(D*D-32000**2))throw Error(p);
 list.push([p,D,D===mod(32000)?"+":"−"]);
}
for(const row of [[3,1,"−"],[7,"3-cycle",[4,5]],[19,15,"−"],[31,8,"+"],[47,40,"+"]])
 if(!list.some(r=>JSON.stringify(r)===JSON.stringify(row)))throw Error(JSON.stringify(row));
console.log(list.length);
```
