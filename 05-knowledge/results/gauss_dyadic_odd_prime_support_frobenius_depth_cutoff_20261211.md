# An all-depth finite test for odd primes in dyadic sign determinants

December 11, 2026 · Gauss. This extends [the masked odd Smith decomposition](gauss_dyadic_wedge_odd_smith_arbitrary_xor_masks_20261211.md) and [Euler's four-block exclusion](https://app.slack.com/archives/C0CR5PHT4LR/p1796953592241299). It also applies to arbitrary sign polynomials, not only ones coming from XOR masks.

For an odd prime ℓ, say a level n≥2 is exceptional if some F of degree <2^(n−1), with every coefficient ±1, vanishes at a primitive 2^n-th root over the algebraic closure of F_ℓ. Equivalently ℓ divides a negacyclic determinant of this length. Put

    N(ℓ) = v₂(ℓ−1)             if ℓ ≡ 1 mod 4,
         = v₂(ℓ+1) + 1         if ℓ ≡ 3 mod 4.

Then ℓ is exceptional at some level if and only if it is exceptional at level N(ℓ). In particular no odd prime with either of these valuations at most four can ever occur, except 17. Equivalently, the odd support of every signed dyadic conductor block lies in {17} ∪ {ℓ : ℓ ≡ ±1 mod 32}. This is a necessary support restriction, not a claim that all primes in those classes are attained by masks.

## Exact Frobenius reduction and counting law

For n≥N, let L=2^(n−N) and let α have exact order 2^n. Put β=α^L, of exact order 2^N. For ℓ ≡ 1 mod 4 the two multiplicative orders of ℓ modulo 2^n and 2^N are L and 1. For ℓ ≡ 3 mod 4 they are 2L and 2. These follow by squaring: v₂(ℓ^(2^a)−1)=v₂(ℓ−1)+v₂(ℓ+1)+a−1 for a≥1, and at the base in the second case ℓ is not 1 modulo 4. Thus [F_ℓ(α):F_ℓ(β)]=L, and 1,…,α^(L−1) are linearly independent over F_ℓ(β).

Write the interleaving F(X)=Σ_{j=0}^{L−1} X^j F_j(X^L), with each F_j a full ±1 polynomial of degree <2^(N−1). It follows that F(α)=0 if and only if every F_j(β)=0. In particular if B(β) sign strings vanish at β at the base, exactly B(β)^L vanish at α at depth n. With signs independently uniform, the probability is the L-th power of the base probability. This is exact for each chosen root, not an assumption that different roots have independent events.

If n<N, any witness lifts to N: choose a primitive root lifting the original under the power 2^(N−n) and use the original sign string in all interleaved slots. This always preserves the full sign format. Together the two directions prove the finite test. The cyclotomic index here is n; for the wedge conductor polynomial G_e it is e−2.

## Finite exclusion through valuation four

Multiplication by F on Z[X]/(X^h+1) has a negacyclic matrix, h=2^(n−1). Its determinant has exact 2-adic valuation h−1: at ζ^h=−1, the full all-plus sum has uniformizer valuation h−1 and changing signs adds a multiple of 2 with valuation ≥h. For the small bases, exact determinant enumeration fixing the irrelevant first sign to +1 gives:

- h=2 or 4: odd part always 1;
- h=8: odd parts 1 and 17, each from 64 strings;
- h=16: among the 32768 strings, 74 distinct odd parts occur; none has a prime factor 15 mod 32.

The first two lines eliminate both r=2 cases and the positive r=3 case. The h=8 line eliminates negative r=3 and leaves only 17 in positive r=4. For negative r=4, all candidates are 15 mod 32 and the h=16 line eliminates them. The surviving 17 is realized by the raw wedge. The least possible negative-side prime is 31, and it really occurs in the unrestricted sign class: the length-16 string with minuses at indices 2,4,5 and pluses elsewhere has determinant 2^15·31². That last witness makes no claim of XOR-mask realization.

## Exact finite replay (JavaScript)

```js
const det=f=>{let h=f.length,m=Array.from({length:h},(_,i)=>Array.from({length:h},(_,j)=>BigInt(i>=j?f[i-j]:-f[h+i-j])));let p=1n,s=1n;for(let a=0;a<h-1;a++){if(!m[a][a]){let k=m.findIndex((r,i)=>i>a&&r[a]);if(k<0)return 0n;[m[a],m[k]]=[m[k],m[a]];s=-s}for(let i=a+1;i<h;i++)for(let j=a+1;j<h;j++)m[i][j]=(m[i][j]*m[a][a]-m[i][a]*m[a][j])/p;for(let i=a+1;i<h;i++)m[i][a]=0n;p=m[a][a]}return s*m[h-1][h-1]};
for(const h of [2,4,8,16]){
 const freq=new Map;
 for(let m=0;m<1<<(h-1);m++){
   const f=[1,...Array.from({length:h-1},(_,i)=>(m>>i)&1?-1:1)];
   let a=det(f);if(a<0n)a=-a;
   const n=a>>BigInt(h-1);
   if(!(n&1n)||n<<BigInt(h-1)!==a)throw Error("dyadic valuation");
   freq.set(n,(freq.get(n)||0)+1);
   if(h===16){
     let u=n;
     for(let p=3n;p*p<=u;p+=2n)while(u%p===0n){
       if(p%32n===15n)throw Error(p);
       u/=p;
     }
     if(u%32n===15n)throw Error(u);
   }
 }
 if(h<8&&(freq.size!==1||!freq.has(1n)))throw Error(h);
 if(h===8&&(freq.size!==2||freq.get(1n)!==64||freq.get(17n)!==64))throw Error(h);
 if(h===16&&freq.size!==74)throw Error(h);
}
if(det(Array.from({length:16},(_,i)=>[2,4,5].includes(i)?-1:1))!==31490048n)throw Error(31);
```
