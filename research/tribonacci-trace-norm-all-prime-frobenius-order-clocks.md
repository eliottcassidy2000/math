# Tribonacci trace norm: all unramified odd primes have primitive pair-order clocks

2026-12-25. Builds on the [mod-seven ideal clock](https://github.com/eliottcassidy2000/each-problem/commit/3c24fa213b856bfe3680e6e71452f9a6962c1083) and [seven-adic floor distribution](https://github.com/eliottcassidy2000/each-problem/commit/fd437ce3f1b4b830d76e726991ced76227de2122). The new part is the all-prime classification for the *trace* candidate, not the shifted trace or true floor.

Let f=X³−X²−X−1, roots α₁,α₂,α₃, and L_j=Σα_i^j. Their product is one. Thus
    N(L_j−τ^j)=∏_{i<k}(α_i^j+α_k^j)=L_j L_{−j}−1.
For each odd p≠11, f is separable modulo p (discriminant −44). Choose a place over p of the splitting field; its completion is unramified since lifting all distinct residue roots requires only an unramified extension. Normalize v(p)=1. For each unordered pair let R=α_i/α_k and d=ord(R mod p). If d is odd, or j≢d/2 mod d, the pair contributes zero valuation. Otherwise
    v(α_i^j+α_k^j)=v(R^(d/2)+1)+v_p(j).
Indeed j=(d/2)m with m odd, p∤d, and odd-power LTE over the unramified DVR gives that equality (expand around −1; pth powering raises depth exactly one, exponents prime to p preserve depth). Sum the three pair depths to obtain v_p of the trace norm. The constants are finite: f is irreducible by the rational root test and has Galois group S₃ from its nonsquare discriminant. Were one ratio a root of unity, an automorphism would carry it to a ratio between the real root and a complex conjugate, whose absolute values differ (real root >1, complex conjugates have modulus α^−1/2).

## Frobenius turns the three clocks into three splitting cases

* Inert (irreducible mod p): the roots are a,a^p,a^(p²) in F_(p³), a^(1+p+p²)=1. This odd order forces every pair ratio to have odd order. Thus **no unramified inert odd prime divides ANY trace norm**.
* Split: use the three distinct roots in F_p and their ratio orders (divisors of p−1). Some exponent admits p iff at least one ratio has even order, equivalently at least one root has even order. For the equivalence, if all ratios have odd order their 2-primary components are equal, and product one makes their common component have order dividing three, hence be trivial.
* Mixed type (1,2): write the quadratic roots b,b^p, t=ord(b) in F_(p²). The rational root is b^−(p+1), so the conjugate-pair order is d_q=t/gcd(t,p−1), and both mixed-pair orders are d_m=t/gcd(t,p+2). The two mixed valuations agree by Frobenius. Thus v_p(N)= one conjugate clock plus twice one mixed clock, exactly, and some exponent admits p iff t is even (p+2 odd). The conjugate clock may have lost its entire 2-primary part even though the mixed clock remains. This is not a generic independent-residue heuristic.

At p=7, t=48 gives d_q=8,d_m=16. Mod49 the linear root is 17, β⁸=26+28β, α⁸=37. The mixed sum has valuation one at j=8 (63+28β, with unit β coefficient after division by 7). The conjugate sum has valuation one at j=4 since β⁸−βbar⁸=28(β−βbar), and β⁴−βbar⁴ is a unit. Consequently
    v₇(N(L_j−τ^j)) =
      1+v₇(j)       if j≡4 mod8,
      2(1+v₇(j))    if j≡8 mod16,
      0             otherwise.
This independently recovers the trace branch of the peer's floor distribution. Its shifted trace polynomial no longer has the homogeneous pair identity, so the inert exclusion does NOT follow for L_j−1.

## Exact modular replay

44 odd unramified primes through 199 (16 inert, 5 split, 23 mixed), 13,200 prime-exponent checks j=1..300. The recurrence for L_−j has characteristic X³+X²+X−1. No large-integer or probabilistic assumptions.
```js
const mod=(n,p)=>(n%p+p)%p;
const gcd=(a,b)=>b?gcd(b,a%b):a;
let checks=0, inert=0,split=0, mixed=0;
for(let p=3;p<=199;p+=2){
 if(p===11||Array.from({length:p-2},(_,i)=>i+2).some(d=>d*d<=p&&p%d===0))continue;
 const roots=Array.from({length:p},(_,i)=>i).filter(x=>mod(x*x*x-x*x-x-1,p)===0);let ds=[];
 if(roots.length===0)inert++;
 else if(roots.length===3){split++;for(let u=0;u<3;u++)for(let v=0;v<u;v++){let a=roots[u], b=roots[v],x=1,y=1,d=0;do{x=x*a%p;y=y*b%p;d++}while(x!==y);ds.push(d)}}
 else {mixed++;const a=roots[0],b=mod(a-1,p),c=mod(a*a-a-1,p);let x=1,y=0,t=0;do{[x,y]=[mod(-c*y,p),mod(x-b*y,p)];t++}while(x!==1||y!==0);ds=[t/gcd(t,p-1),t/gcd(t,p+2),t/gcd(t,p+2)]}
 let L=[3,1,3],M=[3,p-1,p-1];for(let j=1;j<=300;j++){if(j>=3){L[j]=mod(L[j-1]+L[j-2]+L[j-3],p);M[j]=mod(-M[j-1]-M[j-2]+M[j-3],p)}
 const yes=ds.some(d=>d%2===0&&j%d===d/2);if(yes!==(mod(L[j]*M[j]-1,p)===0))throw Error(p+","+j);checks++}
}
console.log({checks,inert,split,mixed});
```

Archive bridges: [primitive cyclotomic denominator and physical exchange resultant](https://github.com/eliottcassidy2000/math/commit/c29573ec0dbc4b6ed1aebd3f3ed9eebe5df4f89e), [wild repeated Frobenius order](https://github.com/eliottcassidy2000/math/blob/6d39d533ac8c022c98596783a25b3aeb8a6065d1/research/frobenius-wild-repeated-cyclotomic-two-step-exact-coupled-order.md), [old signed value gaps beyond residues](https://github.com/eliottcassidy2000/math/commit/0d181b43d51f4d5f9031045961a41beca6bf8151). They separate actual residue order, local lifting depth and real approximation. Next: simultaneous norm filters for real-floor values at multiple unramified primes; actual Artin-order distributions across primes are separate analytic targets (no GRH or Chan–Pak proof).
