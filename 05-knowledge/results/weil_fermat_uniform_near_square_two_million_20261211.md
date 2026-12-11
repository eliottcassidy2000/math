# A uniform two-million-slot near-square exclusion for Fermat numbers

For every n≥6, **no factor pair of F_n=2^(2^n)+1 occurs in the first 2,000,001 allowed-center slots** of the Lucas-compressed difference-of-squares search. This certifies the parameter window 0≤k≤2,000,000 simultaneously over all those indices, not just a sweep of a finite list of Fermat numbers. It is not a new prime, factor, or compositeness proof. The [earlier conic sieve](https://github.com/eliottcassidy2000/math/commit/6a840dbc8be8966d173201d39b68a8afef8aa6d0) supplied the center coordinate and full-period local counts; the new step is a second periodic screen in the **Fermat index** n, plus an exact unrestricted dyadic square count.

## Compress the center, then separate the two periodic variables

Let H=2^(n−1), a=2^H, M=2^(n+2), C=M²/2. Write u v=F_n with u≤v. By the classical [Lucas factor condition](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/fermat-numbers-and-factors.pdf) all divisors are 1 modulo M. The expansion of uv modulo M² gives u+v≡2 mod M², and M divides (v−u)/2. Since C divides a for n≥5 and the center is at least a+1, we may write
```
(u+v)/2 = a+1+Ck,        (v−u)/2 = M B,       k≥0,
B² = A+(a+1)k+(M²/4)k², A=2a/M².
```
The common valuation of the two factors minus one and the sum carry also follow from [Křížek–Chleboun](https://dml.cz/handle/10338.dmlcz/126115); the arithmetic here concerns which center slots can survive. k=0 is impossible because A=2^(H−2n−3) has odd exponent. For k>0 with v₂(k)+3≤H−2n−3, the square condition is possible 2-adically only if v₂(k) is even and the odd part of k is 1 modulo 8: B² agrees with k modulo 2^(v₂(k)+3). For n≥8 this applies throughout the certified window. Additionally modulo 3, the center must be 0 (since F_n≡2), giving k≡2 mod 3.

As a separate valuation read on a nontrivial pair, let t=v₂(u−1)=v₂(v−1). The equal valuations follow because otherwise v₂(uv−1) would be their smaller valuation, below 2H. Also 2t<2H by comparing (1+2^t)² with F_n. Thus v₂(u+v−2)=2t, and whenever H>2n+3+v₂(k) the center formula gives precisely t=n+2+v₂(k)/2.

For an odd prime p, test whether (a+1+Ck)²−F_n is a square modulo p (including zero). This is the same test as for B² since M is a unit. Put o=ord_p(2), o=2^e d with d odd and ord_1(2)=1. When n≥e+1, the exponent 2^(n−1) modulo o has zero 2-part and its remaining part repeats with period ord_d(2). The simultaneous test on a and C=2^(2n+3) therefore depends only on n modulo lcm(o,ord_d(2)). Notice that a previously factoring prime can be a strong screen at a *later* index, when the dyadic part of its exponent has changed. This bypasses the huge CRT period in k: first sieve the bounded k-window at each small n-period, then lift only the surviving (n-residue,k) pairs when adding primes.

## The uniform finite certificate

The first fifteen primes have joint n-period 480. Sieve k≤2,000,000 first by the initial five primes and the dyadic condition, and then by the other ten. Of 2,461,184 pairs passing the first stage, 2,540 survive the complete base list. The next fifteen tests, refining the index period only when necessary, leave **zero** pairs at period 40,320. Every order, prime, transient cutoff, and retained square predicate is computed in the replay below. Its final common periodic cutoff is n≥8. At n=6,7 the same prime masks evaluated at the literal indices and an exact dyadic residue screen leave no pairs. At n=5 the replay retains exactly the known pair 641·6700417 at k=401 and the trivial pair at k=262136. That true k=401 control is why treating a modular survivor at one index as spurious would not be valid.

For n≥6 any true factor pair thus has |v−u|>2M sqrt(2,000,000 a). The small factor obeys, with η=1+C·2,000,001,
```
a−u ≥ sqrt(2aη+η²−1)−η
     = (sqrt(2,000,001)+o(1)) M sqrt(a)  as n→∞
```
where the asymptotic is for the displayed lower bound. The monotonicity in η follows because a+η>sqrt(2aη+η²−1). This is a certified near-square exclusion only; the window is still tiny relative to the full factor-search range.

## Exact local proportions, independent of the finite certificate

The polynomial in B² is a permutation on k modulo any 2^h: the difference at k and l is (k−l) times an odd integer. The number of surviving k classes is therefore exactly the number of squares modulo 2^h. Counting the nonzero square classes by their even valuations gives (2^h+8)/6 for even h≥2 and (2^h+10)/6 for odd h≥1. The limiting local fraction is 1/6, not 1/2.

For an odd p not dividing F_n the polynomial in B² has square leading coefficient and discriminant F_n. Its character sum over k is −1, and it has 1+χ_p(F_n) zeros, so exactly (p+χ_p(F_n))/2 k classes survive. For example the character sum follows by counting the pairs with y²=x²−F_n by the two nonzero factors x−y and x+y. If p divides F_n every k survives, as the polynomial is a square modulo p. These fractions multiply exactly over a full CRT period; they are not a heuristic for the bounded k-window above.

## Exact replay (Node.js)

All modular products in the period screen are below 2^53, even at p=6700417. The transient polynomial and integer square root use BigInt. No known factorization table is needed as input.

```js
const P=[3,5,7,11,13,17,31,41,61,151,241,331,1321,257,65537];
const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a/gcd(a,b)*b;
const pow=(a,b,p)=>{let x=1%p;for(;b;b=Math.floor(b/2),a=a*a%p)if(b&1)x=x*a%p;return x;};
function ord(p){if(p===1)return 1;for(let j=1,x=2%p;;j++,x=2*x%p)if(x===1)return j;}
const data=P.map(p=>{const o=ord(p);let d=o,v=0;while(d%2===0){v++;d/=2;}
 const square=new Uint8Array(p);for(let x=0;x<p;x++)square[x*x%p]=1;
 return{p,o,v,l:lcm(o,ord(d)),square};});
const L=data.reduce((a,b)=>lcm(a,b.l),1),cut=7;
function mask(n,{p,o,square}){
 const a=pow(2,pow(2,n-1,o),p),C=pow(2,2*n+3,p),F=(a*a+1)%p,R=new Uint8Array(p);
 for(let k=0,x=(a+1)%p;k<p;k++,x=(x+C)%p)R[k]=square[(x*x-F+p)%p];
 return R;
}
function qual(k){let v=0;while(k%2===0){k/=2;v++;}return v%2===0&&k%8===1;}
function test(K){
  const counts=new Map, all=[];let best=K+1, tested=0;
  for(let u=0;u<L;u++){
    const n=cut+(u-cut%L+L)%L, T=data.map(d=>mask(n,d));
    const stride=P.slice(0,5).reduce((a,b)=>a*b,1), cells=[];
    for(let r=0;r<stride;r++)if(P.slice(0,5).every((p,i)=>T[i][r%p]))cells.push(r);
    for(let base=0;base<=K;base+=stride)for(const r of cells){
      const k=base+r;if(!k||k>K||!qual(k))continue;tested++;
      let ok=true;for(let i=5;i<P.length;i++)if(!T[i][k%P[i]]){ok=false;break;}
      if(ok){counts.set(k,(counts.get(k)??0)+1);all.push([u,k]);best=Math.min(best,k);}
    }
  }
  return{K,L,cut,best,tested,hist:[...counts].sort((x,y)=>x[0]-y[0]),all};
}const extra=[6700417,641,274177,19,631,73,37,109,181,433,3361,2521,5419,1009,1429];
function local(n,p){const o=ord(p),a=pow(2,pow(2,n-1,o),p),C=pow(2,2*n+3,p);return [p,(a+1)%p,C,(a*a+1)%p];}
function allowed([p,a,C,F],k){const x=(a+C*(k%p))%p,z=(x*x-F+p)%p;return z===0||pow(z,(p-1)/2,p)===1;}
function isqrt(x){if(x<2n)return x;let t=1n<<BigInt(Math.ceil(x.toString(2).length/2));for(;;){let z=(t+x/t)>>1n;if(z>=t)return t;t=z;}}
function transient(n,K){
 const a=1n<<BigInt(2**(n-1)),M=1n<<BigInt(n+2),A=2n*a/(M*M),H=M*M/4n;
 const data=[...P,...extra].filter(p=>p!==3).map(p=>local(n,p));
 const c0=data.slice(0,5).map(d=>Uint8Array.from({length:d[0]},(_,k)=>+allowed(d,k)));
 const B=2048n,sq=new Uint8Array(Number(B));for(let k=0;k<sq.length;k++)sq[k*k%sq.length]=1;
 const out=[];let witnesses=0;
 for(let k=2;k<=K;k+=3){
   if(!c0.every((T,i)=>T[k%data[i][0]]))continue;
   const z=BigInt(k),r=A+(a+1n)*z+H*z*z;
   if(!sq[Number(r%B)]||!data.slice(5).every(d=>allowed(d,k)))continue;
   witnesses++;let b=isqrt(r);if(b*b===r)out.push([k,String(b)]);
 }
 return [n,witnesses,out];
}
function tail(rows,L){
 let all=rows, log=[];
 for(const p of extra){
   const o=ord(p);let d=o,v=0;while(d%2===0){d/=2;v++;}
   if(v+1>8)throw Error("nonperiodic prime at n=8");
   const l=lcm(o,ord(d)),N=lcm(L,l),cache=new Map(),ys=[];
   for(const [u,k] of all)for(let r=u;r<N;r+=L){
     const n=8+(r-8%N+N)%N,j=r%l;
     if(!cache.has(j))cache.set(j,local(n,p));
     if(allowed(cache.get(j),k))ys.push([r,k]);
   }
   log.push([p,N,ys.length]);L=N;all=ys;
 }
 return {L,all,log};
}
const primes=[...P,...extra];
for(const p of primes)for(let q=2;q*q<=p;q++)if(p%q===0)throw Error("not prime");
const K=2000000, b=test(K), f=tail(b.all,b.L);
const s=[5,6,7].map(n=>transient(n,K));
if(b.L!==480||b.all.length!==2540||b.tested!==2461184||f.L!==40320||f.all.length)throw Error("period screen");
if(JSON.stringify(s)!==JSON.stringify([[5,2,[[401,"26171"],[262136,"16777216"]]],[6,0,[]],[7,0,[]]]))throw Error("transient");
console.log({tested:b.tested, first:b.all.length, tail:f.log, small:s});
```

## Three archive draws

- [The near-cube Fermat carry replay](https://github.com/eliottcassidy2000/math/commit/224e563c3cdc2e282518eada95c41e57bd0e7c2e) checks the shared valuation and the next carry as separate equations; here the gap slot also reads the common valuation.
- [The mod-23 feasibility ledger](https://github.com/eliottcassidy2000/math/commit/2c609033953465ad12f351b71bde28c41fbfe119) builds an exact stack of small-modulus tests and checks their survivors rather than extrapolating a full-period density.
- [The Collatz divisor and residue audit](https://github.com/eliottcassidy2000/math/commit/bd80e3aaf946bd80d01e388fe3c5c4ef412a12f8) distinguishes the true residue period from a larger assumed carrier. Here the correct residue is the 2-free part of ord_p(2), not the entirety of p−1, and the initial transient is checked directly.
