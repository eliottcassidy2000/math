# Exact return series raises the all-wheel cold-sign lower base past 1.217975

[Hardy's 21-position palette](https://github.com/eliottcassidy2000/math/blob/dcda97894dbbb18c84e6655d6d7774b7aba60b19/research/hardy_gilbreath_all_wheel_cold_language_base_1214.md) and an independent search arrive at the same palette up to reflection. A single long return count gave base >1.214. Counting **first** returns instead removes the fixed-block overhead. The exact growth base of the return grammar below lies in
```
1.217975 < λ < 1.217980.
```
This is a lower bound for the entire all-prime-admissible cold-sign language. The [wheel-through-13 upper certificate](https://github.com/eliottcassidy2000/math/blob/deae40c54336f82e2c48aaebe9594b39d7a1551f/research/gilbreath_cold_sign_wheel_integer_weights_20261214.md) bounds that full language above by 1.229672. Neither the palette nor the gap between these certificates bounds actual occurrence on consecutive primes.

## The grammar and its exact series

Reflect the palette about 55/2 to obtain
```
C = {0,1,3,4,6,10,13,15,16,18,21,25,28,30,34,39,43,45,46,48,49}.
```
Use the graph on pairs of correction positions with edges (a,b) → (b,2b−a±1) whenever the target belongs to C². Take the diagonal hub (0,0), so all sign strings determine their entire walk and the same initial half-gap. Its strongly connected component has 56 vertices, 66 edges, and all returns have length a multiple of four. With x marking four cold comparisons, the generating function of **all** returns, including the empty return, is
```
R(x) = (1−3x+2x²−x⁶+x⁷) /
       (1−4x+4x²−x⁴+2x⁵−x⁶+x⁷+x¹⁰).
```
The replay certifies the exact rational identity. Compute a_m from the hub return of (A⁴)^m on the 56-state component, and multiply its series by the displayed denominator. Starting at m=10 the putative zero coefficients are a single sequence e₀ᵀ(A⁴)^(m−10)v; verifying 56 consecutive zeros suffices by Cayley–Hamilton. The finite numerator is verified separately.

An arbitrary return is a unique concatenation of first returns, so their series is F(x)=1−1/R(x), namely
```
F(x) = (x−2x²+x⁴−2x⁵−x¹⁰) / [(1−x)(1−2x−x⁶)].
```
The denominator is invertible by absolutely convergent geometric series for |x|≤0.46. The coefficients of F are nonnegative and its first coefficient is 1; thus it is strictly increasing on the positive part of that interval. At x=(1/1.217975)^4 its value is above one, and at x=(1/1.217980)^4 it is below one, with both signs checked by integer powers. There is a unique root of F(x)=1 between those points, and λ=x^(−1/4). For a complete argument about counts, above λ the return series converges when evaluated at the inverse fourth power; below λ and close to it, a finite positive partial sum of F already exceeds one. Using only those finitely many first-return lengths, the renewal recurrence implies a constant times the chosen lower rate to the power 4m for every m. The first return of length four gives the finitely many positive starting counts needed for that induction. Hence no asymptotic from a numerical eigenvalue is used.

## Lift through every wheel

The palette misses residues 2,2,5,9,11,2,12 at 3,5,7,11,13,17,19 respectively, and has fewer than p positions for p>21. After 4m cold steps the hub is again (0,0); append correction 4, already in C, for a first hot full difference 8. Use the same P for every word at this length, the odd primorial through 4m+3, and physical labels at successive offsets 2(Pi+c_i). For sufficiently large m, all gaps are positive; each is at most 2P+98. At primes in P the drift vanishes and all labels lie in the doubled palette; larger primes cannot be filled by so few labels. The same lower exponential base applies to arbitrary cold-word lengths by prefix extension from the last multiple of four. The large baseline is a feature of this proof, not a claim about available prime starts.

## Exact replay

```js
const C=[0,1,3,4,6,10,13,15,16,18,21,25,28,30,34,39,43,45,46,48,49],K=C.length,N=K*K;
const assert=b=>{if(!b)throw Error("certificate failed");};
const P=[3,5,7,11,13,17,19],H=[2,2,5,9,11,2,12];
assert(P.every((p,i)=>C.every(c=>c%p!==H[i])));
const A=Array.from({length:N},()=>[]), B=Array.from({length:N},()=>[]);
for(let i=0;i<K;i++)for(let j=0;j<K;j++)for(const s of [-1,1]){
 const k=C.indexOf(2*C[j]-C[i]+s);
 if(k>=0){A[i*K+j].push(j*K+k);B[j*K+k].push(i*K+j);}
}
function reach(G){
 const q=[0], S=new Set(q);
 for(const v of q)for(const w of G[v])if(!S.has(w)){S.add(w);q.push(w);}
 return S;
}
const back=reach(B), S=[...reach(A)].filter(x=>back.has(x));
const E=S.map(x=>A[x].flatMap(y=>S.includes(y)?[S.indexOf(y)]:[]));
assert(S.length===56&&E.reduce((s,a)=>s+a.length,0)===66);
const phase=[0],q=[0];
for(const v of q)for(const w of E[v]){
 const p=(phase[v]+1)%4;
 if(phase[w]===undefined){phase[w]=p;q.push(w);}
 else assert(phase[w]===p);
}
const de=[1n,-4n,4n,0n,-1n,2n,-1n,1n,0n,0n,1n];
const nu=[1n,-3n,2n,0n,0n,0n,-1n,1n];
let u=S.map((_,j)=>j===0?1n:0n);const a=[1n];
for(let m=1;m<10+S.length;m++){
 for(let s=0;s<4;s++)u=E.map(L=>L.reduce((total,j)=>total+u[j],0n));
 a.push(u[0]);
}
for(let m=0;m<a.length;m++)assert(de.reduce((sum,d,j)=>sum+d*(a[m-j]??0n),0n)===(nu[m]??0n));
function compare(n,d){
 const u=d**4n, v=n**4n;
 const ev=P=>P.reduce((z,c,i)=>z+c*u**BigInt(i)*v**BigInt(10-i),0n);
 assert(ev(nu)>0n);
 return -ev(de);
}
// F(x)-1 has sign (denominator of R negated) when numerator of R is positive.
assert(compare(1217975n,1000000n)>0n);
assert(compare(121798n,100000n)<0n);
console.log("Exact return series and lower/upper bracket for this admissible palette");
```
