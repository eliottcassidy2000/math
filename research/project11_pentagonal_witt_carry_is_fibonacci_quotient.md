# On the pentagonal return board the first Witt carry is the Fibonacci quotient

The [degree-p split-input shear carry](https://github.com/eliottcassidy2000/math/blob/bf17db1ebf1ad39dded437aa068704c39a3ce57c/research/project11_witt_degree_p_shear_carry_obstruction.md) is not a generic new scalar on every [odd return board](https://github.com/eliottcassidy2000/math/blob/8c2c598560a66c27c0a7fe8d1eab53130c96835a/research/project11_odd_return_boards_exact_forced_axis_removal.md). On the size-five board it is the classical Fibonacci quotient times an explicitly named unit. On the size-three board it vanishes entirely (in the unramified odd characteristics). This is an exact specialized carry test, not a claim about the full upstream pivot space.

## The marked quintic calculation

In R=Z[z]/(1+z+z²+z³+z⁴) write u=1+z, φ=1+z+z⁻¹, and Δ=2φ−1. Direct multiplication gives φ²=φ+1, Δ²=5, and u=−z³φ. Let p be odd with p≠5, χ=(5/p), n=p−χ, and σ(z)=z^p. Then σ(φ)=φ if χ=1, and σ(φ)=−φ⁻¹ if χ=−1. Define
```
C_p(z) = [(1+z)^p − 1 − z^p]/p ,
F_n = nth Fibonacci number, with F_0=0, F_1=1.
```
The division in C_p is performed before reduction. The exact read in R/pR is
```
2 C_p(z) = χ Δ (1+z^p) (F_n/p).
```
The first Witt digit of [1]+[z] is the *negative* of C_p. The related third-frame specialization [−z]−[1] is the negative of that Witt sum at odd p, so its first digit has the opposite sign. This evaluates the universal split carry at named heads; it does not obtain the entire third frame from that single specialization.

**Proof.** The factor −z³ is a prime-to-p root of unity, so it cancels in u^p/σ(u). Put V=u^p/σ(u)=φ^p/σ(φ) and x=φ^n. In the split case V=x; in the inert case V=−x. Thus V=χ x and x≡χ mod p. Binet's formula (or the two-term recurrence in this ring) gives Δ F_n=x−x⁻¹ because n is even. Since
```
x−x⁻¹ = (x−χ)(1+χ/x),     1+χ/x ≡ 2 mod p,
```
division by p gives the displayed formula. Δ and σ(u)=1+z^p are units modulo p. In particular the size-five first carry vanishes **iff** p² divides F_(p−χ), precisely the classical Fibonacci–Wieferich criterion; see [Sun and Sun's Fibonacci quotient paper](https://www.impan.pl/pl/wydawnictwa/czasopisma-i-serie-wydawnicze/acta-arithmetica/all/60/4/107474/fibonacci-numbers-and-fermat-s-last-theorem).

## The exact first nonzero digit at every depth

Complete R at p. For p≠5 this is finite unramified over Z_p, with perfect residue ring and Frobenius σ; it is the Witt ring of its residue algebra. In this realization 1 and z are their own Teichmüller lifts, so the sum [1]+[z] is simply u. Let ω=[bar u] and write u=ω(1+w), w∈pR̂. The root-of-unity part cancels in u^p/σu, whose quotient minus 1 has p-adic order exactly v_p(w): the pth power of 1+w changes it only at strictly higher order, while σ preserves the order. This holds separately on each unramified component. In the equation above x−x⁻¹=(x−χ)(1+χ/x), the second factor is a unit on every component. Therefore
```
v_p(u−ω) = v_p(u^p/σu−1) = v_p(F_(p−χ)).
```
Equivalently, the first nonzero *positive* Witt digit of [1]+[z] occurs at index v_p(F_(p−χ)); there are v_p(F_(p−χ))−1 zero positive digits before it. This says nothing about whether any extraordinary prime exists, and requires no search assumption. The standard unramified Witt identification is described in [Hesselholt's lectures](https://math.mit.edu/~larsh/papers/s03/wittsurvey.pdf).

On the size-three board, z²+z+1=0 gives 1+z=−z², itself a prime-to-p root of unity at every odd p≠3. In that case [1]+[z] is already Teichmüller, so **every** positive digit is zero. Thus size three and size five give genuinely different exact carry behavior, not just different counts of output labels.

## Replay and archive routes

This is the golden-ratio specialization of the same cyclotomic unit that removes the forced X+Y factor on the [odd Project 11 return board](https://github.com/eliottcassidy2000/math/blob/8c2c598560a66c27c0a7fe8d1eab53130c96835a/research/project11_odd_return_boards_exact_forced_axis_removal.md). The [golden quintic / Chan–Pak comparison](https://github.com/eliottcassidy2000/math/blob/ba5c9e8f4754f4829372d8a0d681e855e9b94fe5/research/horned_eight_states_chan_pak_golden_quintic_20261213.md) uses the same pentagonal arithmetic for a different purpose, while the [Lucas–Zeckendorf graph](https://github.com/eliottcassidy2000/math/blob/e992a76d60dac6308eecc55ff4983922f50751b4/07-reflections/lucas-summand-graph-zeckendorf-geometry.md) keeps indices as named data. Neither implies the source pivot criterion. The replay tests the exact finite formula over all 667 eligible primes <5000; it is not a new search bound for Fibonacci–Wieferich primes.

```js
const R=5, reduce=(a,m)=>a.map(v=>((v-a[R-1])%m+m)%m);
const add=(a,b,m)=>reduce(a.map((v,i)=>v+b[i]),m);
const mul=(a,b,m)=>{const c=Array(R).fill(0n);for(let i=0;i<R;i++)for(let j=0;j<R;j++)c[(i+j)%R]+=a[i]*b[j];return reduce(c,m);};
const one=[1n,0n,0n,0n,0n],u=[1n,1n,0n,0n,0n],phi=[1n,1n,0n,0n,1n];
function pw(a,e,m){let b=one;while(e){if(e%2)b=mul(a,b,m);a=mul(a,a,m);e=Math.floor(e/2);}return b;}
function F(n,m){let a=0n,b=1n;while(n--)[a,b]=[b,(a+b)%m];return a;}
function prime(n){for(let i=2;i*i<=n;i++)if(n%i===0)return false;return n>1;}
let checks=0,zero=[];
for(let p=3;p<5000;p+=2)if(p!==5&&prime(p)){
 const P=BigInt(p),M=P*P,sigma=one.slice();sigma[p%5]++;
 const diff=add(pw(u,p,M),sigma.map(v=>-v),M);if(diff.some(v=>v%P))throw Error("Frobenius");
 const carry=diff.map(v=>v/P);
 const chi=p%5===1||p%5===4?1:-1;
 const fib=F(p-chi,M);if(fib%P)throw Error("F mod p");
 const sqrt=add(phi.map(v=>2n*v),one.map(v=>-v),P);
 const rhs=reduce(mul(sqrt,sigma,P).map(v=>v*BigInt(chi)*fib/P),P);
 if(add(carry,carry,P).some((x,i)=>x!==rhs[i]))throw Error("golden carry");
 if(carry.every(v=>!v))zero.push(p);
 checks++;
}
console.log({checks,zero});
```
