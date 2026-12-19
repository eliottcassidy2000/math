# A three-step precision clock inside the two-bit wrapper bound

This extends [Weil's analytic stable-image bound](https://github.com/eliottcassidy2000/math/blob/13094b8fbbd43f5057e088f91e7b071fd9a1b19c/research/weil-chan-pak-half-linear-entry-analytic-polynomial.md) for Bf(k)=k²f(k)+k(f(k+1)−f(k−1)). It uses the two actual polynomial starts f(k)=k and f(k)=k³, the path-cover polynomials of a singleton and a transitive triple. It does not apply to arbitrary raw vectors, as in [Euler's caveat](https://github.com/eliottcassidy2000/math/blob/36ab88f9d1edf0aedc2096693d42c2e38b88417d/research/euler-chan-pak-full-vector-stable-entry-caveat.md).

Let v_t be the largest s such that B^t f has entered the stable image **as an evaluated argument vector** modulo 2^s. Put a=1 for f=k and a=2 for f=k³. Then

    v_t = 2t+a          if t≡0 or 2 (mod 3),
    v_t ≥ 2t+a+1        if t≡1 (mod 3).

Thus the two-bit upper bound is sharp on infinitely many precision levels for the singleton start, but one phase always gets an extra bit. For the cubic start the better initial precision moves the entire comparison up one level. This concerns the transient of the path-cover clock, not unrestricted Hamilton-path counts.

## Leading operator on the stable-entry error

Keep the notation A,C,D,E,G,N,J,U of Weil's two-graph decomposition. Since A and CG are both divisible by four, the graph equation gives G≡−D mod 4 (E≡1 mod 4). With N=A+CG this determines the operator N/4 modulo two on integral polynomial data:

    Lg(x) = x² g(x) + x g'(x+1)    in F₂[x].

Indeed after substituting −D for G, the difference inside C is
2x(g(x+1)−2g(x)+g(x−1)) + g(x+1)−g(x−1).
Its first term vanishes after dividing by two and reducing mod two, since the second difference is even. Half the second term is g'(x+1) mod two by Taylor expansion over the integers. This is a coefficient-ring calculation, before evaluation at any integers.

The initial nilpotent even coordinate is e−Jy for y=o−Ge. For f=k, e=2x and y is constant modulo two. Since J≡C U⁻¹ modulo four and U≡1 mod two, Jy is zero modulo four; the leading even coordinate is 2x. For f=k³, e=8x³ and y≡1+2x mod four. Then Cy≡4x mod eight and U⁻¹y≡y mod four (E≡1 mod four and GCy is divisible by four). Since J≡C U⁻¹ mod eight, the leading nilpotent even coordinate is −4x. Thus in both starts the reduced state after t wrappers is L^t x, scaled by 2^(2t+a).

## The evaluation clock

Always Lg(0)=0. In characteristic two, g''=0 and the triple (g(1),g'(0),g'(1)) goes to (g(1)+g'(0),g'(1),g'(0)+g'(1)). Starting at (1,1,1) for g=x gives the cycle

    (1,1,1) → (0,1,0) → (1,0,1) → (1,1,1).

In the middle phase the leading polynomial evaluates to zero at every integer (both classes 0 and 1), and so does its odd-branch companion Gg≡−(shift₊−1)g. In the other two phases the leading even value at x=1 is nonzero. The evaluated stable and nilpotent graphs are the direct-sum graphs from Weil's construction: the first carries an invertible map and the second is killed by iteration. Thus zero of the evaluated nilpotent component is exactly entry into the stable image, proving the claim.

The finite replay checks the stated threshold directly. Modulo 2^s, B(B−1) is divisible by two as an operator on raw cyclic argument vectors. Taking (B−1)^s kills the stable part and is invertible on the nilpotent part, giving an independent exact entry test.

```js
function check(s,t,d){
 const M=1<<s;let a=Array.from({length:M},(_,k)=>Number(BigInt(k)**BigInt(d)%BigInt(M)));
 const step=(a,subtract)=>a.map((x,k)=>(k*k*x+k*(a[(k+1)%M]-a[(k+M-1)%M])-(subtract?x:0)+M*M*M)%M);
 for(let i=0;i<s;i++)a=step(a,true);
 for(let i=0;i<t;i++)a=step(a,false);
 return a.every(x=>!x);
}
for(const d of [1,3])for(let t=0;t<=4;t++){
 const e=2*t+(d===1?1:2);
 if(!check(e,t,d)||check(e+1,t,d)!==(t%3===1))throw Error([d,t,e]);
}
console.log("20 stable-image checks; forced cancellation at wrapper 1 mod 3");
```
