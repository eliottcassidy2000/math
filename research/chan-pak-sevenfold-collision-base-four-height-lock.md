# Sharp Chan–Pak collisions recur at a fixed base-four height phase

Let B(v)=22(v+1)+9g(v) be the synchronized sevenfold apex count, and consider genuine collisions B(v+d)=B(v), d>0. Write Q=d²/v and Q*=81/124. The [sharp constant](https://github.com/eliottcassidy2000/math/blob/612cfdf5880fc59612264b2b642433cedd88307a/research/chan-pak-sevenfold-collision-exact-sharp-constant.md) gives liminf Q=Q*; [Euler's rigidity](https://github.com/eliottcassidy2000/math/blob/8c8bb99794ecf4e3a2dd1b3eb21ecc2663537e30/research/euler-chan-pak-sharp-collision-rigidity.md) specifies the low digits. These imply a stronger statement about *physical height*:

1. Uniformly for all sufficiently large v in collisions, Q−Q* ≥ c v^(−1/4) for some absolute c>0.
2. Fix a sufficiently small absolute ε₀>0. Whenever Q≤Q*+ε with 0<ε≤ε₀ and v sufficiently large, a unique integer m satisfies
   `v=(496/9)·4^m (1+O(ε))`. Also `B(v)=(15376/9)·4^m (1+O(ε))`. In particular any closed band of base-four phases disjoint from this phase has a strictly larger lower bound than Q*.
3. **Every sufficiently large integer m** has an actual collision with `v=(496/9)·4^m (1+O(2^(−m/10)))` and `Q=Q*+O(2^(−m/10))`. Thus no phase bands are missing. In each such collision the same bound holds for the relative output height. The exponent 1/10 here translates to v^(−1/20); this and the universal lower bound do not assert an optimal convergence exponent.

## Lower bound and exclusion by phase

It suffices to consider Q≤1, since outside this range the lower bound is immediate. Put w=v+d. The signed reversal identity gives
```
Q = N / (31/9 − R(w) + O(log(v)/d)),
N = d(R(w)−R(v)) ≥ (n+3/2)R(n),
d=2^s(2n+3), s=ν₂(d), n≡3 mod 9.
```
Here R is the low-to-high binary fraction. The existing √v separation makes the error O(log(v)/√v). The larger address has a one at position s, so R(w)≥2^(−s−1). The universal nR(n)≥9/4 and the positive 3R(n)/2 correction imply
```
Q−Q* ≥ c₁(1/n + 2^(−s)) − O(log(v)/√v).
```
Indeed, subtract Q* with the common denominator and use N≥9/4+27/(8n); the denominator stays positive and bounded. The arithmetic-geometric mean gives 1/n+2^(−s)≥2/√(n·2^s)>2√(2/d). With Q≤1 this dominates the error and proves (1). The same derivation gives R(w)=O(ε) when Q≤Q*+ε, since the error is absorbed by (1).

Unless n=3·2^h, the two-highest-digit bound and the third-digit penalty in Euler's proof give nR(n)≥25/8, separated from 9/4. So with ε₀ small and v large, n=3·2^h, with h even. The 3R(n)/2 term and R(w) likewise force 2^(−h),2^(−s)=O(ε). Let m=h+s. Now
```
d=6·2^m(1+2^(−h−1)),
v=d²/Q=(496/9)·4^m(1+O(ε)).
```
Small ε₀ makes the height bands disjoint. The estimate for B follows from g(v)=v(1−R(v))+O(log v) with R(v)≤R(w)=O(ε). This proves (2) and also gives `s≡m mod 2` for the candidate gaps.

## No missing large scales

In the explicit sharp construction take J to be the largest odd integer satisfying 10J≤m+1. Put a=9J−1, X=2^J, and take the freely adjustable zero padding s=m−a. Then J≤s≤J+19, with a+s=m exactly. In the construction's notation,
```
D=3(X^9+1),   delta=3(X+1),  2^k=4X^10,   r=2^s,
t=(31Dr/9+C−1)/delta,          v=(2^k t+A)r.
```
The integral and odd prefix proof holds for every s≥1. Since C=O(X^9) and A=O(X^10), one has
```
t=(31/9)X^8 r (1+O(X^(−1)+r^(−1))),
v=(124/9)X^18 r²(1+O(X^(−1)))=(496/9)·4^m(1+O(X^(−1))),
d=6·2^m(1+X^(−9)).
```
Also R(v)≤2^(−s), and J=m/10+O(1), proving (3).

An exact integer replay for 381 consecutive bands, including the prefix parity and equality of the two counts:
```js
function g(w){let z=1n;while(w){const u=w>>1n;if(!(w&1n))z+=u+(u&1n);w=u;}return z;}
const B=w=>22n*(w+1n)+9n*g(w), abs=x=>x<0n?-x:x;
for(let m=29n;m<=409n;m++){
 let J=(m+1n)/10n;if(!(J&1n))J--;
 const X=1n<<J,a=9n*J-1n,P=1n<<a,k=a+J+3n;
 const A=(1n<<(k-1n))-2n-2n*P, D=6n*P+3n;
 const s=m-a,r=1n<<s,delta=3n*(X+1n);
 const num=(31n*D/9n)*r-3n*P-3n*(X>>1n)-3n,t=num/delta;
 const v=((1n<<k)*t+A)*r,d=r*D,H=1n<<(2n*m);
 if(num%delta||!(t&1n)||B(v)!==B(v+d))throw Error("collision");
 if(abs(9n*v-496n*H)*X>1000n*H||abs(124n*d*d-81n*v)*X>200n*v)throw Error("height");
}
```

This is a phase restriction on near-minimum collision gaps of a special tournament count, not a restriction on which odd primes are representable by tournaments. The phase should be retained alongside the address cut when testing narrow inversion windows.
