# All distance-one and distance-two pairs on a prime-power Krawtchouk board

Let p be odd, m=p^k with k≥1, and put F_j(z)=(1−z)^j(1+z)^(m−j) over F_p. The board is the full vector of normalized Krawtchouk coefficients, with known scale and distinct literal reports at weights 0,…,m. Distance is ordinary Hamming distance on those vectors.

- For p≥5, the sole pair at distance ≤2 is {0,m}, at distance one.
- For p=3, put P=m/3. The distance-one pair is still {0,m}; the distance-two pairs are precisely {0,2P}, {P,2P}, {P,m}.
- Thus for p≥5, identifying just the two endpoints, or giving a reliable endpoint-orientation mark, repairs one arbitrary wrong field report on the full board. At p=3 the endpoint identification alone does not suffice. This is a classification of the full-board obstruction, not a minimum sparse-bank claim.

This extends the question raised by [the modular full address decoder](https://github.com/eliottcassidy2000/math/blob/385e2cd017e9b4ba108a627ce12de9fb2bf0629b/research/krawtchouk-modular-adjacent-tests-and-carry-decoder.md). The [prime-power carry-only problem](https://github.com/eliottcassidy2000/math/blob/b394291700779c4b6eacc648a78a82688cd31879/research/krawtchouk-carry-digits-adjacent-degrees-and-sharp-prime-power-reads.md) already identifies the endpoints, but does not require distinguishing the interior addresses from one another.

## Root multiplicities force every sparse difference

For j<ℓ, factor the difference as
```
F_j−F_ℓ = (1−z)^j (1+z)^(m−ℓ) ((1+z)^(ℓ−j) − (1−z)^(ℓ−j)).
```
The bracket is nonzero at both ±1, since p is odd. The two exact orders of vanishing are therefore (j,m−ℓ). A monomial has no such root and is impossible unless j=0, ℓ=m; this pair differs by 2z^m. Distinct polynomials never agree identically, by the same multiplicities.

For a binomial c z^u + d z^v with u<v, any nonzero root has multiplicity precisely p^s, s=v_p(v−u), by taking out the Frobenius power of a polynomial with simple nonzero roots. Thus for an interior pair both multiplicities are positive and must be equal: j=m−ℓ=p^s=P. An endpoint/interior pair similarly forces m−ℓ=P if j=0 (or j=P by reflection if ℓ=m).

Now make the Frobenius substitution w=z^P and set M=m/P, an odd power of p greater than 1. The candidate interior pair becomes {1,M−1}; the endpoint/interior pair becomes {0,M−1} or its reflection. Over F_p,
```
(1+w)^(M−1) = (1+w^M)/(1+w) = 1−w+w²−⋯+w^(M−1).
```
Consequently F_1 has interior coefficients 2(−1)^d, top coefficient −1, and constant 1. Its reflection F_(M−1)=F_1(−w) differs at all odd weights, including the top, and nowhere else. The distance of the reflected pair is (M+1)/2. The word F_(M−1) has top coefficient +1 and every interior coefficient nonzero, so its distance to F_0=1+w^M is M−1. Either distance is two only at M=3, giving exactly the stated ternary pairs.

For the endpoint quotient use the two distinct endpoint words as realizations of one answer. Every pair of words from different answer classes is at distance at least three when p≥5, so the radius-one error balls of different answers are disjoint. With a reliable bit separating the endpoints, the same distance argument in each bit fiber recovers the absolute address. Without that bit or quotient the endpoint words at distance one rule out one arbitrary wrong report even if every coefficient is read. No unknown-amplitude, prime occurrence, or Gilbreath wall claim follows.

## Independent direct multiplication check

```js
function check(p,k){const m=p**k,P=m/p,words=[];
 for(let j=0;j<=m;j++){const f=new Int32Array(m+1);f[0]=1;for(let i=0;i<m;i++)for(let a=i+1;a>0;a--)f[a]=(f[a]+(i<j?-1:1)*f[a-1]+p)%p;words.push(f);}
 let close=[];
 for(let i=0;i<m;i++)for(let j=i+1;j<=m;j++){let d=0;for(let a=0;a<=m && d<=2;a++)d+=+(words[i][a]!==words[j][a]);if(d<=2)close.push([i,j,d]);}
 let expect=p===3?[[0,2*P,2],[0,m,1],[P,2*P,2],[P,m,2]]:[[0,m,1]];
 if(JSON.stringify(close)!==JSON.stringify(expect))throw [p,k,close,expect];
 return m*(m+1)/2;
}
let checks=0;for(let p of [3,5,7,11,13,17,19,23,29,31])for(let k=1;p**k<=130;k++)checks+=check(p,k);
if(checks!==22306)throw Error("count"); console.log(checks);
```
