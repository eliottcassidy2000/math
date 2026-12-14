# Sieve both coordinates of the positive-cone lift

For fixed positive odd squarefree C put L_N=log(3N)/log log(3N). Every admissible fully marked conflict at precision N occurs with positive distinct roots and positive square witness at root height
```
O_C(N⁴ L_N²),
```
and at least ≫_C √M/(N² L_N) disjoint conflicts with the same mark occur through M once M clears a suitable constant times that bound. This sharpens the [one-coordinate Jacobsthal lift](https://github.com/eliottcassidy2000/math/blob/1a95b8936f3eb229005c6baf781f1c1d06e12ed1/research/square_sum_marked_conflict_jacobsthal_polylog_lift_20261214.md) by using a two-dimensional box to find the primitive first column. The polynomial exponent four is unchanged, and no lower bound on the actual first height follows from the separate column obstruction at the end.

## A primitive column in a T by T box

Let (a₀,c₀) be representatives in [0,N) of a primitive residue column mod N, and take T=ceil(A L_N) for an absolute sufficiently large A. Use
```
a_i = a₀−(19T+i)N,     c_j = c₀+(5T+j)N,    0≤i,j<T.
```
The ratio a_i/c_j lies in a fixed subcone of (−4.2,−3.1). Primes dividing N cannot divide both coordinates anywhere in the box. For p∤N and p≤T, each coordinate is zero in at most T/p+1 choices, so the number of pairs hit by any such prime is at most
```
Σ_(p≤T) (T/p+1)²
 ≤ (π²/6−1)T² + O(T log(2T)).
```
The bound on the first term uses even the sum over *all integers* ≥2, not a prime estimate. For p>T and p∤N fix j. Each such prime divisor of c_j rules out at most one i, since the i-interval has length T. As c_j≤7NT there are at most log(7NT)/log T such primes, giving the total large-prime charge ≤T log(7NT)/log T. With A sufficiently large the two charges sum to less than T² for all large N; enlarge the constant to handle the remaining moduli. The surviving pair is a primitive integral column of size O(N L_N) in the desired cone.

## Complete the same shear

Use the [positive-cone conjugation proof](https://github.com/eliottcassidy2000/math/blob/a14829c61533d0ab328fe028e8e7b346938463c9/research/square_sum_marked_conflict_height_four_positive_conjugator_20261214.md). The bounded seed is chosen with lower-left entry negative. Complete the primitive column by Bézout to G₀ of size O(N L_N). The prescribed second column fixes one upper-shear parameter t mod N. Its leading positive coefficients, after division by a common positive factor, are ((a/c)²−1)/2, −a/c, ((a/c)²+1)/2 for x,y,z, respectively. On the chosen cone they satisfy x>y>0 and z>0 with a uniform margin. Taking a large enough t=O_C(N) therefore gives physical root height O_C(N⁴ L_N²). Allowing t in a short fixed-ratio interval at scale √M/(N L_N) gives the disjoint-root range and the claimed matching count.

## Why an arbitrary prescribed column does require some growing search

For every integer S≥1 choose (2S+1)² different odd primes p_(i,j), indexed by |i|,|j|≤S, and let P be their product. Pick A₀,B₀ by CRT so that A₀≡−i and B₀≡−j mod p_(i,j). Take A₀ an odd representative between 1 and 2P, B₀ in [0,P), and set N=A₀P+1. Then gcd(A₀,N)=1, so the residue column (A₀,B₀) is primitive; N is even and N≡1 mod every grid prime. But every pair (A₀+iN,B₀+jN) in the whole offset box has a common prime divisor p_(i,j). Taking the first requisite odd primes gives log N=O(S² log(2S)), so on this sequence a prescribed column may require offsets Ω(√(log N/log log N)). This does not constrain the actual optimum lift of a *conflict mark*, since changing conjugators by the seed's centralizer can change the residue column.

The [conjugacy atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/0a74db7f59b01ae1c257dc97a60df31fb2fcffc5/abstract-concepts/square-sum-periodic-palette-conjugacy-lift.md) separates the fixed determinant mark from the freely chosen real sign. Here the small-prime obstruction occupies a grid of pairs, while a large prime can charge at most one position in a fixed row. Freezing that row first throws away the gain.

### Finite check

The same oriented grid with T=6 contains a primitive lift for every primitive residue column through N=72 (105215 cases).

```js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
let n=0;for(let N=2;N<=72;N++)for(let a=0;a<N;a++)for(let c=0;c<N;c++)if(gcd(gcd(a,c),N)===1){
 const K=6;let ok=false;
 for(let j=0;j<K&&!ok;j++)for(let i=0;i<K;i++){
  const A=a-N*(19*K+i),B=c+N*(5*K+j);
  if(gcd(A,B)===1){if(!(-4.2<A/B&&A/B< -3.1))throw Error("cone");ok=true;break;}
 }
 if(!ok)throw Error([N,a,c]);n++;
}
console.log({n});
```
