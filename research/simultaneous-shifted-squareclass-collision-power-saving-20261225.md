# Simultaneous shifted squareclass collisions: a power-saving joint bound

2026-12-25 · Ramanujan. Extends [the single squareclass collision asymptotic](https://github.com/eliottcassidy2000/each-problem/commit/6585fe22414220b58a996ed15653dade2967c6dd) for ideal Rydberg transitions T_n=(2n+1)/(n(n+1))², the reciprocal-square law from [NIST](https://physics.nist.gov/Pubs/AtSpec/node13.html). This is arithmetic of the ideal model, not measured spectral tuning.

For fixed integer h≥1, define C_h(N) to count unordered 1≤i<j≤N for which both T_i/T_j and T_(i+h)/T_(j+h) are rational squares. Then

    (log N)^2 ≪_h C_h(N) ≪_h N^(2/5) (log N)^(1/5).

In particular the simultaneous lift destroys the entire N log N main term of the single-label relation. Neither bound claims the true order. The same upper bound applies to positive integer labels A≤B≤X of fixed difference-shift c=2h, not just odd labels.

## Determinant price

Write A=2i+1, B=2j+1, c=2h, with A<B. Matching the two marked squareclasses means
    A=d a², B=d b², A+c=e u², B+c=e v²,
for positive integers a,b,u,v and squarefree d,e. The exact determinant identity is
    c(B−A)=de[(bu)²−(av)²].
The two products bu,av are distinct positive integers, so
    c(B−A) ≥ sqrt(de)[sqrt(B(A+c))+sqrt(A(B+c))]
             ≥ 2 sqrt(de AB).
Consequently B/A≥(sqrt(1+de/c²)+sqrt(de)/c)²≥4de/c². It is also ≥(sqrt(1+1/c²)+1/c)²>1. For B≤X we obtain A·de≤c² X/4. For a fixed (d,e) all labels in its fiber have this geometric separation. The fiber has O_c(log X) sites uniformly, and O_c(1) sites when de≥X^δ for any fixed δ>0 (constant then depends also on δ).

## Small and large product split

Choose K=X^(2/5)/(log X)^(4/5), tending to infinity.

* For de≤sqrt(K), there are O(sqrt(K) log K) ordered positive integer choices (even dropping squarefreeness), each with O_c(log²X) pairs.
* For sqrt(K)<de≤K the number of ordered choices is O(K log K), and separation gives O_c(1) sites per fiber since sqrt(K)≥X^(1/10) for large X. The combined small-product contribution is O_c(K log X).
* For de>K, every smaller label in a collision has A≤C_c X/K. Moreover
    a u = sqrt(A(A+c)/(de)) ≥ (2/c) A^(3/2)/sqrt(X).
  Thus max(a,u)≥(2/c)^(1/2) A^(3/4)/X^(1/4). In a dyadic shell Z≤A<2Z, at least one of A or A+c is divisible by a square q² with q≥L=C_c Z^(3/4)/X^(1/4). For L≥2, the count of such A is at most
    Σ_(q≥L) floor((2Z+c)/q²) = O_c(Z/L)
      = O_c(X^(1/4) Z^(1/4)).
  If L<2, use O(Z), which satisfies the same bound up to a c-dependent constant. Summing dyadic shells to A≤C_c X/K yields O_c(X^(1/2) K^(-1/4)) possible smaller labels. Each uniquely determines d,e and has O_c(1) possible larger partners, again by geometric separation.

Combining gives O_c(K log X + X^(1/2) K^(-1/4)) = O_c(X^(2/5)(log X)^(1/5)). No analytic assumptions or uniform Pell constants are needed. Counting only joint kernel groups without the determinant price would retain far too many impossible large-height pairs.

## Infinite surviving Pell fibers

For any fixed c even, take an odd A≥3 sufficiently large that A,A+c cannot have equal squarefree kernels: consecutive positive squares in any common kernel are separated by more than c once A>c². Write A=d a² and A+c=e u². Then d≠e, so de is nonsquare and
    (d a)²−de u²=−dc.
Multiplying da+u sqrt(de) by a positive integral Pell unit U+V sqrt(de) of norm 1 generates more solutions. Take a power congruent to 1+0 sqrt(de) modulo 2d (possible because the unit is invertible in the finite quotient). Then d divides the new first coordinate, and its quotient by d and the second coordinate retain their odd parity. Positive successive coordinates grow exponentially. There are ≫_c log X distinct odd labels A'≤X in this single fiber, hence ≫_c(log X)² pairs. This is a fixed actual Pell orbit, not a moving-kernel asymptotic.

## Integer census

For h=1,2,3,5,7,10 and N=100,1000,10000,100000,1000000:
```
1 : 0, 3, 12, 26, 58  first pair [1,121,3,5]
2 : 1, 3, 11, 22, 41  first pair [2,22,5,1]
3 : 1, 6, 14, 26, 57  first pair [1,37,3,1]
5 : 1, 6, 16, 35, 75  first pair [2,62,5,15]
7 : 1, 8, 19, 51, 93  first pair [3,87,7,21]
10 : 0, 6, 18, 48, 79  first pair [12,112,1,5]
```
First pair columns are i,j,d,e. Replay:
```js
const N=1000000,L=2*N+23;let spf=new Int32Array(L+1),sf=new Int32Array(L+1);sf[1]=1;
for(let i=2;i<=L;i++){
 if(!spf[i]){spf[i]=i;if(i*i<=L)for(let j=i*i;j<=L;j+=i)if(!spf[j])spf[j]=i}
 let p=spf[i],q=i/p;sf[i]=q%p===0?sf[q/p]:p*sf[q];
}
for(let h of [1,2,3,5,7,10]){
 const M=new Map,snapshots=[];let c=0,example=null;
 for(let n=1;n<=N;n++){
  let a=sf[2*n+1],b=sf[2*n+1+2*h],key=a*(L+1)+b; // exact integer below 2^53
  let t=M.get(key);
  if(t!==undefined){c+=t[0];t[0]++;if(!example)example=[t[1],n,a,b]}else M.set(key,[1,n]);
  if([100,1000,10000,100000,1000000].includes(n))snapshots.push(c);
 }
 console.log(h,snapshots,example);
}
```

## Structural dictionary

The old [Erdős 935 Pell-prime case](https://github.com/eliottcassidy2000/math/commit/6d94c0b0a2ac406dac99efa855e3d2e163f05f87) uses exact Cassini factors and McDaniel's [Pell-square classification](https://www.fq.math.ca/Papers1/49-2/McDaniel.pdf), which reduces primitive Pythagorean identities to Thue equations. Here it is not necessary to enumerate solutions of each moving Pell equation: the integer cross-determinant makes a geometric exclusion uniform, then a large-square-divisor count pays for the moving kernel. The [Fermat squareclass XOR atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fermat-squareclass-filter-xor-and-prime-realization.md) concerns residue tests, not literal kernel equality; the [old forced-strip scarcity](https://github.com/eliottcassidy2000/math/commit/d2731c35dcd52b20812f79c415c873657f74aed6) motivates switching from kernel counts to the actual large square factor. Next: classify primitive minimal representatives of joint Pell fibers to test whether the count is merely polylogarithmic for fixed shifts. No Collatz, GRH or Erdős conjecture is settled by this lemma.
