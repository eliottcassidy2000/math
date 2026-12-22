# A000568: the first hard four-cycle statistic is a pair-divisor convolution

The [sixth normalized bit formula](https://github.com/eliottcassidy2000/math/blob/63d5c61f64c88ce98a56e1965f47d1057500c90d/research/nemenyi-a000568-sixth-bit-two-cycle-modular-kernel.md) reduces the first six bits of R(m)=A000568(2m)/2^m to factorization reads and W(m) mod 4, where W counts distinct pairwise-coprime unordered odd quadruples of sum 2m. Here W itself is reduced to a quadratic pair census and an explicit Möbius bilinear form, shaving a full dimension from the direct quadruple enumeration. This is an exact computation method, not a factorization-only formula for W.

For even s and odd squarefree d define
```
P_s(d) = # { odd 1<=a<b : a+b=s, gcd(a,b)=1, d | ab }.
```
Regard P_s as a vector indexed by named squarefree divisors of coprime pair products. For n=2m let
```
Z(n)=sum_{s=4,6,...,n-4} sum_d mu(d) P_s(d) P_(n-s)(d).
```
Then the exact identity for m>=7 is
```
6 W(m) = Z(2m) - 2 (phi(2m-2)/2 - 1).
```
In particular the sixth-bit correction W mod 4 can be read using P_s(d) only modulo 24, then taking the representative of the right side modulo 24 and dividing by 6. No modular division by a nonunit is attempted.

## Proof

Expand the vector dot product over an ordered pair of unordered coprime pairs (a,b), (c,e). The sum of mu(d) for common squarefree divisors of ab and ce is 1 if gcd(ab,ce)=1 and zero otherwise. The original pairs already satisfy their internal coprimality; hence all cross gcds must also be 1. If all four numbers are distinct, this is exactly one of the W quadruples, and each contributes six ordered pair-splits (three perfect matchings of four positions, with two pair orders).

The only possible repeated element is 1, since any repeated element >1 would violate internal or cross coprimality. A repeated 1 must belong to a different pair, so the doubled-1 configuration corresponds to one unordered coprime pair a,b>1 with sum 2m-2. It contributes two orders, namely (1,a)|(1,b) and its reverse. There are phi(2m-2)/2 -1 such pairs (subtract the pair using 1). This proves the correction, including the exact multiplicity of the hidden repeated 1 sector.

The formula says that the four-cycle sector is a concrete **signed quadratic form of two-cycle divisor vectors**, with an explicitly known diagonal error. It does not follow from the scalar two-cycle Burnside value alone: it retains the actual radical of each product before pairing complementary sums. This is an unmarked enumeration counterpart of the current marked subgroup/double-coset calculations.

## Complexity and numerical check

For one target n, enumerate coprime odd pairs a<b with a+b<=n-2 and tabulate P_s(d) by iterating squarefree divisors of a and b separately. Their prime supports are disjoint, so the Cartesian product of those divisor lists gives the squarefree divisors of ab without duplication and their signed Möbius weights. A smallest-prime-factor sieve prepares the lists; the number of updates is bounded by sum_{a,b<=n} tau(a)tau(b)=O(n² log² n) using the elementary average divisor bound. With dictionary aggregation and sparse dot products this is expected O(n² log² n) arithmetic work, rather than direct cubic quadruple enumeration; this is an update-count model, not a bit-complexity guarantee. For all n simultaneously it is also a sum of ordinary polynomial self-convolutions of the divisor-indexed channels.

Tested W mod4 against independent direct quadruple enumeration for every m=7..100 (422,728 signed divisor updates in total). At m=1000 the algorithm handles 202,461 eligible pairs and 2,338,952 updates, obtaining W=2 mod4. The prior two-cycle kernel gives U_64(1000)=16, U_8(999)=4, V(1000)=166; substitution yields R(1000)=32 mod64. This large value is calculated by the proven identity, not a literal enumeration of tournaments.

```js
const g=(a,b)=>b?g(b,a%b):a;
function divisors(a){let p=[];for(let q=3;q<=a;q+=2)if(a%q===0){p.push(q);while(a%q===0)a/=q}
 let D=[[1,1]];for(let q of p)D.push(...D.map(([d,s])=>[d*q,-s]));return D}
function fast(m){
 let n=2*m,P=Array.from({length:n+1},()=>new Map),D=Array.from({length:n},(_,a)=>a%2?divisors(a):[]),sign=new Map;let count=0,updates=0;
 for(let a=1;a<n;a+=2)for(let b=a+2;a+b<=n-2;b+=2)if(g(a,b)===1){
  let X=P[a+b];count++;for(let [d,s] of D[a])for(let [e,t] of D[b]){
   let u=d*e;X.set(u,((X.get(u)??0)+1)%24);sign.set(u,s*t);updates++
  }
 }
 let v=0;for(let s=4;s<=n-4;s+=2){let A=P[s],B=P[n-s];if(A.size>B.size)[A,B]=[B,A];
  for(let [d,c] of A)v=(v+sign.get(d)*c*(B.get(d)??0))%24
 }
 let H=0;for(let a=1;a<m-1;a+=2)if(g(a,2*m-2)===1)H++;
 v=((v-2*(H-1))%24+24)%24;if(v%6)throw Error("nonmultiple");
 return {r:v/6,count,updates}
}
function slow(m){let n=2*m,W=0;for(let a=1;a<n;a+=2)for(let b=a+2;a+b<n;b+=2)if(g(a,b)===1)
 for(let c=b+2;c<(n-a-b)/2;c+=2){let d=n-a-b-c;if(g(a,c)===1&&g(a,d)===1&&g(b,c)===1&&g(b,d)===1&&g(c,d)===1)W++}
 return W}
let updates=0;for(let m=7;m<=100;m++){let f=fast(m),w=slow(m);if(f.r!==w%4)throw Error("W");updates+=f.updates}
let big=fast(1000);if(updates!==422728||big.r!==2||big.count!==202461||big.updates!==2338952)throw Error("replay");
```

## Archive routes

- [March S112 natural numbers on the Cayley address line](https://github.com/eliottcassidy2000/math/blob/9b16836a987cb1df8c0547d7e9fcd99a2a8154a4/04-computation/address_applications_s112.py) keeps multiplicative factorizations as addresses and Möbius parity as signs. Here a pair's radical product is the exact address on which complement coprimality depends; its additive sum labels the convolution channel.
- [July THM-1780 atom covering via pairs](https://github.com/eliottcassidy2000/math/blob/a16263c1287556eb5a4877b8e673229e22aedb3a/01-canon/theorems/THM-1780-the-atom-covering-closes-via-pairs-and-the-moment-is-a-weight-zero-projection.md) motivates using a lower-arity observable with a projection onto the required weight. In the current count the projection is sum 2m plus zero shared prime support; no general binary-form claim is transferred.
- [July THM-3026 Bernstein-block convolution](https://github.com/eliottcassidy2000/math/blob/1fe7723805a85a1a9f37cd33a066d188256fb9f2/01-canon/theorems/THM-3026-admissibility-is-multiplicative-and-the-doubling-obstruction-is-combinatorial.md) separates the admissibility of individual products from the many-to-one row distribution after squaring. Here the six pairing multiplicity and the doubled-one correction explicitly account for that row distribution.

Next: stronger arithmetic simplification of the radical channels, or the seventh normalized bit. No result about Gilbreath's actual prime gaps.
