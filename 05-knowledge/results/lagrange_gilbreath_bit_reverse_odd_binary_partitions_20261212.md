# Exact odd-multiplicity partitions behind the bit-reversed height

The [block resolvent](https://github.com/eliottcassidy2000/math/commit/2ecf64008a2a94ecfdfb3144f68ef8153cae8d26) and [Ramanujan's bounds](https://github.com/eliottcassidy2000/math/commit/00ca07504f02c5b9fa87d78bb0a3aeb0979f9213) can be sharpened by an exact counting dictionary. The optimal largest gap H_(2^m) equals the number of binary partitions of all integers from 0 through 2^m−1 in which **each part size occurs either zero times or an odd number of times**. It follows that the squared-log term in the comparison chamber is exactly the same as for unrestricted binary partitions:

    log_2 H_(2^m)
      = m²/2 − m log_2 m + (log_2(e)−1/2)m
        + (log_2 m)²/2 + O(log m).

This does not identify either the ratio limit or the chamber's later terms, and is not a prime-gap contraction result.

## The positive polynomial in a second coordinate

In the resolvent recursion set x=1+z and write F_m(x)=G_m(x−1). Since 1+phi(z)=x², its recursion, applied to the monomial x^a on the preceding level, gives

    (1+x)x^(2a) + (x^(2a)−1)/(x²−1)
        = x^(2a+1) + sum_(0<=b<=a) x^(2b).

This basis is nonnegative, exactly, with one term per allowed transition. Start from exponent a_0=0. The largest exponent after j levels is 2^j−1. For a path define its deficit d_j=2^j−1−a_j. The top odd choice sends d to 2d; the even choices send it to 2d+u with u positive odd and d_next<=2^(j+1)−1. A path is therefore precisely a tuple of multipliers (u_1,...,u_m), each zero or positive odd, with sum u_j 2^(m−j)<2^m. The final inequality enforces every preceding prefix inequality because all u are nonnegative. Evaluating F_m(1)=G_m(0) counts the paths. In fact the coefficient at x^a counts those partitions with sum 2^m−1−a, not merely the total.

If A(N) denotes the cumulative restricted count and B(N) the ordinary binary partition count of exactly N, their formal series satisfy

    sum A(N) z^N
       = (1−z)^(-1) product_(i>=0) [1+z^(2^i)/(1−z^(2^(i+1)))]
       = (sum B(N) z^N) product_(i>=0)[1+z^(2^i)−z^(2^(i+1))].

The quotient is not coefficientwise nonnegative; the lower bound below is a direct packing argument instead.

## Exact comparison and the missing term

An unrestricted partition of N is equivalent to choosing the counts a_i of parts 2^i for i>=1 with sum a_i 2^i<=N; the ones are then forced. Map each positive a_i to 2a_i−1 copies of 2^(i−1), and zero to zero. The map is injective and saves 2^(i−1) for every positive choice. The all-ones partition maps to the empty one, and every other output has sum <=N−1. Thus H_(2^m)=A(2^m−1)>=B(2^m).

For the lower asymptotic, substitute n=2^(m−1) in [de Bruijn's formula for B(2n), equations (1.3)–(1.6)](https://pure.tue.nl/ws/files/4342300/597482.pdf#page=2). After conversion to base-two logs and expansion it gives the displayed four terms for log_2 B(2^m) with bounded error. The matching upper bound with O(log m) comes from [Ramanujan's positive-resolvent product estimate](https://github.com/eliottcassidy2000/math/commit/00ca07504f02c5b9fa87d78bb0a3aeb0979f9213). In particular the ratio H_(2^m)/B(2^m) is bounded above by a power of m and below by one. The ratios at m=8,10,12 are about 2.42246, 2.48954, and 2.51160; these values do not establish convergence or rule out periodic oscillations.

## Exact replay

The restricted partition sieve agrees with each independently computed optimum through m=11 and produces a new exact height 194,591,768,192,733 for m=12.

```js
const max=1<<12;
let odd=Array(max).fill(0n),b=Array(max+1).fill(0n);odd[0]=b[0]=1n;
for(let w=1;w<max;w*=2){
 const a=odd.slice();
 // Contributions from positive odd multiplicities, updated by two periods.
 const c=Array(max).fill(0n);
 for(let i=w;i<max;i++){c[i]=odd[i-w]+(i>=2*w?c[i-2*w]:0n);a[i]+=c[i];}
 odd=a;
}
for(let w=1;w<=max;w*=2)for(let i=w;i<=max;i++)b[i]+=b[i-w];
const known=[1n,2n,5n,16n,69n,430n,4137n,64436n,1676353n,74555322n,5777029421n,792086153688n];
let total=0n,m=0;
for(let i=0;i<max;i++){
 total+=odd[i];
 if(((i+1)&i)===0){
  if(total<b[i+1]||(m<known.length&&total!==known[m]))throw Error([m,i]);
  console.log(m++,String(total),String(b[i+1]),Number(total)/Number(b[i+1]));
 }
}
```
