# A modular root sieve for the exceptional rows of Erdős #699

**PROVED.** For fixed i≥3, the number of rows n≤X with even one
i<j≤n/2 such that binom(n,i) and binom(n,j) have no common prime
strictly larger than i is

    O_i(X^(1/4) (1+log X)^(π(i)−1)).

For i=2 it is O(X^(1/3)). These counts improve the exponents
1/3 and 1/2 respectively from counting the smooth parts
alone. The bounds do not settle the exceptional rows or the
problem's general pointwise inequality.

## Whole prime powers give a small quotient

Write n−a=u_a v_a with u_a supported on primes ≤i, and
j/n=b/c in lowest terms. The whole-power argument of
Kaczynski's exceptional-row approach starts from

    (n)_(a+1) binom(n−a−1,j−a−1)
      = (j)_(a+1) binom(n,j),

where (x)_k means the falling factorial. A prime p>i on n−a
divides binom(n,i); if there is no strict shared prime,
its entire power in n−a divides (j)_(a+1). At a=0 this shows
v_0|j and thus c|u_0. At a=1, reduction of cj=bn modulo v_1
gives v_1|b(c−b); at a=2, reduction modulo v_2 gives
v_2|b(c−b)(c−2b), since 2 is a unit there. The two large
parts are coprime because n−1 and n−2 are consecutive.

For i≥3, treat c=2 separately: b=1, v_1=1, and n−1 is
i-smooth, giving only O_i((1+log X)^π(i)) rows. Otherwise the
cubic P=b(c−b)(c−2b) is positive. Put U=u_1u_2 and
d=P/(v_1v_2), a positive integer. On a dyadic row block
X≤n<2X we have

    1 ≤ d ≪ c³ U/X²,
    d(n−1)(n−2) = U P,
    2d ≡ 2U b³ (mod c).

The last congruence is the new restriction: n≡0 mod c,
so its two predecessors have product 2 mod c, and P≡2b³.

## Charge the modulus in two different ways

Fix c,u_1,u_2. For each possible d, the root congruence
has O_i(1) unit roots b modulo c. Indeed gcd(c,U)≤2
because u_1|n−1 and u_2|n−2. Cancelling gcd(c,2U)≤4
leaves an invertible coefficient modulo a divisor of c of
index ≤4. Each odd prime power has at most three unit
cube roots of a specified unit (cyclic unit group); the
2-power cube map is bijective on units. Each lift yields
at most one admissible numerator b in (0,c/2], and then
the exact product d(n−1)(n−2)=UP determines at most one n.
Thus these fixed parameters give O_i(c³U/X²) rows.

The same rows lie in one residue class modulo lcm(c,u_1,u_2)
≥cU/2 by their three divisibilities. This gives
O(X/(cU)+1). Combining bounds, the count is at most a
constant times min(c³U/X², X/(cU))+1. For fixed U, the
balance point is c*=(X³/U²)^(1/4), at height X^(1/4)U^(-1/2).
In each dyadic shell of c/c* the bound decays geometrically
away from that height. Each shell has
O_i((1+log X)^(π(i)−1)) possible i-smooth c≤2X:
fix all but one prime exponent; the last lies in an interval
of length at most log 2/log p. Sum the geometric bounds,
and then sum over u_1,u_2 with weight (u_1u_2)^(-1/2),
which is finite for fixed i. The additive ones cost at most
O_i((1+log X)^(3π(i))) and are absorbed by the power term.
Summing dyadic row blocks preserves the claimed bound.

For i=2, c is a positive power of two ≥2, hence n is
even and n−1=v_1. Set d=b(c−b)/(n−1). Then
d≡b² mod c and 1≤d≪c²/X. Each odd d has at most four
unit square roots modulo c, so fixed c allows O(c²/X)
rows; divisibility c|n also gives O(X/c+1).
Balancing at c=X^(2/3) yields X^(1/3); now there is only
one c per dyadic shell. The extra O(log X) is absorbed.

## Boundaries and lineage

[Erdős and Szekeres’s original paper, equations (4)–(5) and
the (16,6)/(2048,713) examples](https://users.renyi.hu/~p_erdos/1978-46.pdf#page=1)
distinguishes a prime at least i from the stronger strict-prime
question. Those examples are compatible with this count.
[S174’s modular constructor obstructions](../../00-navigation/S174.md)
suggest keeping the reduced modulus with the small quotient,
rather than appraising the size relation alone. This does
not transport a tournament construction. The [near-middle-band
proof](https://github.com/eliottcassidy2000/math/commit/466fdcf1a93f6458b01ff5ec134cbd6886cf574b)
and [rational-slope strips](https://github.com/eliottcassidy2000/math/commit/d125e3a2e2d9aebee11bb1d77a6f913fa6f5587b)
are pointwise in their own regimes, unlike this row count.
A fourth offset does not fit the same cubic: at a=3 the
new forms are c−3b and 2c−3b. Counting a fourth smooth
part as if those were old factors would yield a false saving.

Replay: 368,124 exact Pascal comparisons, 262 relaxed
quotient survivors, and 704 modular-fiber checks.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function sm(n,i){let x=n;for(let p=2;p<=i;p++)while(x%p===0)x/=p;return n/x;}
const prime=p=>p>=2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,k)=>k+2).every(d=>p%d);
let pairs=0,misses=0,relaxed=0,roots=0;
for(let n=6;n<=440;n++){
 const pp=[];for(let p=2;p<=n;p++)if(prime(p))pp.push(BigInt(p));
 let C=1n;const row=[C];for(let j=1;j<=n/2;j++){C=C*BigInt(n-j+1)/BigInt(j);row.push(C);}
 for(let i=2;i<=Math.min(9,n/2-1);i++){
  const ps=pp.filter(p=>p>i&&row[i]%p===0n);
  const u=sm(n-1,i),w=sm(n-2,i),U=u*w,v=(n-1)/u,W=(n-2)/w;
  for(let j=i+1;j<=n/2;j++){
   pairs++;const g=gcd(n,j),b=j/g,c=n/g;
   const miss=ps.every(p=>row[j]%p!==0n);
   const P=b*(c-b),T=P*(c-2*b);
   const ok=sm(c,i)===c&&P%v===0&&(i===2||T%(v*W)===0);
   if(miss){misses++;if(!ok)throw Error("missing necessary witness");}
   if(!ok)continue;relaxed++;
   if(i===2){let d=P/v;if(u!==1||(b*b-d)%c)throw Error("square");}
   else{let d=T/(v*W);if((2*U*b*b*b-2*d)%c)throw Error("cube");}
  }
 }
}
for(let c=2;c<=1200;c++)if(sm(c,7)===c){
 const counts=new Map;
 for(let U of [1,2,3,4,5,6,7,15,30]){
  if(gcd(c,U)>2||((c%4===0)&&U%4===0))continue;
  counts.clear();
  for(let b=1;b<c;b++)if(gcd(b,c)===1){
   const r=(2*U*b*b*b)%c;counts.set(r,(counts.get(r)??0)+1);
  }
  if(Math.max(...counts.values())>4*3**4)throw Error("root capacity");
  roots++;
 }
}
console.log({pairs,misses,relaxed,roots});
```
