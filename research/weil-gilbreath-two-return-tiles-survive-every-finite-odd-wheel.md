# Two signed Gilbreath return tiles survive every finite odd wheel

The [four-state mod-3 clock](https://github.com/eliottcassidy2000/math/blob/cbb9a656b069640e0ae029fae0953e7de883ea83/research/weil-gilbreath-mod3-depth-two-first-hit-automaton.md) has legal words of Fibonacci growth. Intersecting many odd wheels does prune that language, but cannot destroy all its exponential branching. Here is an exact two-tile certificate with *positive*, not zero, next-row residues in an integer lift.

Use the integer transfer (x,y)→(x+y,y+σ), and start at (0,0). There are two returning tiles:

    short: +--+       visits x only in {0,1};
    long:  ++----++   visits x only in {0,1,3,4}.

For the long word the successive states after the start are (0,1),(1,2),(3,1),(4,0),(4,−1),(3,−2),(1,−1),(0,0). For the short word they are (0,1),(1,0),(1,−1),(0,0). Neither word is a prefix of the other. After shifting x by −2, all visited values are in {−2,−1,1,2}, units mod every odd modulus. The words therefore give F_(m+1) distinct sign strings of length 4m surviving every synchronized odd wheel: parse at the second sign, and use compositions of m into 1 and 2. This is a lower bound, not a classification of the combined wheel.

## Positive lift and prime-tuple scope

Fix an odd modulus Q. For a concatenation of length n=4m, start with a positive half-gap G₀=10Q. At step i=0,…,n−1 change G by σ_i b_i, with b_i=1 at even i and b_i=1+Q at odd i. In each tile the signed sum is zero separately in even and odd positions. Hence G returns to the same integer at each tile boundary; the intermediate changes are bounded by 8(1+Q) and every half-gap stays positive (the maximum downward excursion is in fact no more than 2+Q). Modulo Q the half-gaps follow y exactly. The next row B_i=|G_(i+1)−G_i| alternates 1,1+Q, so **every** cell in the following absolute-difference row equals Q. Every candidate odd point P_(i+1)=P_i+2G_i, with P₀≡−4 mod Q, is congruent to twice one of {−2,−1,1,2}; include the last point by taking the final G_n=G₀. Thus all n+2 points pass the entire Q-wheel, and the first non-negligible row is not an artifact of zeros. This is a synthetic wheel lift, not a proof that those points are primes.

For a precise conditional prime interpretation, take Q divisible by every odd prime at most n+2 and fix the finite offset set as above. The offset set is admissible: the given shift handles odd primes dividing Q, odd shifts handle 2, and a larger prime has more residue classes than there are points. To force consecutiveness, assign every unmarked integer offset inside the span a distinct prime larger than the span and n+2. Restrict the common translate by CRT so that each such offset vanishes mod its assigned prime, while the marked offsets do not. Restrict also to the just-constructed class mod 2Q. The marked linear forms on this progression remain admissible: primes dividing the progression step do not divide any marked constant, and other primes see the original admissible shift set via an invertible affine change. Dickson's conjecture for these forms would produce infinitely many **consecutive** prime blocks with each prescribed tile string and with a constant positive row Q. No such result for all tile strings is claimed unconditionally.

## A finite control on actual primes

An exact scan of consecutive primes from 107 through 20,000,000 gives maximum lengths of a unit constant residue in B of 20, 10, 10 for moduli 3, 5, 7 individually, and length 8 for each of 15, 21, 35, 105. The first length-8 joint witness is 55,793 through 55,843, with half-gaps 3,4,3,2,1,2,3,4,3 and eight B entries all exactly one. Its seven following cells are all **zero**, in contrast with the positive synthetic lift.

```js
const N=20_000_000,c=new Uint8Array(N+1),p=[];
for(let i=2;i*i<=N;i++)if(!c[i])
  for(let j=i*i;j<=N;j+=i)c[j]=1;
for(let i=107;i<=N;i+=2)if(!c[i])p.push(i);
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(const q of [3,5,7,15,21,35,105]){
  let n=0,best=0,last=0,result;
  for(let i=0;i+2<p.length;i++){
    const y=Math.abs((p[i+2]-2*p[i+1]+p[i])/2)%q;
    n=gcd(y,q)>1?0:y===last?n+1:1; last=y;
    if(n>best){best=n;result=[best,p[i-n+1],p[i+2],y];}
  }
  console.log(q,result);
}
```

The [shared physical-time CRT law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6b1993bdec409767ea1f73699f3a2b784944f390/sources/project03-root-coset-shared-physical-time-fault-budget.md) motivates retaining a single physical sign stream across local charts. The two returning words are different from the [Collatz marked residue returns](https://github.com/eliottcassidy2000/math/blob/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42/research/collatz-first-hit-endpoint-budget-local-law.md): here both pieces return the *full* integer two-coordinate model state, not just a quotient. The [unconditional actual-prime endpoint construction](https://github.com/eliottcassidy2000/math/commit/6869c14b79e4bd1aaa0f14dbcb82ef2654ee2d26) passes from a guarded bank to a surviving consecutive subset by bounded-cluster methods; that does not realize every prescribed sign tile, which is why the exact whole-template prime implication here is explicitly conditional. Neither the wheel result nor the 20-million replay proves a scale-dependent upper bound.
