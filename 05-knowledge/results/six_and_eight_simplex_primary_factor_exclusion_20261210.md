# Sixth and eighth powers between simplex numbers need four and five base primes

December 10, 2026. **Exact exclusions with a finite integer certificate.** If
  binom(A,d) = q^d binom(B,d), A>B≥d, q≥2,
then for d=6 the base q has at least four distinct prime divisors and for d=8 it has at least five. This advances [Euler and Shannon's even-dimensional lost slope](simplex_even_dimension_lost_slope_and_four_simplex_two_prime_20261210.md) and the [simplex primary-slot theorem](simplex_diagonal_prime_power_multiplier_all_dimensions_20261210.md). The finite certificate uses only necessary congruences; it finds zero index pairs to test.

## Strict base cutoffs

Put H=d−1, X=2A−H, Y=2B−H, and P(Z)=∏(Z+s) for s=−H,−H+2,…,H. We have P(X)=q^d P(Y), with X>Y≥H+2. The function P(Z)/Z^d is increasing for Z>H, by pairing ±s, so X<qY. Set the integer δ=qY−X>0.

In fact X>q√(Y²−H²). If the proposed lower bound is at most H this follows from X>H. Otherwise evaluate P at the proposed lower bound, pair the shifts, and note
  q²(Y²−H²)−s² < q²(Y²−s²)
for every positive slot s≤H. This gives 0<δ<H²q/Y, and in particular 2A<H²q²+H.

As Shannon observed, qY divides P(−δ). Thus for δ>H we get qY≤|P(−δ)|<δ^d; pairing factors gives the strict upper bound. It follows that (qY)^(d+1)<H^(2d)q^(2d). To check A<q² for all q≥Q it therefore suffices to check
  H^(2d) Q^(2d) < (2Q²−H)^(d+1).
Indeed (2q²−H)/q^(2d/(d+1)) is strictly increasing. If δ≤H and is not a root, then qY≤M=max_{0≤z≤H}|P(z)|, so q<Q provided Q(H+2)>M.

For a root δ the exact cancellation is
  q^(d−1)P(Y)=Y∏_{s≠δ}(qY+s−δ)=Y(P′(−δ)+qYR)
for some integer R. Since δ,X,Y are odd, q must be even. Write q=2^a u with u odd. If 2^a>2H, each surviving factor has exactly the valuation of s−δ, which is at most a−1; and Y is odd. The right side would then have 2-valuation at most (d−1)(a−1), impossible. Thus 2^a≤U=2^floor(log₂(2H)).

Let C=max_{δ root, 1≤δ≤H} oddpart(|P′(−δ)|). For an odd p^b exactly dividing u, put c=v_p(P′(−δ)). If b>c, the expression P′(−δ)+qYR has valuation c; hence v_p(Y)+c≥(d−1)b. If b≤c, the inequality v_p(Y)+(d−1)c≥(d−1)b already holds. Together these show u^(d−1) | Y·oddpart(|P′(−δ)|)^(d−1). Since Y<H²q/δ≤H²Uu, it follows that u^(d−2)<H²U C^(d−1). In particular no root branch can have q≥Q if (Q/U)^(d−2)>H²U C^(d−1).

The three guards hold with (d,Q,M,C)=(6,2048,945,15) and (8,1048576,135135,315). For q≥Q the only remaining possibility has A<q². If q has at most d/2 primary factors, one has size at least q^(2/d), so its forced slot is at least q², a contradiction.

## Finite certificate with no surviving index

For q<Q, a necessary condition is A mod p^(da) in {0,…,d−1} for every p^a exactly dividing q. We only need this weaker form of the slot theorem. Use the largest primary L to enumerate A=w+j for w positive divisible by L^d and 0≤j<d, restricting to d≤A≤floor((H²q²+H)/2). Test the other primary slots. At d=6 there are 1,960 eligible bases, 34 surviving the largest-primary size bound, and no A satisfying all slot congruences. At d=8 the corresponding counts are 1,000,955, 433 and zero. The exact replay below also verifies the cutoff guards. No floating-point arithmetic is needed.

```js
for(const [d,limit] of [[6,2048],[8,1048576]]){
 const H=BigInt(d-1), D=BigInt(d), Q=BigInt(limit), odd=x=>{while(x%2n===0n)x/=2n;return x};
 const P=z=>{let t=1n;for(let j=-H;j<=H;j+=2n)t*=z+j;return t};
 let m=0n, der=0n;for(let z=0n;z<=H;z++){const p=P(z);m=m>(p<0n?-p:p)?m:(p<0n?-p:p);if(!p){let t=1n;for(let j=-H;j<=H;j+=2n)if(j!==z)t*=j-z;t=odd(t<0n?-t:t);if(t>der)der=t}}
 const two=2n**BigInt((2n*H).toString(2).length-1);
 const guards=[H**(2n*D)*Q**(2n*D)<(2n*Q*Q-H)**(D+1n), Q*BigInt(d+1)>m,(Q/two)**(D-2n)>H*H*two*der**(D-1n)];if(!guards.every(Boolean))throw Error(guards);
 const sp=new Int32Array(limit);for(let i=2;i<limit;i++){if(sp[i])continue;for(let j=i;j<limit;j+=i)if(!sp[j])sp[j]=i}
 function F(A){let t=1n;for(let j=0n;j<D;j++)t*=A-j;return t}
 const stats=[0,0,0,0];for(let q=2;q<limit;q++){
 let u=q,parts=[],l=0;while(u>1){let p=sp[u],v=1;while(u%p===0){u/=p;v*=p}parts.push(v);l=Math.max(l,v)}
 if(parts.length>d/2)continue;stats[0]++;
 const b=BigInt(q),cap=(H*H*b*b+H)/2n, L=BigInt(l)**D;
 if(L>cap)continue;stats[1]++;
 const mods=parts.map(v=>BigInt(v)**D);
 for(let w=L;w<=cap;w+=L)for(let j=0n;j<D;j++){
 const A=w+j;if(A<D||A>cap||mods.some(M=>A%M>=D))continue;stats[2]++;
 const K=F(A), pow=b**D;if(K%pow)continue;stats[3]++;
 const target=K/pow;let lo=D,hi=A;while(lo<hi){let x=(lo+hi)/2n;if(F(x)<target)lo=x+1n;else hi=x}
 if(F(lo)===target)throw Error([d,q,String(A),String(lo)]);
 }
 }
 console.log({d,limit,m:String(m),der:String(der),stats});
}
```

This does not exclude bases with more distinct prime factors.
