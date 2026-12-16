# A rung-dependent divisor-sum obstruction on the shifted Collatz chord

On the [square-parameter signed ascent](https://github.com/eliottcassidy2000/math/blob/88a43f09fa16d169f4a8b0ea4d62d0fe9e3bb064/research/littlewood-collatz-shifted-square-chords-signed-47-wedge.md), an aliquot edge from the smaller to the larger shifted square would require σ(9n²)=25n². The [eight-prime barrier](https://github.com/eliottcassidy2000/math/blob/71b472ca3d63e98498c01d2157f4e38d9f6c0e08/research/collatz-shifted-square-chord-aliquot-eight-prime-barrier.md) excludes all even chord scales and the small odd supports. On the last, potentially odd chord, n=3^(k−1)r with r odd. In addition to the 5-adic cost, **the rung k forces 2(k−1) units of 3-adic valuation** in divisor sums of prime powers away from 3.

Here is the exact smallest r satisfying the relaxation consisting of the eight-prime support floor and these joint 3- and 5-adic bills:

| Rung k | 5 does not divide r | 5 divides r |
|---:|---:|---:|
| 2 | 78610490959 | 330938685932855 |
| 3 | 126460355021 | 232649896210797065 |
| 4 | 17345225506609 | 670264350983306344265 |
| 5 | 70889936645510983 | 3865414512120727687376255 |

Thus even without testing the other valuations in the aliquot equation, rung 5 requires r≥70889936645510983. These minima are costs of a necessary relaxation, not certified aliquot edges. The witness at rung 2 in the left column recovers the earlier lower bound.

## The combined local bill

At each odd p≠3,5 contributing p^a to r, put M=2a+1. A contribution to v_3(σ(p^(2a))) is possible only when p≡1 mod 3 and then equals v_3(M) by LTE. Indeed p≡−1 mod 3 has even order, which cannot divide odd M; p=3 contributes no 3. Likewise a 5-adic contribution is possible only for p≡1 mod 5, and then equals v_5(M). The other nonzero orders modulo 5 are even. The p=3 divisor sum is also prime to 5 (order 4), and p=5 does not contribute to either bill.

If a prime pays b units of the first bill and c units of the second, then a≥(3^b5^c−1)/2. Requiring both at one prime uses their product, not their sum. A support-only prime costs exponent 1. A factor 3 of r can be dropped for the relaxation: it only raises the 3-adic demand without helping supply it. In the 5-divisible case one can take exponent exactly 1 at 5, since extra factors only increase both r and the 5-adic bill. Taking b+c markings exactly within the required global totals is safe: surplus units can be deleted at a prime, decreasing the least exponent. For the resulting two cases impose B=2(k−1) and C=2 or 4, and at least seven primes other than 3 (so six other than 3 or 5 in the 5-divisible case).

The replay keeps the lowest product for each capped support count and each pair of accumulated valuations. The first B+C+S primes in each eligibility class suffice, with S the required support excluding 3 and 5. At most B+C paid suppliers and S further support-only primes are needed; replace a large prime by a smaller unused one in its eligibility class to improve the product without affecting the state. Support-only primes may lie in any class. A feasible bill construction supplies a product cap, which also bounds each exponent examined.

## Asymptotic scale of the same obstruction

Write B=2(k−1), and let p_B be the B-th prime equal to 1 mod 3. If the 5-adic and support bills are temporarily omitted, the exact 3-adic minimum is obtained by taking the B smallest costs in the multiset p, p³, p⁹, … for primes p≡1 mod 3. These are marginal multiplicative costs: increasing b to b+1 adds 3^b to the exponent at p. Each prime's sequence is increasing, so selecting the B cheapest costs respects the precedence of each sequence.

Relative to the one-unit choice of the first B eligible primes, only repeated powers up to p_B can displace a prime. There are O(p_B^(1/3) log log p_B) such powers and each changes the log cost by at most log p_B, so the change is o(B). Conversely the first B unit suppliers, plus a fixed set of 5-adic suppliers chosen in the residue class 2 mod 3 (for example 11,41,71,101), attain the relaxed bills with only a bounded additional log cost for B≥7. The [fixed-modulus prime number theorem in arithmetic progressions](https://academic.oup.com/qjmath/article/74/4/1505/7240642#sec-a1) gives p_j∼2j log j. Summing the logarithms shows that in either case the relaxed minimum has
```
log r_min = B (log B + log log B + log 2 − 1 + o(1)).
```
This is therefore a necessary superexponential height fence for any genuine reverse edge at later rungs. It does not establish such an edge, sharpen the support floor by itself, or connect the mod-47 table overlap to a genuine orbit meeting.

**Older inputs.** [Vieta aliquot carriers](https://github.com/eliottcassidy2000/math/commit/8f7e73b7589c84362992545318c6defb6c48db57) motivate imposing the divisor-sum equation separately from the chord. The [two carry clocks](https://github.com/eliottcassidy2000/math/commit/5319ac5ed3710bfb441067ef97d1f295195e56ee) distinguish a valuation carried by the ascent from one supplied by the aliquot map. [Aliquot driver persistence](https://github.com/eliottcassidy2000/math/commit/6261abcfc058ae29dde5ef6f8615fbd2f0bb33a0) suggests retaining input height; here k survives as a supply cost rather than being discarded in a fixed support test.

```js
function isPrime(n){for(let p=2;p*p<=n;p++)if(!(n%p))return false;return true;}
const Q=Array.from({length:12000},(_,i)=>i+7).filter(isPrime);
const cls=p=>(p%3===1?2:0)+(p%5===1?1:0);
function minRail(k,has5){
 const B=2*(k-1), C=has5?4:2, S=has5?6:7;
 const supply3=Q.filter(p=>p%3===1).slice(0,B), supply5=Q.filter(p=>p%5===1&&!supply3.includes(p)).slice(0,C);
 const pad=Q.filter(p=>!supply3.includes(p)&&!supply5.includes(p)).slice(0,Math.max(0,S-B-C));
 const upper=supply3.concat(pad).reduce((n,p)=>n*BigInt(p),has5?5n:1n)*supply5.reduce((n,p)=>n*BigInt(p)**2n,1n);
 const cap=upper.toString(2).length;
 const K=B+C+S, bank=[0,1,2,3].flatMap(i=>Q.filter(p=>cls(p)===i).slice(0,K)).sort((a,b)=>a-b);
 const id=(b,c,s)=>(b*(C+1)+c)*(S+1)+s;
 let T=new Array((B+1)*(C+1)*(S+1)).fill(null);T[0]=[has5?5n:1n,has5?[[5,1]]:[]];
 for(const p of bank){
  const A=T.slice(), X=[];
  for(let b=0;b<=((cls(p)&2)?B:0);b++)for(let c=0;c<=((cls(p)&1)?C:0);c++){
   let a=(3n**BigInt(b)*5n**BigInt(c)-1n)/2n;if(a===0n)a=1n;if(a>=BigInt(cap))continue;
   let w=BigInt(p)**a;if(w<=upper)X.push([b,c,Number(a),w]);
  }
  for(let b=0;b<=B;b++)for(let c=0;c<=C;c++)for(let s=0;s<=S;s++){const cur=T[id(b,c,s)];if(!cur)continue;
   for(const [j,l,a,w] of X){const u=cur[0]*w;if(u>upper||b+j>B||c+l>C)continue;const at=id(b+j,c+l,Math.min(s+1,S)), old=A[at];
    if(!old||old[0]>u)A[at]=[u,cur[1].concat([[p,a]])];}
  }T=A;
 }
 const [x,a]=T.at(-1);return [x.toString(),a];
}
const A=Array.from({length:4},(_,i)=>[i+2,minRail(i+2,false)[0],minRail(i+2,true)[0]]);
if(JSON.stringify(A)!=='[[2,"78610490959","330938685932855"],[3,"126460355021","232649896210797065"],[4,"17345225506609","670264350983306344265"],[5,"70889936645510983","3865414512120727687376255"]]')throw Error(JSON.stringify(A));
```
