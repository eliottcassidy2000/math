# The prime square-sum sharing horizon

2026-12-13. Start from the [first-25 marked bank](../05-knowledge/results/first25_prime_pi_840_clock_20261204/README.md) and the [overlap/palette card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/overlap-transfer-and-square-palette-deficit.md). “Private” means exactly one contact into a frozen bank, not degree one in the eventual infinite graph. “Shared” means at least two. Hadamard independently obtained the same factor-pair criterion and first private exits, with an [all-integer leaf extension](https://github.com/eliottcassidy2000/math/commit/75d27e7c1cb263075b5a9a81ebb856c9289bb436). Euclid independently obtained the [full sharing census](https://github.com/eliottcassidy2000/abstract-structures/commit/f97e3cadeb87e165f718154e197bf301a479dbdb). Euler independently reached and [proved the almost-prime extension for all nonsquare ports](https://github.com/eliottcassidy2000/abstract-structures/commit/5c5630280d60cc4858e406b38b97ed1393c71cda). The distinct increment here is the prime-graph bipartition, the three sharp first four-cycle thresholds, and the unique repeated port pair in the bank/exterior incidence rectangle. For the different return-path invariant, see [Riemann’s atlas card](https://github.com/eliottcassidy2000/abstract-structures/blob/d1745f2f7a4965ee6da9c1ba3fa7d805d4380ab5/abstract-concepts/first-exit-first-return-shared-contact-register.md).

## Exact finite sharing horizon

For positive distinct labels p<r with q+p=k² and q+r=l², put u=l−k,v=l+k. Then u,v are positive with u<v, uv=r−p and u≡v mod 2. Conversely every such factor pair gives q=((v−u)/2)²−p, to be tested against the desired label conditions. Thus every fixed finite bank B has only finitely many shared exits, regardless of any primality requirement. In particular q≤floor((max B−min B−1)²/4)−min B for banks with at least two entries. Beyond this threshold the matrix of pairwise common-exit counts for any finite slice is diagonal. Singleton counts are not determined by this statement.

For the first 25 primes, q≤2207 is sharp. Exactly 15 exterior prime labels touch two or more ports:
```
107:37,89     113:31,83    137:7,59     167:2,29,89
173:23,83     227:29,97    251:5,73     311:13,89
317:7,83      359:2,41     479:5,97     839:2,61
1223:2,73     1847:2,89    2207:2,97
```
The first-25 isolates 37,43,67 have first exterior prime marks 107,101,257, and first private prime marks 863,101,257. The first pair in that sentence differs because 107 also touches 89. In the *bank/exterior incidence rectangle*, only ports (2,89) have two common exterior neighbors (167,1847); this is not the first 4-cycle in the whole prime graph.

## Odd-cycle obstruction, distinct from graceful saturation

All edges between odd primes cross 1 and 3 modulo 4 (their sum must be an even square). Any odd neighbor of 2 is 7 modulo 8, so 2 goes on the 1-mod-4 shore. The entire prime-square-sum graph is bipartite. In particular the consecutive-label five-cycle obstruction at size 19 has no prime-label version as an odd cycle. The least maximum vertex label of a 4-cycle is 167, attained by 2–167–29–7–2. On odd primes it is 193, attained by 3–193–131–13–3. Removing both 2 and 3 gives 293, attained by 31–293–191–5–31. These cutoffs come from the ascending exhaustive replay below: a newly created four-cycle must have at the newest vertex a pair of older neighbors with another common neighbor. This graph is not a triangle-covered host for Erdős #600.

## Unconditional private exits with at most two prime factors

For an odd prime p use f_p(t)=4t²−p. For p=2 use f_2(t)=(2t+1)²−2. Both are irreducible over Q with positive leading coefficients and no fixed prime divisor: they are odd at every integer, and over an odd prime field a degree-two polynomial with nonzero leading coefficient cannot vanish everywhere. Their discriminants are 16p and 32 respectively (and so nonsquares), and the identity linking f_p to p is exactly the square-sum equation. [Iwaniec’s theorem on irreducible quadratics](https://gdz.sub.uni-goettingen.de/download/pdf/PPN356556735_0047/LOG_0016.pdf#page=2) gives infinitely many positive values with at most two prime factors counted with multiplicity. For any frozen *integer* bank containing p, discard the finitely many shared exits and any labels already used. There are still infinitely many private almost-prime exits at p. Greedily enlarge the forbidden bank with each chosen exit; this gives any finite collection of induced leaves at prescribed prime parents, with actual labels and no new edges between the leaves. It does not assert infinitely many private prime exits. The latter at a given p is exactly the corresponding admissible quadratic case of [Bunyakovsky](https://conjectures.io/problems/bunyakovsky-bunyakovsky-conjecture), since excluding the finite sharing region and the unmatched-parity roots changes only finitely many prime values.

## Exact replay

```js
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
const bank=Array.from({length:96},(_,i)=>i+2).filter(prime);
const contact=(p,q)=>p!==q&&Number.isInteger(Math.sqrt(p+q));
const ports=q=>bank.filter(p=>contact(p,q));
const marks=new Map();
for(const p of bank)for(const r of bank)if(p<r){
  const D=r-p;
  for(let u=1;u*u<D;u++)if(D%u===0){
    const v=D/u;if((v-u)%2)continue;
    const q=((v-u)/2)**2-p;
    if(q>97&&prime(q)){
      if(!marks.has(q))marks.set(q,new Set());
      marks.get(q).add(p);marks.get(q).add(r);
    }
  }
}
const got=[...marks].sort(([a],[b])=>a-b).map(([q,P])=>[q,...[...P].sort((a,b)=>a-b)]);
const direct=Array.from({length:2110},(_,i)=>i+98).filter(prime).map(q=>[q,...ports(q)]).filter(a=>a.length>2);
const expect=[[107,37,89],[113,31,83],[137,7,59],[167,2,29,89],[173,23,83],[227,29,97],[251,5,73],[311,13,89],[317,7,83],[359,2,41],[479,5,97],[839,2,61],[1223,2,73],[1847,2,89],[2207,2,97]];
function eq(a,b){if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify(a));}
eq(got,expect);eq(direct,expect);
const isolated=bank.filter(p=>ports(p).length===0);
eq(isolated,[37,43,67]);
eq(isolated.map(p=>[directSearch(q=>ports(q).includes(p)),directSearch(q=>ports(q).length===1&&ports(q)[0]===p)]),[[107,863],[101,101],[257,257]]);
function directSearch(f){for(let q=98;q<=2207;q++)if(prime(q)&&f(q))return q;throw Error("not found");}
function firstFour(omit){
  const P=Array.from({length:292},(_,i)=>i+2).filter(q=>prime(q)&&!omit.includes(q));
  const A=new Map(P.map(p=>[p,new Set()]));
  for(const q of P){
    const N=P.filter(p=>p<q&&contact(p,q));
    for(const p of N){A.get(p).add(q);A.get(q).add(p);}
    for(let i=0;i<N.length;i++)for(let j=i+1;j<N.length;j++)
      for(const x of A.get(N[i]))if(x!==q&&A.get(N[j]).has(x))return [N[i],q,N[j],x];
  }
}
eq(firstFour([]),[2,167,29,7]);eq(firstFour([2]),[3,193,131,13]);
eq(firstFour([2,3]),[31,293,191,5]);
```
