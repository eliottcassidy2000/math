# Exact extra-prime guard budgets at the stride-eight ceilings

The [stride-eight census](https://github.com/eliottcassidy2000/math/blob/86f2375fe2d2ec46518bd3276028efd9b7e08010/research/gilbreath-stride-eight-fourteen-actual-primes-and-extremal-template-census.md) gives one 14-site actual consecutive-prime record through 10^9, as well as 136 admissible 27-site endpoint templates and 24 admissible 25-site templates forbidding a direct 0↔4 jump. **Admissibility of the marked sites does not itself make the skipped odd sites composite.** This note finds the optimal size of an explicit CRT certificate for the skipped sites in that finite template menu.

Write a normalized template as h_0,…,h_(n−1) in *half-addresses*, so the actual marked primes would be start+2h_i. An odd prime guard p is the choice of one residue r_p for which start≡−2r_p mod p. The residue must miss all marked positions; it then forces every hole at that residue to be composite for starts above p. Use the eight fixed guard primes 3,5,7,11,13,17,19,23. Minimize the number of extra distinct odd primes, of any size, needed to cover all skipped odd sites. Parity covers the even integers separately.

| Endpoints | Extra distinct guards | Number of templates |
|---|---|---:|
| 27, unrestricted | 5,6,7,8,9,10 | 10,74,20,18,12,2 |
| 25, nearest-neighbor | 4,5,6 | 2,14,8 |

If the guard bank stops at 23, even its best phase leaves 6 through 11 holes on the unrestricted endpoint, and 6 through 9 on the nearest-neighbor endpoint. Some holes can each be covered by *a* small prime, but not all at once: a prime must commit to just one marked-safe residue. The minima above include primes beyond 23 that simultaneously hit several holes and any necessary private primes.

## A 25-site certificate using only four extra primes

Take this translated template in full addresses:
```
0 10 18 28 36 42 52 60 66 72 82 88 96 106 112 120 130 138 148 156 162 172 180 186 192
```
Use these guarded half-address residues:
```
prime:    3  5  7 11 13 17 19 23   29 53 61 101
residue:  1  2  3  6 11  3 13  6    8 15 23  35
```
After the eight small primes the remaining holes are 8,15,23,35,68,84,95. Extra prime 29 hits 8 and 95, 53 hits 15 and 68, 61 hits 23 and 84, and 101 hits 35. None hits a marked site. CRT gives one congruence class of starts. For every divisor p of its modulus the marked affine forms are nonzero mod p, and for every other prime they remain admissible because the original template is. Thus Dickson's conjecture would give infinitely many *consecutive* prime copies of this endpoint. The certificate is not an actual endpoint prime witness.

## Exact finite reduction and replay

Use the two lists of translated templates x from the endpoint census. For one template, let R be the bitset of as-yet-uncovered holes. Enumerate the safe residue choices for the eight small primes. Then use the following dynamic program (at most one choice at each p). It suffices to consider primes up through the normalized span up to 106: a larger prime cannot hit two different holes. Even among smaller primes a choice hitting only one remaining hole may be omitted, since we can always cover that same hole with a fresh private prime larger than the span at the same cost. At the base case pay one fresh prime per remaining hole. This proves both a lower and an upper bound and avoids optimizing over an assumed finite supply of private primes.

```js
function guardCount(x){
 const X=x.map(t=>t/2),n=X.at(-1),good=new Set(X);
 const H=Array.from({length:n+1},(_,i)=>i).filter(i=>!good.has(i));
 const M=H.reduce((s,i)=>s|(1n<<BigInt(i)),0n);
 const pc=x=>x.toString(2).replaceAll("0","").length;
 const ps=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103];
 const pools=ps.map(p=>Array.from({length:p},(_,r)=>r).filter(r=>X.every(x=>x%p!==r))
     .map(r=>H.filter(h=>h%p===r).reduce((m,h)=>m|(1n<<BigInt(h)),0n)));
 const small=pools.slice(0,8),large=pools.slice(8).map(L=>L.filter(m=>pc(m)>=2)).filter(L=>L.length);
 const memo=large.map(()=>new Map());
 function solve(i,m){
  if(i===large.length||!m)return pc(m);
  if(memo[i].has(m))return memo[i].get(m);
  let b=solve(i+1,m);
  for(const q of large[i])if(pc(m&q)>=2)b=Math.min(b,1+solve(i+1,m&~q));
  memo[i].set(m,b);return b;
 }
 function choose(i,m){
  if(i===small.length)return solve(0,m);
  return Math.min(...small[i].map(q=>choose(i+1,m&~q)));
 }
 return choose(0,M);
}
```

Three precedents for keeping the physical exclusions tagged: the [stride-eight admissible-run argument](https://github.com/eliottcassidy2000/math/blob/66fe96d4513c228d9ca1844d03dc7334dbeda169/research/gilbreath-stride-eight-three-offset-admissible-prime-runs.md) supplies the original existence reduction, the [frozen wheel palette](https://github.com/eliottcassidy2000/abstract-structures/blob/862f28f21c9d1649763fdb3112d3c54717bf4fa1/concepts/guarded-computation/prime-run-frozen-wheel-capacity-narrow-admissible-tuples.md) distinguishes common phase from individual admissibility, and the [two-prime rounding classification](https://github.com/eliottcassidy2000/math/blob/bba8894e2a383989d72be138ef6875f130e1a200/research/mondrian-two-prime-rounding-superadditive-merged-gaps.md) is another exact problem in one residue assignment per prime. No bound for unrestricted actual prime runs is inferred.
