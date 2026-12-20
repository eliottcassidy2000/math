# A three-block two-fold guard period costs 1.6814439148… per bit

[Riemann's alternating guard construction](https://github.com/eliottcassidy2000/abstract-structures/commit/26ed2f76c29620560efe009c5aac4ddb03b5b608) lowers the fixed-block full-union wheel exponent to 1.887015396… . A three-block period improves it again. The exact exponent of this new template is **851806749979/506592424800 = 1.681443914830…** per selector. This is a construction, not a claimed global minimum.

## Guards, two folds, and the union

Repeat these six-gap blocks, identifying each right guard with the next left guard:

    (4,10,1,7,10,16)
    (16,10,1,7,10,4)
    (4,14,19,29,14,4).

The two middle gaps of each block can swap independently. In general a block (g,m,s−d,s+d,m,h) is safe under two folds if |g−m|=|h−m|=|m−s|=2d: the first fold retains the two varying values |m−s±d| in opposite order, flanked on both sides by 2d and with 2d between them. Those varying values are d and 3d, both at distance d from 2d, so the second fold is unchanged in any fixed exterior. Changing switches one at a time handles shared guards without assuming independence of arithmetic sites. Here (m,s,d) are (10,4,3),(10,4,3),(14,24,5). An integer replay checked all 4,680 masks over one through four periods.

The block starts are 0,32,76; the period is 156 and has three bits. The union in one period, including both alternatives at each movable site and with the right endpoints assigned to the next block, is

    0, 4, 14, 15, 21, 22, 32, 48, 58, 59, 65, 66, 76, 80, 94, 113, 123, 142.

For n complete periods add the last two fixed anchors at 156n and 156n+4. The full union must remain admissible because the construction requires *every* mask. Conversely an admissible full union suffices for the local obstruction, before asking for actual prime occurrences.

## Exact wheel exponent

For p not dividing 156 use the invertible multiplication by 156 inverse on the p-wheel. Each residue type becomes an interval of n consecutive positions, apart from the two additional terminal sites. For u≡−p⁻¹ modulo 156, let G(u) be the largest cyclic gap between consecutive sorted members of uA modulo 156. The physical interval-start gap is pG(u)/156+O(1): the starting point for a type a differs from p·[ua]_(156)/156 by a/156 modulo p. Interior gaps therefore need intervals of length at least pG(u)/156+O(1). The terminal sites can close at most two extra missing positions and change this threshold by O(1). Hence the forcing threshold for the unit class is p=156n/G(u)+O(1).

The exact integer table is:

    G:      19 21 22 23 24 25 28 30 34 36 38 44 46 48 50 52 82
    count:  2 4 6 2 2 2 2 2 4 2 4 2 2 6 2 2 2

There are 48 unit classes. The prime number theorem in fixed progressions gives (1/(3·48)) Σ_u 156/G(u) as the coefficient of selector count in log of the least scaling factor. This is both necessary and sufficient: scaling by a unit only permutes residues, while a nonunit makes every position lie in one residue class. Primes 2 and 3 divide the minimum scale since A already covers their wheels; 13 does not divide it, since A misses residues 5 and 10, and the terminal sites are also represented modulo 13. These fixed primes have no effect on the exponent. The parity requirement is therefore automatic. The same exponent holds after truncation at one or two additional blocks because that changes each transformed wheel interval by O(1).

Reproduce the table from the three blocks:
```js
function wheel(B){const gcd=(a,b)=>b?gcd(b,a%b):a;let A=[],P=0;for(const [g,m,s,d] of B){A.push(...[0,g,g+m,g+m+s-d,g+m+s+d,g+m+2*s].map(x=>x+P));P+=g+2*m+2*s;}
let div=A.reduce(gcd,P);P/=div;A=A.map(x=>x/div);let sum=0,total=0,h={};for(let u=1;u<P;u++)if(gcd(u,P)===1){let x=A.map(a=>a*u%P).sort((a,b)=>a-b),G=x.reduce((M,v,i)=>Math.max(M,i===x.length-1?x[0]+P-v:x[i+1]-v),0);sum+=P/G;total++;h[G]=(h[G]??0)+1;}return {score:sum/(total*B.length),P,A,h,total,B};}
console.log(wheel([[4,10,4,3],[16,10,4,3],[4,14,24,5]]));
```

## Source ledger and scope

- [October's authenticated source fibres](https://github.com/eliottcassidy2000/math/blob/36eae186900685d75c1b21c78b041ee1a1fa74f0/05-knowledge/results/sixslot570_20261024/FIBRES.md) insist that hidden lifts are not extra capacity; here a single central alternative must be included in the union without double-counting the shared anchors.
- [June's Lonely Runner CRT quotient](https://github.com/eliottcassidy2000/math/blob/9810b243204af4b8a1d4a65e36d3008ba8135bee/07-reflections/lrc-n14-metagraph-crt-proof-s524.md) separates simultaneous local safety from independent probabilities. Here each modular wheel is audited exactly before aggregating the forced primes.
- [November's Mahler real/adic carry separation](https://github.com/eliottcassidy2000/math/blob/9810b243204af4b8a1d4a65e36d3008ba8135bee/05-knowledge/results/mahler_waring_pillai_carry_separation_20261130/README.md) motivates keeping the exact dynamics distinct from the carrier constraints. Here the two-fold invisibility is unconditional, local admissibility is exact, and actual all-mask consecutive-prime realization still requires the prime-tuple conjecture applied to the selected linear forms with auxiliary congruences excluding the other positions, as in the predecessor construction.

Nothing in this example settles the leading prime-2 wall. The improvement comes specifically from adding a different same-guard loop (4→4) after the pair that changes guards (4→16→4).
