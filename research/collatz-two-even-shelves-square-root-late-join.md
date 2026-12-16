# Two even shelves reduce the late-join cost to square-root scale

The [one-shelf obstruction](https://github.com/eliottcassidy2000/math/blob/b8596128f2f110fc7c6e3f537ad0f916ca965cbe/research/collatz-first-side-entry-odd-ascent-ternary-ferrers.md) says that when 3 does not divide the shifted start n+sigma, a single inverse-even run at depth r needs at least 2·3^(r−1) even steps before a smaller source can join. Two runs can do much better: for every r≥2, at most 4·(3^(floor(r/2)−1)+3^(ceil(r/2)−1)) inverse-even steps suffice on an infinite guarded family, on either sign rail. The bound is on even steps; the full receipt includes the odd steps too. No matching lower bound for two runs is claimed.

Use u=x+sigma, inverse operators E:u→2u−sigma, O:u→2u/3. Choose b=floor(r/2) and mark a target u=3^r q, corresponding to n=2^r q−sigma. Follow E^a O^b E^c O^(r−b+h). The first odd block is legal if 3^b divides 2^a−1. Before the second odd block the value is
```
2^(a+b+c) 3^(r−b) q − sigma N,
K = 1+2^b(2^a−1)/3^b,
N = 2^c K−1.
```
It is enough to force v3(N)=r−b, then select the unit q by one congruence modulo 3^h. This splits the required ternary precision between the two shelves rather than demanding it all from one.

To do that, take a=2·3^(b−1) or twice that. The quotient (2^a−1)/3^b is a unit by lifting the exponent, and doubling a doubles that quotient mod 3, so one choice makes K a unit. Since 2 generates the units modulo every power of 3, solve 2^c K≡1 mod 3^(r−b). The solutions are one class modulo L=2·3^(r−b−1). Among its first two positive members at most one lifts to equality mod 3^(r−b+1), since the order grows by three. Thus c≤2L and the valuation is exact. Choose h with 2^(a+c)(2/3)^h<1 and solve
```
2^(a+b+c)q ≡ sigma N/3^(r−b) mod 3^h.
```
This selects a unit. Take q odd, arbitrarily large in that class. The original r odd shortcuts are legal and strictly rising for large seeds. The final smaller source in shifted coordinates has slope 2^(a+c)(2/3)^h relative to n+sigma and a constant depending only on the chosen word. It is positive and smaller for sufficiently large q. The one terminal divisibility guard authenticates the whole final odd block; each intermediate is then an integer with the required parity. We certify a common landing, not a universally prescribed first common vertex.

Example: r=4, a=4, b=1, c=5 gives N=351=27·13. Nine even steps replace the one-run minimum of 54. On the plus rail, 378676623 and 295174143 meet at 1917050408 via the respective routes of four odd steps and the reverse word E^4 O E^5 O^19. Both sources are positive and the original arm does not descend before this meeting. The [physical table overlap](https://github.com/eliottcassidy2000/math/blob/27fe7d0ace059d16d281f301fa45861647632ccc/research/collatz-signed-modular-table-wedge-carry-law.md) overlays the two routes at their named destination without increasing outdegree.

The reusable mechanism is a two-stage carry: first arrange exact divisibility on one ternary block; retain the quotient's unit, not merely its valuation, to reset the next block. This is the carry analogue of retaining a boundary mark when crossing a Young region, not an estimate on the actual Gilbreath prime wall.

```js
function example(r,a,b,c){
const p=k=>3n**BigInt(k),d=k=>2n**BigInt(k);const e=a+c;
let h=0;while(d(e+h)>=p(h))h++;
const K=1n+d(b)*(d(a)-1n)/p(b),N=d(c)*K-1n;
if(N%p(r-b)||N%p(r-b+1)===0n)throw Error('valuation');
let q=0n,mod=p(h);
const A=d(e+b),B=N/p(r-b);
function inv(a,m){let x=1n,y=0n;while(m){let t=a/m;[a,m]=[m,a-t*m];[x,y]=[y,x-t*y];}return x;}
q=((B*inv(A,mod))%mod+mod)%mod;
if(q%2n===0n)q+=mod;
const n=d(r)*q-1n;
const z=p(r)*q-1n;
let y=z;
for(const op of 'E'.repeat(a)+'O'.repeat(b)+'E'.repeat(c)+'O'.repeat(r-b+h)){
if(op==='O'&&(2n*y-1n)%3n)throw Error('guard');y=op==='E'?2n*y:(2n*y-1n)/3n;
}
return {n:String(n),m:String(y),z:String(z),h};
}
const w=example(4,4,1,5);if(w.n!=="378676623"||w.m!=="295174143"||w.z!=="1917050408")throw Error("example");
```

## Allow more shelves: a linear even budget

There is a further improvement if the number of shelves may grow. Take shifted meeting height 3^r q as above. After j odd inverse moves write the shifted height symbolically as funded term 2^d·3^(r−j)q minus sigma times an integer C, initially C=0. For j<r retain C≡0 mod 3. Before the next O choose an even-length run E^a; the new carry after O is
```
C' = 2(2^a(C+1)−1)/3.
```
Use a∈{2,4,6} at the first stage, to ensure leaving the original rail, and a∈{0,2,4} thereafter. Since 4 has order three modulo nine and C+1≡1 mod 3, these three choices run through 1,4,7 mod nine in 2^a(C+1). Therefore C' can have any prescribed residue mod three. Prescribe zero at the first r−1 stages and one at the r-th. The E budget is at most 4r+2, and all funded O moves are legal for every q. At the end choose h with 2^e(2/3)^h<1, where e is the total even budget. The last h O moves are authenticated by one unit condition 2^(e+r)q≡sigma C mod 3^h. As before it furnishes infinitely many larger seeds and a smaller positive common-source witness. Thus both the even budget and the full inverse word length are O(r), for an infinite residue family at each depth. This does not cover all units q.
