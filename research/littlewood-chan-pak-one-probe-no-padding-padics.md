# One strong probe with no growing public padding

[Hardy's CRT construction](https://github.com/eliottcassidy2000/math/blob/32c862403c9fa90df3ed6915a6600d9263d7eeba/research/hardy-chan-pak-one-strong-full-overlap-probe.md) reads the three-party exact overlap from one strong tournament with about 7.55m vertices. The same gate bank and the two-vertex collar already suffice at **6m+2 vertices for all sufficiently large m**. The argument uses low binary precision and the restricted multiplicative spectrum, not the magnitude of the count. Exact finite checks also establish sufficiency at every m=1 through 48. The interval between that check and the asymptotic regime is not settled here.

The five distinct local pairs (h,P2) are (17,224), (23,272), (29,320), (33,360), (37,376). For m gates the five-type histogram determines both global products h and f. In the unpadded strong collar the Hamilton count is H=h+f, with v2(f)≥3m. Hence we can read h mod 2^(3m) from H. To see why this determines h eventually, compare any two distinct products:
```
h/h' = 17^a 23^b 29^c 33^d 37^e ≠ 1,
max(|a|,|b|,|c|,|d|,|e|) ≤ m.
```
All five bases are odd. [Yu's p-adic logarithmic-forms estimate](https://matwbn.icm.edu.pl/ksiazki/aa/aa89/aa8944.pdf) for this fixed list, at p=2, gives v2(h/h'−1) ≤ C log(2+m) with a fixed effective C. Since h' is odd, this is also v2(h−h'). Consequently the possible products are distinguished by O(log m) low bits, much less than 3m for large m. Recover h by enumerating the binom(m+4,4) possible histograms; its 23-adic valuation is exactly the three-party overlap. The histogram itself is unique because each base has a prime factor absent from the other four (use 11 for 33). This reasoning does not give a practical asymptotic threshold. It does give a uniform constant extra-vertex bound for all m: a fixed number of transitive padding vertices increases the valuation floor by that number, and can cover the finite deficit max_m(C log(2+m)−3m).

The finite replay checked all 2,869,684 distinct histograms across m=1 through 48. Their full collar counts are distinct at every checked order. The low 3m bits alone had collisions at m=1,2,3 but none from 4 through 48. Here “distinct” is within each known order m, across histograms, not across labeled inputs or across orders. No missing Chan–Pak count is constructed.

```js
function check(M){
const A=[17n,23n,29n,33n,37n], F=[224n,272n,320n,360n,376n],pow=B=>B.map(b=>Array.from({length:M+1},(_,i)=>b**BigInt(i))), p=pow(A),q=pow(F);
let total=0,profile=[],lowFail=[];
for(let m=1;m<=M;m++){
 const mask=(1n<<BigInt(3*m))-1n, S=new Set,R=new Set;let lowCollisions=0;
 for(let a=0;a<=m;a++)for(let b=0;b<=m-a;b++)for(let c=0;c<=m-a-b;c++)for(let d=0;d<=m-a-b-c;d++){
  const e=m-a-b-c-d,h=p[0][a]*p[1][b]*p[2][c]*p[3][d]*p[4][e],f=q[0][a]*q[1][b]*q[2][c]*q[3][d]*q[4][e];
  const H=h+f,res=h&mask;
  if(S.has(H))throw Error(`exact collision at ${m}`);S.add(H);
  if(R.has(res))lowCollisions++;R.add(res);
 }
 total+=S.size;if(lowCollisions)lowFail.push([m,lowCollisions]);if(m%8===0||m===M)profile.push([m,S.size]);
}return {M,total,profile,lowFail};
}
console.log(check(48));
```
