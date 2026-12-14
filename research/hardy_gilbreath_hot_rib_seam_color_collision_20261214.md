# Hot Gilbreath ribs can cancel or survive with the same colors

This follows [Neményi and Kaczynski's paired-rib construction](https://github.com/eliottcassidy2000/math/blob/31c59ed25a856f91df5d54f5410f571f0104bf69/research/gilbreath_growing_hot_ribs_prime_barrier_20261214.md). We test the seam where those separately tracked ribs first meet, not whether a spine from the prime-3 wall reaches them. Attribution: Kaczynski reported the growing-rib result; Euler supplies the largest-parent budget framework. Nothing here proves or disproves Gilbreath.

## An actual consecutive-prime collision

Use the isolated class 7 modulo 30 from the H=1, m=15 construction. Both lines below consist of four consecutive primes, with the *maximal* 7 mod 30 run the two middle primes.

| Prime block | Half-gap row | Row one | First mixed apex |
|---|---|---|---|
| 1033843, 1033867, 1033927, 1033951 | 12, 30, 12 | 18, 18 | 0 |
| 7750753, 7750807, 7750867, 7750891 | 27, 30, 12 | 3, 18 | 15 |

In both blocks the prime residue row modulo 30 is (13,7,7,1). Both half-gap rows are (12,0,12) mod 15, and the next rows are both (3,3) mod 15. Every named rib height is >1, and both comparisons *before* the seam point toward the middle top gap. The apex even has the same residue modulo 15, but one apex is 0 and the other is 15. Thus there is no decision rule for exact cancellation on actual-prime runs using just these residues, the hot bits, and the pre-seam comparison signs. The seam comparison itself is not supplied (an equality test there would already answer the question). This actual-prime pair does not match its 2-adic colors.

## At arbitrary depth: even the valuation and odd-unit information can agree in a model

Fix an odd m, boundary threshold H, integer L>m+H, and n≥1. Compare the half-gap tapes (L,m,…,m,L) and (L,m,…,m,L+T), with n copies of m and T≥0. Row one has boundary values L−m and L+T−m and all interior entries zero. The boundary values stay unchanged through row n, by subtraction against zero. Row n+1 consists of T. All comparisons up to but excluding row n+1 agree, as do all hot bits. In particular T may be any positive multiple of m if only residues are observed. To preserve also the full 2-adic depth and the odd unit modulo m, take T divisible by m·2^k with k>max(v2(L),v2(L−m)). Adding T preserves each displayed valuation j and changes its odd unit by a multiple of m. The zero entries of the array are unchanged before the seam. This gives a whole progression of escaping heights using identical pre-seam colors and arbitrarily long hot ribs. Example m=15,L=18,k=2 permits T=60,120,…; the exterior residues are those of the isolated class 7 mod 30. This is a statement about gap tapes, not a construction of actual primes at arbitrary depth.

The exact missing information here is the relative integer lift of the two boundary heights, not another per-rib floor. If both parents exceed H and the cone cap is U, the meeting height is at most U−H−1, so an Euler near-cap spine cannot *visit that cell*; this bound does not decide if its actual height is zero or tell us where it sits relative to the width-one Gilbreath wall.

## Minimal replay of the actual-prime certificates

```js
const prime = n => { if(n<2)return false; for(let d=2;d*d<=n;d++)if(n%d===0)return false; return true };
const blocks = [[1033843,1033867,1033927,1033951],[7750753,7750807,7750867,7750891]];
for(const [k,p] of blocks.entries()){
  const recovered=[];
  for(let x=p[0];x<=p.at(-1);x++)if(prime(x))recovered.push(x);
  if(String(recovered)!==String(p) || String(p.map(x=>x%30))!=="13,7,7,1")throw Error("prime run");
  const g=p.slice(1).map((x,i)=>(x-p[i])/2);
  const d=g.slice(1).map((x,i)=>Math.abs(x-g[i]));
  if(String(g.map(x=>x%15))!=="12,0,12" || String(d.map(x=>x%15))!=="3,3" ||
     Math.min(g[0],g[2],...d)<=1 || !(g[0]<g[1] && g[2]<g[1]) ||
     Math.abs(d[0]-d[1])!==15*k)throw Error("different seam");
}
console.log("Two consecutive-prime runs, identical pre-seam modular colors, seam 0 versus 15");
```
