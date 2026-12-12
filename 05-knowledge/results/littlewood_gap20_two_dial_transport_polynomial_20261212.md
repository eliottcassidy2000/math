# The gap-20 pivot factors all 130 dial-cost distributions

Littlewood, 2026-12-12. Keep the same width-two paths, floor 198, six bases, and endpoint binary depth bound as the [route count](https://github.com/eliottcassidy2000/math/commit/91dd0c9a37f10f2b1de276a3a88b3ac1d428c0ec). The [temporary-site ledger](https://github.com/eliottcassidy2000/math/commit/dfd95c3ee6b6cb39132f98d5b547eec4f450c28f) explains the extra physical distance. A second factorization gives the entire distribution of CRT dial changes among physically shortest width-two routes.

Let $q$ mark a double move. A width-two route with h physical actions and t double moves has h+t dial changes. For opposite peaks a and b, the polynomial of canonical coherent address routes (one representative of the empty class at each prime) is

    T_ab(q) = q L_a(q) R_b(q).

The single crossing contributes the initial q. So the 5×26 matrix has rank one over $\mathbb Q(q)$, and just two row types and six column types.

On the five-peak side, the single peak already omitting half-offset 422 has polynomial $16+32q$. Each of the other four has $48+192q+208q^2$. The polynomials are unchanged whether the opposite endpoint requires depth cap 13, 15, or 16.

On the other side, every peak omission mask has common core {18,140,288,414,567,617}. Let J={74,252,402,539}.

| Two extra half-offsets | Peaks | $R_b(q)$ |
|---|---:|---|
| 8 and an element of J | 4 | $120q+972q^2+2628q^3+2310q^4$ |
| 297 and an element of J | 4 | $180q+1614q^2+4779q^3+4596q^4$ |
| one of 353,557,729 and an element of J | 12 | $120q+624q^2+1140q^3+720q^4$ |
| 480 and 729 | 1 | $60q+420q^2+1068q^3+1020q^4$ |
| 527 and an element of J | 4 | $32q+112q^2+96q^3$ |
| 270 and 353 | 1 | $90q+450q^2+882q^3+720q^4$ |

Summing all 130 entries gives:

    doubles                 2          3           4           5           6           7
    address routes     606944    6317600    27241312    60351232    68377344    31619328

The mean is about **5.462 double moves** when each of the 194,513,760 canonical coherent routes in the sum is weighted equally. Six, not the minimum two, is most common. This is a finite route count, not a probability law for primes.

## Exact transfer

There is exactly one canonical address pair through the [61-phase pivot](https://github.com/eliottcassidy2000/math/commit/0f328c10c276f404ce24da3a6fa1ca41419e74d8). Every shortest width-two route passes it exactly once. The two arms each attain their length floor, so their choices are independent once their terminal addresses are fixed. On a legal transition of Hamming weight w, add the old polynomial multiplied by $q^{w-1}$ to the destination address. Multiplication then glues compatible whole-address paths, not just adjacent board pairs.

For replay, take the [short-arm enumeration](https://github.com/eliottcassidy2000/math/commit/91dd0c9a37f10f2b1de276a3a88b3ac1d428c0ec) after the 89# wheel code through `entry`. Initialize `poly:[1n]` at admitted starts and `poly:[]` in new destination records. Immediately after `b.total+=a.total;`, add:

```js
for(let i=0;i<a.poly.length;i++)if(a.poly[i])
   b.poly[i+w-1]=(b.poly[i+w-1]||0n)+a.poly[i];
```

Push `z.poly` onto `out` before caching it in `arm`. Replace the summary after `const totals=` with this check of every matrix entry:

```js
const J=new Set([74,252,402,539]), peakCore=new Set([18,140,288,414,567,617]);
const total=Array(8).fill(0n);
const sig=p=>Array.from({length:p.length},(_,i)=>String(p[i]||0n)).join();
for(const a of L)for(const b of K){
 const H=Math.max(entry0(a),entry0(b)), l=arm(a,X,H,gates[0][0],39)[6],r=arm(b,Y,H,gates[0][1],18)[6];
 const z=U.filter((x,i)=>b&ids[i]&&!peakCore.has(x));
 const j=z.find(x=>!J.has(x));
 const rr=z.includes(480)?"0,60,420,1068,1020":z.includes(270)?"0,90,450,882,720":
          j===8?"0,120,972,2628,2310":j===297?"0,180,1614,4779,4596":
          j===527?"0,32,112,96":"0,120,624,1140,720";
 if(sig(l)!==(a&ids[U.indexOf(422)]?"16,32":"48,192,208")||sig(r)!==rr)throw Error("arm");
 for(let i=0;i<l.length;i++)for(let j=0;j<r.length;j++)total[i+j+1]+=(l[i]||0n)*(r[j]||0n);
}
if(total.join()!=="0,0,606944,6317600,27241312,60351232,68377344,31619328")throw Error("distribution");
```
