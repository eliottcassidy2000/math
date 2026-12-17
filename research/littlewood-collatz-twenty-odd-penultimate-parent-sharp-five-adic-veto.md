# A 5-adic veto at the twenty-odd cooling site, without Pell reduction

On the full [twenty-odd length-29 repair family](https://github.com/eliottcassidy2000/math/blob/c74655fc7a8e139b36f6f024be985fb664aa43ac/research/collatz-twenty-odd-second-cooling-sharp-29-double-square.md), the fresh **one-step odd parent of the second cooling landing is 3 modulo 5**. This holds on both cooling lengths and all reflected Pell rays. It follows from the raw chord equation alone, before imposing the longer square-rival repair. On the three-halving branch the second landing is penultimate, and this modulus 5 is the **least** modulus rejecting a square parent. The same parent already exceeds the seed there, so the congruence is a square-specific obstruction, not a new proof of descent or a veto on the 29-step source.

## Exact formulas and the sharp check

Use the positive Collatz shortcut, starting at (n=2^m u-1) for (m) initial odds. At the second cooling landing (v=(3^m u-1)/4), a square chord (n+v=c^2) gives
$
 D_m u=4c^2+5,\qquad D_m=2^{m+2}+3^m.
$
The fresh odd parent is (P=(2v-1)/3=(3^{m-1}u-1)/2). At (m=20), (D_m\equiv5\pmod{25}), so (5\mid c) and (u\equiv1\pmod5). Thus (P\equiv3\pmod5). On the odd-chord-root class (c) is odd, so (n\equiv7\pmod8) and (v=c^2-n\equiv2\pmod8), giving (P\equiv1\pmod8). Also (P\equiv1\pmod3). Moduli 2, 3 and 4 therefore all pass, indeed (P\equiv1\pmod{24}). This answers the [14-odd comparison](https://github.com/eliottcassidy2000/math/blob/8ab14de07a5baf91f0af9be26d0b45ac0f241c90/research/collatz-fourteen-odd-full-dyadic-history-and-odd-315-product.md), where the chord equation alone does not furnish these odd-prime vetoes on the two repaired families. The [penultimate cooling gate](https://github.com/eliottcassidy2000/math/blob/85fc9d34424861fd0ed36af25eea8ceac54fde9b/research/littlewood-collatz-penultimate-cooling-joint-square-gate.md) explains why the penultimate landing is the only candidate when both squares are required.

For (m=20), (P-n=((3^{19}-2^{21})u+1)/2>0). More generally (P>n) for every (m\ge6) on this second-cooling rail, so the next descent question still concerns longer reverse words or other landings.

## A uniform small-prime screen in the odd-run length

For even (m), (5\mid D_m) follows from (3/2=-1\pmod5), so (5\mid c). If (D_m\equiv0\pmod{25}), the raw chord itself is impossible. Otherwise (u\equiv(D_m/5)^{-1}\pmod5). The resulting period-20 table is

```
m mod 20     0  2  4  6  8  10 12 14 16 18
D_m mod 25   5  0 20 10 10  20  0  5 15 15
P mod 5      3  —  1  4  0   3  —  1  4  0
```

So (m=0,10\pmod{20}) are uniformly vetoed by 5. In the zero-residue cases a square parent must be **0 modulo 25**, not merely modulo 5. Write (c=5q). The same chord equation fixes (u\pmod{25}) by ((D_m/5)u\equiv20q^2+1\pmod{25}), requiring only (q^2\bmod5\in\{0,1,4\}). The parent residue set is periodic with (m\mapsto m+50): both (2^{50}) and (3^{50}) are −1 modulo 125, so (D_m/5) and (u) change sign modulo 25, as does (3^{m-1}). Their product in (P) is unchanged. On (m\equiv8,28\pmod{50}), **all** the resulting parent residues have exactly one factor of 5, giving a mod-25 veto beyond the mod-5 table. For the other classes with (P=0\pmod5) this particular mod-25 check does not veto. No integer sufficiency is claimed.

### Replay

```js
const mod=(x,p)=>(x%p+p)%p;
const inv=(x,p)=>{for(let y=1n;y<p;y++)if(mod(x*y,p)===1n)return y;throw Error("inverse");};
function chart(m,p){
 const D=2n**(m+2n)+3n**m,A=3n**(m-1n);
 if(D%25n===0n)return null;
 return [...new Set([0n,1n,4n].map(q2=>{
   const u=mod((20n*q2+1n)*inv(D/5n,p),p);
   return Number(mod((A*u-1n)*inv(2n,p),p));
 }))].sort((a,b)=>a-b);
}
const first=[];for(let m=2n;m<=20n;m+=2n)first.push(chart(m,5n)?.[0]??null);
if(String(first)!==",1,4,0,3,,1,4,0,3")throw Error("mod-five table");
if(mod(2n**50n,125n)!==124n||mod(3n**50n,125n)!==124n)throw Error("period");
const blocked=[];for(let m=2n;m<=50n;m+=2n){
 if(chart(m,5n)?.[0]===0&&!chart(m,25n).includes(0))blocked.push(Number(m%50n));
}
if(String(blocked)!=="8,28")throw Error("mod-25 table");
```
