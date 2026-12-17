# A 23.2% positive area gap for the last same-parity Mondrian rival

Keep the fixed directed contact diagram of the published 24-piece rectangle and the normalized box 16,128 × 6,600. Each reference tile has area A=4,435,200. Require positive integer sides with all products congruent to A mod 8,192. Take the [last same-parity rival tile word](https://github.com/eliottcassidy2000/math/blob/3b610fbb82b437f6f364c52d74f2e40b80babb18/research/ramanujan-mondrian-24-mod4-certification-by-lift-depth.md): widths have their second bit flipped on {11,12,14,18} and are unchanged mod four elsewhere; half-heights are unchanged mod four. The four widths are odd, so the area congruence already fixes the corresponding half-heights to zero mod four. This is a condition on the reported tile word, not on the full coordinate digits.

If such a positive proposal exists, **some tile's area error is at least 1,032,192 normalized units**, strictly more than 23.2% of A. No attaining proposal or exact optimum is claimed. Unlike the [bit-14 veto](https://github.com/eliottcassidy2000/math/blob/932deddf365477956df1bcf63b99ee8c18fa7cbf/research/heraclitus_mondrian_24_fourteenth_bit_filtered_cycle_and_syndrome_cosets.md), the certificate permits all the area errors to be nonzero multiples of 8,192.

## Separate the tiles, but keep three conserved cross totals

Let (w,h) be a reference tile and (x,y) its proposal, with h and y in half-height units. In the contact pairing, both mixed packets have the correct total area, as does the proposed area packet:

    Σxh = Σyw = Σxy = 24A.

The axes need not form a nonoverlapping partition for these identities: it suffices that each axis is a contact potential with the fixed terminal values and that the opposite axis obeys the induced flow law. This is the same pairing as the [dual sweep and log stability](https://github.com/eliottcassidy2000/math/blob/76b35c699018fb66a38adfe3ca4ec296b9ea75f2/research/mondrian-plane-contact-dual-slice-and-log-pythagorean-stability.md) and [two-height positive area gap for the wrong parity](https://github.com/eliottcassidy2000/math/blob/43ebc28c968331cbd4e843b322c5d3a111e504f6/research/mondrian-24-positive-rival-eleven-percent-area-defect.md). Here the combination is **linear in these three packet totals**, so it can use the integer restrictions without square roots.

Use the integer local price

    L(x,y) = 500xh + 513yw − 510xy.

Its required sum is 24·503A. Relax all other coupling between tiles. For each tile, minimize L over the two side residue conditions, the product congruence, the box, and the candidate area-error cap 29A/125. If y is fixed, put g=gcd(y,8192). The product condition is impossible unless g divides A; otherwise x lies in one residue class modulo 8192/g. In this fixture g≤256 for every retained y, so that class is either consistent with the prescribed width mod four or disjoint from it. The area interval clips the allowed x to an interval, and L is affine in x. Thus only an endpoint is evaluated, in the correct direction for the sign of 500h−510y. The same argument supports other area caps or other integer prices.

The exact sum of the 24 independent minima exceeds the required conserved sum by **45,479,488** in the integer price units. Thus even this relaxation cannot accommodate the claimed area cap. Rounding the first violating area error to a multiple of 8,192 proves the bound. Dropping the cross totals altogether leaves each individual tile locally feasible under the cap; the contradiction is in their total cost, not a forbidden single tile.

## Exact replay

The coordinates are from the published [integer certificate](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/main/construction/rectangular24_coordinates.csv), and the three incidence pairings use the same directed graphs as the pinned two-height calculation.

```js

const T=[[1,0,0,768,11550],[2,768,0,1280,6930],[3,2048,0,14080,630],[4,2048,630,1408,6300],[5,3456,630,12672,700],[6,3456,1330,1584,5600],[7,5040,1330,11088,800],[8,5040,2130,1848,4800],[9,6888,2130,7700,1152],[10,14588,2130,1540,5760],[11,6888,3282,5775,1536],[12,12663,3282,1925,4608],[13,6888,4818,4200,2112],[14,11088,4818,1575,5632],[15,768,6930,1920,4620],[16,2688,6930,6720,1320],[17,9408,6930,1680,5280],[18,12663,7890,3465,2560],[19,2688,8250,2688,3300],[20,5376,8250,1792,4950],[21,7168,8250,2240,3960],[22,11088,10450,5040,1760],[23,0,11550,5376,1650],[24,7168,12210,8960,990]],A=4435200n,M=8192n,U=new Set([11,12,14,18]);
const ceil=(x,y)=>x>=0n?(x+y-1n)/y:x/y;
const floor=(x,y)=>x>=0n?x/y:(x-y+1n)/y;
const min=(x,y)=>x<y?x:y;
const max=(x,y)=>x>y?x:y;
function inv(a,m){let v=1n;for(let q=2n;q<=m;q*=2n)if(a*v%q!==1n)v+=q/2n;return v;}
const LB=[];
for(const [i,,,w0,H0] of T){
 const w=BigInt(w0),h=BigInt(H0/2),wl=(w+(U.has(i)?2n:0n))%4n;
 let lowest=null;
 for(let y=h%4n||4n;y<=6600n;y+=4n){
   const g=y&-y;if(A%g)continue;
   const period=M/g,k=(A/g*inv(y/g,period))%period;
   if(k%4n!==wl)continue;
   const l=max(1n,ceil(96n*A,125n*y)),u=min(16128n,floor(154n*A,125n*y));
   const x0=k+period*ceil(l-k,period), x1=k+period*floor(u-k,period);
   if(x0>x1)continue;
   const slope=500n*h-510n*y,x=slope<0n?x1:x0;
   const t=slope*x+513n*y*w;
   if(lowest===null||t<lowest)lowest=t;
 }
 if(lowest===null)throw Error("empty local set");
 LB.push(lowest);
}
const surplus=LB.reduce((a,b)=>a+b,0n)-24n*503n*A;
const step=8192n*(floor(29n*A,125n*8192n)+1n);
if(surplus!==45479488n||step!==1032192n)throw Error("dual certificate");

```
