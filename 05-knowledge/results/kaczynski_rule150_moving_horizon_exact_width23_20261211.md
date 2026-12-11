# Width 23 needs exactly fourteen moving physical reads

2026-12-11. [Hadamard's fourteen-row seed](hadamard_additive_physical_tap_dyadic_schedule_lift_20261211.md) at width h=23 is optimal, even for an adaptive physical site schedule. A thirteen-row decoder would need thirteen independent rows, but its second and fourth observations are forced to be identical. The proof reduces to four possible two-dimensional nuisance spaces, not a search over complete schedules.

Work over F_2 with C=F_24(X+1)=X^16(X+1)^7 and R=F_2[X]/C. Row j at site i is X^j F_i(X+1). To recover after T=13 rows, the row span has to contain (X^12)R, which has dimension 11. Projecting modulo X^12 therefore leaves rank at most two. In the first four slots the projected valuations are either j+0,j+2,j+4,or j+8, so are nonzero. The even and odd slots already force rank at least two. Thus the full thirteen rows would have to be independent.

Represent a polynomial by the integer with lth bit its X^l coefficient. In the table the left column lists all possible projected spaces on slots 0,1,2,3 of dimension at most two; the right column is the full (unprojected) row in both slots 1 and 3, irrespective of which physical sites produce it.

| Projected space | Common rows at slots 1 and 3 |
|--|--:|
| {0,4,8,12} | 8 |
| {0,4,2056,2060} | 2754568 |
| {0,8,1028,1036} | 8 |
| {0,1028,2056,3084} | 2754568 |

Here is a tiny reproduction of the table; before each slot, only keep the two-dimensional spans or their subspaces. It uses only residues of the first four slots, and afterward reads the original row.

```js
const h=23,mask=(1<<12)-1,degree=x=>31-Math.clz32(x);
const rem=(a,b)=>{while(a && degree(a)>=degree(b))a^=b<<(degree(a)-degree(b));return a};
let u=0,v=1,F=[];
for(let i=1;i<=h;i++){F.push(v);[u,v]=[v,(v<<1)^v^u];}
const C=v, rows=Array.from({length:4},(_,j)=>F.map(f=>rem(f<<j,C)));
let spaces=[[0]];
for(let row of rows){
  const next=new Map();
  for(let S of spaces)for(let x of new Set(row.map(z=>z&mask))){
    let W=S.includes(x)?S:S.concat(S.map(y=>x^y)).sort((a,b)=>a-b);
    if(W.length<=4)next.set(W.join(),W);
  }
  spaces=[...next.values()];
}
for(let S of spaces)console.log(S, [1,3].map(j=>[
  ...new Set(rows[j].filter(x=>S.includes(x&mask)))
]));
```

Every case has a duplicate observation and is impossible. Fewer rows are ruled out by the same dimension and valuation argument (the unrestricted parity floor is 12, and the first physical row already survives below its target ideal). The fourteen-row seed supplies the upper bound. For an adaptive decoder, fix the zero observation path; the finite-seed exterior-control argument realizes the indistinguishable pair for precisely that path. Thus the sharp value is 14 physical rows versus 12 for arbitrary parity, even without limiting how many times the tap moves. The doubled schedules are upper bounds, not claimed exact at larger widths.
