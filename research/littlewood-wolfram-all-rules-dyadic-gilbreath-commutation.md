# All 256 elementary rules against the Gilbreath dyadic separator

This is a comparison of local update rules, not a resolution of either Rule 30 center-column question on periodicity or frequency. The [Wolfram prize site](https://rule30prize.org/) specifies the single-seed problem; use the usual [elementary rule numbering](https://reference.wolfram.com/language/ref/CellularAutomaton.html).

Let D be adjacent XOR, exactly the parity reduction of the absolute-difference step, and let h be a power of two with h≥4. Then D^h=1+S^h over F₂, where S shifts one place. For an elementary rule f, the local discrepancy between first applying f and first applying D^h is

    δ_f(u,v)=f(u)+f(v)+f(u+v),

where u,v are the binary triples h places apart. They are independent test inputs because the two neighborhoods are disjoint. Thus exactly the eight linear truth tables commute on all tapes: δ=0 is precisely additivity, including f(0)=0. The 256 rules give exactly 32 distinct discrepancy truth tables, one per coset modulo the eight linear rules. This is a local symmetry test; it does not estimate the sequence of consecutive-prime signs.

## A complete counting classification

For n consecutive agreeing reads, use two free binary input strands of length n+2 separated by h≥n+2 in the physical tape. The paired column alphabet has four symbols; memory of the last two paired columns gives a 16-state directed graph. A triple of consecutive paired columns x,y,z is legal iff the corresponding discrepancy δ_f is zero. The exact number of agreeing paired words is the total number of length-n walks in that graph. For each rule the resulting sequence satisfies the characteristic recurrence of its 16×16 adjacency matrix. Two rules therefore have identical sequences for all n if their first 32 counts, starting at n=0, agree: take the block diagonal of their two matrices and apply Cayley–Hamilton.

The exact replay below gives **21 different length-count sequences**. The representative numbers and class sizes are
```
(0,8) (1,8) (2,16) (3,24) (4,8) (5,8) (6,16)
(7,24) (8,16) (9,16) (10,8) (12,24) (13,16) (14,8)
(15,8) (18,8) (19,8) (22,8) (25,8) (28,8) (29,8).
```
There are 16 rules in the rule-13 class that allow two consecutive agreeing reads but never three. For one read, the eligible counts out of 64 paired words are 0,18,22,24,40,42,46,64, achieved by 8,56,8,56,56,8,56,8 rules respectively.

## Rule 30: the defect is a binary rectangle

Writing f(l,c,r)=l+c+r+cr over F₂ cancels every linear term in the discrepancy. What survives is the determinant of the two paired columns at the center and right. Two nonzero binary columns have determinant zero exactly when they are equal. Thus the three nonzero symbols may follow themselves, and can change to a different nonzero symbol only across an intervening zero column. The leftmost input column pair is unconstrained, giving a factor four. If g_n counts the walks on the remaining n+1 paired columns, then

    g_0=4, g_1=10, g_(n+2)=2g_(n+1)+2g_n.

In particular Rule 30 passes one free test with probability 5/8; the n-read count is 4g_n and the probability is g_n/4^(n+1). It lies in the 24-rule count class represented by 12. The determinant is also the natural two-shore rectangle test in a binary cross-arc chart. This comparison does not turn the odd-prime input into free bits or control the Rule 30 center column.

Exact JavaScript replay:
```javascript
const groups=new Map;
const bit=(r,l,c,a)=>(r>>(4*l+2*c+a))&1;
for(let r=0;r<256;r++){
  const adj=Array.from({length:16},()=>[]);
  for(let x=0;x<4;x++)for(let y=0;y<4;y++)for(let z=0;z<4;z++){
    const a=w=>(w^(w>>1))&1;
    const diff=bit(r,x>>1,y>>1,z>>1)^bit(r,x&1,y&1,z&1)^bit(r,a(x),a(y),a(z));
    if(!diff)adj[4*x+y].push(4*y+z);
  }
  let dp=Array(16).fill(1n),seq=[];
  for(let n=0;n<32;n++){
    seq.push(dp.reduce((s,x)=>s+x,0n));
    dp=adj.map(row=>row.reduce((s,i)=>s+dp[i],0n));
  }
  const key=seq.join(); if(!groups.has(key))groups.set(key,[]);
  groups.get(key).push(r);
}
console.log([...groups.values()].map(x=>[x[0],x.length]));
```
