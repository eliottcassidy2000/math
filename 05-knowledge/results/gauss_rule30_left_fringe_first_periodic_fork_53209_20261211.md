# Rule 30's left fringe first forks at width 53,209

2026-12-11. Companion to [Euclid's growing-cone window theorem](https://github.com/eliottcassidy2000/math/commit/5a2e3a953cb1dcf79d516f25ceee3fd162416a2c). The opposite rim is not just noninjective: its eventual orbit decomposition is computable by a time-column recursion. The first split into two distinct clocks with the same nonzero leading prefix occurs at width 53,209, far after the first period doublings.

Number bits from the *left nominal rim* of the growing cone, leftmost bit at index 0. The recurrence on any fixed prefix is
```
a_i(t+1) = a_(i−2)(t) XOR [a_(i−1)(t) OR a_i(t)]
```
with negative indices zero. Equivalently on width w use L(x)=((x<<2) XOR ((x<<1) OR x)) mod 2^w. This is the left-aligned crop; the opposite right rim has a different, invertible triangular rule. The recurrence follows by indexing both old and new left rims, which are displaced by two indices in the right-rim convention.

## Exact extension of a periodic clock

Take one recurrent orbit of the lower prefix, hold its time-zero phase fixed, and let p be its least period. Write b,a for its last two p-bit time columns (missing lower cells are zero). For the new column, start at spin z=0 or z=1, and apply the sequence of maps
```
z ↦ b_t XOR (a_t OR z),  t=0,…,p−1.
```
If a has a 1, this composition is constant, so exactly one initial spin gives a periodic extension. If a=0 and b has odd parity, the composition flips the spin: there is one orbit of period 2p over the old orbit, because taking p steps exchanges the two initial spins. If a=0 and b has even parity, both spins return and there are *two distinct* period-p orbits; the same old phase returns only at multiples of p, so time shifts cannot identify them. These cases exhaust all recurrent states by projection to the shorter prefix. Thus one can certify long widths by propagating the two time columns on each clock, rather than enumerating rows of width w.

## First forks and left-window information

For words whose nominal leftmost bit is 1, the complete event list through width 100,000 is:
```
width    event                   clock
4        period 2                r
9        period 4                r
30       period 8                r
401      period 16               r
53209    split, both period 16   r → r0,r1
58288    split, both period 16   r0 → r00,r01
72577    split, both period 16   r1 → r10,r11
87868    period 32               r01
```
At the first split the last two parent columns are (51760,0) in binary packing, with 51760 of weight six. The two child columns are 35872 and 29663, complements. The four leading-one orbits at width 100,000 have periods 16,32,16,16. The all-zero word is fixed; translating the first set bit simply shifts this leading-one recursion. Therefore there are 215,930 total recurrent orbits and exactly 3,645,658 recurrent words on the leftmost 100,000 positions, out of 2^100000 seed rows.

Every prefix reaches its finite recurrent set within 32w steps at w≤100,000: once the shorter prefix is periodic, a reset occurs within its period ≤32 if the previous column ever takes value 1. If it never does, the new spin is already on a periodic lift. Induct on width. Hence at and after time 3,200,000, the leftmost width-100,000 crop carries strictly less than 22 bits of support size, while the rightmost width-100,000 crop still distinguishes the entire seed. Nothing here asserts an all-width bound on the maximum left period or number of forks.

## Exact replay

The code scans all widths through 100,000 with binary time columns and cross-checks the leading-one recurrent state counts against direct row dynamics through width 13.

```js
function ext(b,a,p){
 const out=[];
 for(let start of [0n,1n]){
  let x=0n,u=start,v=b,w=a,bit=1n;
  for(let j=0;j<p;j++){if(u)x|=bit;u=(v&1n)^((w&1n)|u);v>>=1n;w>>=1n;bit<<=1n}
  if(u===start)out.push(x);
 }
 return out;
}
let states=[{p:1,b:0n,a:1n,id:"r"}],events=[];
const W=100000;
let total=2,orbits=2,profile=[0,1];
for(let i=1;i<W;i++){
 let next=[];
 for(let {p,a,b,id} of states){
  let s=ext(b,a,p);
  if(!s.length){events.push([i+1,"double",id,2*p,String(b)]);b|=b<<BigInt(p);a|=a<<BigInt(p);p*=2;
   s=ext(b,a,p);if(s.length!==2)throw Error("lift");s=s.slice(0,1);
  }else if(s.length>1){events.push([i+1,"split",id,p,String(b)]); }
  for(let j=0;j<s.length;j++)next.push({p,a:s[j],b:a,id:s.length>1?id+j:id});
 }
 states=next;const r=states.reduce((s,v)=>s+v.p,0);
 total+=r;orbits+=states.length;profile[i+1]=r;
 if(states.length>100)throw Error("too many");
}
if(total!==3645658)throw Error("cycle census");
for(let w=1;w<=13;w++){
 const M=(1<<w)-1,R=x=>((x<<2)^((x<<1)|x))&M;
 let counted=0;
 for(let x=1;x<=M;x+=2){
  let y=R(x),t=1;while(y!==x&&t<=M){y=R(y);t++;}
  if(y===x)counted++;
 }
 if(counted!==profile[w])throw Error("small direct replay");
}
console.log({events,states:states.map(x=>[x.id,x.p]),total,orbits});
```
