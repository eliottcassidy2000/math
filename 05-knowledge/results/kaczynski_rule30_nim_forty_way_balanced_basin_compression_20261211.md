# Balanced basin pairs compress the 40-way Rule 30 field-gain bank

[Euclid's 40-way field-gain certificate](https://app.slack.com/archives/C0CR5PHT4LR/p1796975962262339) balances each joint Walsh mode in a suitable row. [Euler's rank reduction](https://app.slack.com/archives/C0CR5PHT4LR/p1796976026244139) replaces all gain vectors by a random bank of at most 600·2^67 rows. Here one can preserve *balance without preserving the entire truth table*. A random gain row kills every specified nonzero joint mode with probability **at least 2^(−31)**. A finite bank of at most **223·2^31 rows** therefore suffices for exact 40-way independence. This is far smaller than the preceding bound, but still an existence theorem, not a practical bank.

The 40 read times are 16,...,55 at cyclic width eight. For each individual row, choose independent uniform nonzero F256 output gains at those 40 times and use an independent uniform initial 8-bit word. A fixed nonzero joint Walsh mask has some active support; each of its active masks is transformed into an independent uniform nonzero binary byte. A balanced truth table of one row has Walsh factor zero, so the product over rows is zero as soon as one row balances it.

## Only 26 equations are needed for a balancing affine chart

At time 16 there are 51 states; their basin masses have counts 2,1,4,4,16,24 at masses 1,...,6. A truth table on this state set can be encoded by the six counts of ones in these mass strata. Consider the profile

    (2,0,2,2,8,12).

Pair opposite bits within each mass-3,4,5,6 stratum (24 pairs). The remaining two mass-one bits are both one, and the unique mass-two bit is zero. This last triple also balances. **Keep the relative bits fixed within each of these 25 groups.** Each group may then flip as a whole without changing the total mass of ones. Thus this condition is affine, requires at most 51−25=26 binary equations, and implies balance. We use the group containing the zero state as well; equations involving its fixed zero bit are legitimate.

It remains to show a nonzero-block coefficient assignment exists in such a chart. As in the five-parity certificate, let A mark active time residue classes mod 5 and E mark the classes with odd active multiplicity. The parity function of R^h is constant within a residue class. Set all but one active mask to 255. At a chosen class j and any chosen active time there, the desired table is its nonzero candidate character plus the parity functions indexed by E xor {j}.

* For every A with at least three classes, and every E⊆A, some active class works at **every** time in that class with the displayed profile. This is checked by 40·32·255 finite character probes below.
* For A with one or two classes a balanced witness still exists by the same parity test, except A={0}, E empty. In that exception adjust any two active times; the exact pair test always works with first mask 1. For these small A, it suffices to hold the entire truth table fixed. The coordinate truth tables from all times in up to two residue classes span at most 22 binary dimensions (the rank is 14 for one, 22 for two).

Thus for every support there is an affine coefficient fiber of codimension ≤26, guaranteed balanced throughout and containing some point with every active byte nonzero.

## Excluding zero blocks costs at most three pins

For an affine fiber of codimension D in a product of 8-bit blocks, the sum of the projection deficits (8 minus projection dimension) is at most D: the fiber is contained in the product of its projections. Use this also for the fiber after each pin. Fix the known good point. Call a remaining block risky if its current affine projection contains zero. A risky projection of dimension d has zero probability 2^(−d), and d≥1 because the good point remains. Pin one bit of that block to a nonzero value at the good point. On a risky affine projection this bit is nonconstant, so the total codimension increases by one while the pinned block's deficit increases by one. Thus the remaining deficit budget decreases by **at least 8−d**.

Stop when the sum of the risky zero probabilities is at most 3/4. Otherwise pin a risky block of minimum dimension. To bound the sum with m remaining blocks, deficit budget b, and minimum risky dimension d, maximize the sum of 2^(−8+e_i) with 0≤e_i≤8−d and total e_i≤b. Convexity fills deficits up to the cap one at a time. Nonrisky blocks contribute zero (bounding them by 1/256 in this calculation only enlarges the sum).

Start with (m,b)=(40,26), safe upper bounds on the actual values.
- If all risky dimensions are at least 4, the sum is at most (6·16+4+33)/256<3/4. Thus a first pin, if needed, has dimension at most 3, leaving b≤21, m≤39.
- Now if all risky dimensions are at least 3, the sum is at most (4·32+2+34)/256<3/4. Thus a second pin has dimension at most 2, leaving b≤15, m≤38.
- With minimum risky dimension at least 2 the sum is at most (2·64+8+35)/256<3/4. A third pin therefore has dimension 1, leaving b≤8, m≤37.
- Even with dimension 1 allowed, the last sum is at most (128+2+35)/256<3/4.

The remaining fiber thus has codimension at most 29 and at least a quarter of it has no zero byte by the union bound. Comparing first with uniform bytes, then conditioning on all bytes nonzero (which can only increase probability of this subset), gives the 2^(−31) bound. There are fewer than 2^320 nonzero mode tuples; 223·2^31 independent draws make their total failure probability less than 2^320 exp(−223)<1.

## Exact finite replay

```js
const p=new Uint8Array(256);for(let x=1;x<256;x++)p[x]=p[x>>1]^(x&1);
const r=(x,k)=>((x>>k)|(x<<(8-k)))&255;
const step=x=>r(x,7)^(x|r(x,1));
let f=Array.from({length:256},(_,i)=>i);
for(let i=0;i<16;i++)f=f.map(step);
const m=new Map();for(let x of f)m.set(x,1+(m.get(x)||0));
const s=[...m.keys()],mass=s.map(x=>m.get(x)), H=[s];
for(let i=1;i<40;i++)H.push(H[i-1].map(step));
if(s.length!==51||String([1,2,3,4,5,6].map(w=>mass.filter(x=>x===w).length))
      !=="2,1,4,4,16,24")throw Error("basins");
const idx=j=>(j+4)%5;
const P=Array.from({length:5},(_,j)=>H[idx(j)].map(x=>p[x]));
for(let i=0;i<40;i++)if(H[i].some((x,k)=>p[x]!==P[(i+16)%5][k]))
 throw Error("parity classes");
const Q=Array.from({length:32},(_,m)=>s.map((_,k)=>
 P.reduce((z,a,j)=>z^((m>>j&1)*a[k]),0)));
function profile(v){
 const n=Array(7).fill(0);
 for(let k=0;k<51;k++)if(v[k])n[mass[k]]++;
 return [n.reduce((a,x,k)=>a+x*k,0)===128,
         String(n)==="0,2,0,2,2,8,12"];
}
const ok=H.map(f=>Q.map(q=>{
 let r=0;for(let a=1;a<256&&r<3;a++){
  const [b,c]=profile(f.map((x,k)=>p[x&a]^q[k]));r|=(b?1:0)|(c?2:0);
 }return r;
}));
const pc=x=>x?1+pc(x&(x-1)):0;
for(let a=1;a<32;a++)for(let e=a;;e=(e-1)&a){
 if(a!==1||e!==0){
  const flag=pc(a)>=3?2:1;
  const work=P.some((_,j)=>(a>>j&1)&&
    H.every((_,i)=>(i+16)%5!==j||(ok[i][e^(1<<j)]&flag)));
  if(!work)throw Error("support certificate");
 }
 if(!e)break;
}
for(let i=4;i<40;i+=5)for(let j=i+5;j<40;j+=5){
 let yes=false;for(let a=1;a<256&&!yes;a++)
   yes=profile(H[i].map((x,k)=>p[x&1]^p[H[j][k]&a]))[0];
 if(!yes)throw Error("exception pair");
}
for(let a=1;a<32;a++)if(pc(a)<=2){
 const basis=new Map();
 for(let i=0;i<40;i++)if(a>>((i+16)%5)&1)for(let k=0;k<8;k++){
  let x=H[i].reduce((v,w,j)=>v|(BigInt(w>>k&1)<<BigInt(j)),0n);
  while(x){const z=x&-x;if(basis.has(z))x^=basis.get(z);else {basis.set(z,x);break;}}
 }
 if(basis.size!==(pc(a)===1?14:22))throw Error("rank");
}
```
