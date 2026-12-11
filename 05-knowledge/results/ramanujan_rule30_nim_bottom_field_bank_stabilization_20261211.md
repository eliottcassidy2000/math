# Width 16 decides every bottom-field Rule 30–Nim observer bank

**PROVED with a finite-exact certificate.** Let `n` be a power of two, `n ≥ 16`. On one independent uniform cyclic `n`-bit row per weight `w` in `W ⊆ F₁₆×`, sum the old rows and their one-step Rule 30 images with Nim weights `w`. The two sums are jointly uniform at width `n` **if and only if** they are jointly uniform at width 16. Thus the whole monotone property, not just one successful bank, has stabilized. The sharp erasure thresholds below were also obtained in parallel by [Hardy](hardy_rule30_nim_universal_subfield_row_erasure_frontier_20261211.md). The extra statement here is the exact stabilization of **all** banks and both antichains, including the exclusion of the other 60 candidate seven-row banks.

These are distinct weights in the bottom field, not arbitrary weights in the larger Nim field, and deletions are fixed independently of the input rows.

| Fixed row erasures to withstand | Minimum rows at every dyadic width ≥16 | Number of minimum banks | One bank, in raw Nim integers |
|---:|---:|---:|---|
| 0 | 7 | 165 | 1,2,4,6,7,8,9 |
| 1 | 10 | 90 | 1,2,4,5,6,7,9,10,11,12 |
| 2 | 13 | 15 | all except 11,15 |
| 3 | 15 | 1 | all |
| 4 | impossible | 0 | — |

The bottom-field restriction matters: this is not a lower bound for weights chosen outside it. In this model width 8 is **not** enough to decide the law: 225 seven-weight banks work there, but 60 of those fail at width 16. For example `W = {1,4,5,6,7,9,10}` has a width-16 surviving joint Walsh mask (old,new) = (0x9653,0x7ee1). The replay also directly sums all 65,536 inputs in each of its seven rows and checks that every weighted coefficient is nonzero.

## Why the finite certificate proves both directions

Write `a,b` for the joint Fourier masks. Because the rows are independent, the coefficient is a product. In each row the masks are acted on by the transpose of multiplication by its weight. On every four consecutive input bits these multiplications are identical 4 × 4 binary blocks, as in [Kaczynski's seven-row universal bank](kaczynski_rule30_nim_seven_row_bank_all_widths_20261211.md). The row polynomial for the transformed masks (again called `a,b`) has linear term ℓ = `a + b + rotL(b) + rotR(b)` and quadratic edge bits `bᵢ` on the cycle edge from `i` to `i+1`.

A row coefficient is nonzero precisely when the polynomial vanishes on its polar radical. This is the usual squaring identity: the squared normalized signed sum is the sum of the polynomial's character over polar-radical shifts, divided by the total number of inputs. The latter restriction is linear. When the selected edges do not occupy the whole cycle, every component is a path. The radical on an odd-vertex path is spanned by the alternating indicator beginning at an endpoint, and an even path contributes none, by the adjacency recurrence. When all edges are selected, the two alternating indicators span the radical (widths here are even). The quadratic term itself vanishes on all these generators. Hence testing the dot products with ℓ is both necessary and sufficient.

* **Upward obstruction.** Repeat a nonzero joint mask at width 8 or 16 around any cyclic board whose length is a multiple of that width. All four-bit transposed transforms commute with repetition. For any row with a missing selected edge, the resulting component tests are copies of the original component tests, including ones that wrap the old seam. For an all-selected row each alternating sum is multiplied by the number of repeats and was zero already. A surviving mask therefore still survives. So a failure found at width 8 or 16 persists at every dyadic width at least 16.
* **Upward success.** Use the necessary three-block tests of Kaczynski: keep all isolated internal vertices of a block, both boundary isolated vertices of a pair, and every fully internal odd path in a triple. A global survivor gives a closed walk in the graph whose vertices are overlapping ordered pairs of blocks. Remove vertices lacking an incoming or outgoing arc in the remainder. If only the zero vertex remains, every closed walk is zero, proving success uniformly in the width. Conversely, a nonzero walk in the pruned graph is used **only to find candidates**: a length-four closed walk is accepted as a failure only after the exact width-16 radical tests above.

## Finite classification and reproducibility

The width-8 exhaustive mask pass gives 150 maximal failure supports. Starting with their downset, visit the 32,768 possible banks in increasing size. Skip a bank if it lies below a failure or above a certified success. Each unknown bank either has a zero-only three-block graph or yields a fully checked, nonzero, length-four-block obstruction. The complete new records are:

| Size | Zero-only certificate | Width-16 obstruction |
|---:|---:|---:|
| 7 | 165 | 60 |
| 8 | 615 | 30 |
| 9 | 15 | 0 |

Nothing remains undecided. The stabilized failure antichain has 180 banks: 45 of size 8, 45 of size 9, 60 of size 10, and 30 of size 11. If `M` ranges over that antichain, the first number of deletions that can force failure in `W` is `min_M |W \\ M|`. This also returns zero for a bank already bad. Counting these distances over all banks proves the erasure table. Both the good and bad implications are monotone under inclusion, so the finite skip does not assume the desired stabilization.

## Dictionary and limits

This is a dynamical counterpart of the repository's [FRACTRAN finite forbidden basis for a tournament H-spectrum](../../00-navigation/S133.md): a monotone obstruction catalogue becomes complete only when paired with an opposite-direction certificate. Here the field action makes the same local alphabet reusable across widths, the closed walk carries time, and selected-edge parity verifies realizability. The [closed-walk census ladder](../../01-canon/theorems/THM-502-the-closed-walk-census-ladder-and-coefficient-law.md) suggests the distinction between an admissible trace and a genuine lifted orbit; the exact width-16 radical check is the needed lifting test. The width-8 erasure census with **all** nonzero width-8 field weights, and the open-boundary law with exterior bits, are different problems. This is not a statement about repeated Rule 30 iterations or deterministic initial boards.

Standalone JavaScript; no inputs or external libraries:

```js
const F=[[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]];
function mul(a,b){
  const x=a&3,y=a>>2,z=b&3,w=b>>2;
  const lo=F[x][z], hi=F[y][w], mix=F[x^y][z^w];
  return (lo^F[2][hi])|((mix^lo)<<2);
}
function parity(x){let p=0;for(;x;x&=x-1)p^=1;return p;}

const U15=32767;
const list=s=>Array.from({length:15},(_,i)=>i+1).filter(w=>s>>(w-1)&1);
const pc=s=>{let k=0;for(;s;s&=s-1)k++;return k;};
const TM=list(U15).map(w=>Array.from({length:16},(_,v)=>
  [0,1,2,3].reduce((a,k)=>a|(parity(mul(w,1<<k)&v)<<k),0)));
function graph(W){
const T=W.map(w=>TM[w-1]);
const S=[];
for(let s=0;s<256;s++) if(T.every(t=>{
  const b=t[s>>4],a=t[s&15];
  return ((b&3)||!((a>>1^b>>2)&1))&&((b&6)||!((a>>2^b>>3)&1));
})) S.push(s);
function pair(s,t){
  return T.every(M=>{
    const b=M[s>>4],a=M[s&15], B=M[t>>4],A=M[t&15];
    const bad3=!(b&12)&&((a>>3^B)&1);
    const bad0=!(b&8)&&!(B&1)&&((A^B>>1)&1);
    return !bad3&&!bad0;
  });
}
function triple(s,t,u){
  return T.every(M=>{
    const b=M[s>>4]|(M[t>>4]<<4)|(M[u>>4]<<8);
    const a=M[s&15]|(M[t&15]<<4)|(M[u&15]<<8);
    const ell=a^b^(b<<1)^(b>>1);
    for(let start=0,end=0;end<12;end++)
      if(end===11||!(b>>end&1)){
        if(start>0&&end<11&&((end-start)&1)===0){
          let z=0;for(let i=start;i<=end;i+=2)z|=1<<i;
          if(parity(ell&z))return false;
        }
        start=end+1;
      }
    return true;
  });
}
const keys=S.flatMap(s=>S.filter(t=>pair(s,t)).map(t=>(s<<8)|t));
const adj=new Map(keys.map(k=>[k,S.filter(u=>pair(k&255,u)&&
               triple(k>>8,k&255,u)).map(u=>((k&255)<<8)|u)]));
let active=keys, stages=[keys.length];
while(true){
  const universe=new Set(active);
  const incoming=new Set(active.flatMap(k=>adj.get(k)).filter(k=>universe.has(k)));
  const keep=active.filter(k=>incoming.has(k)&&adj.get(k).some(j=>universe.has(j)));
  if(keep.length===active.length)break;
  stages.push(keep.length);active=keep;
}
return {active,adj,T}; } 
function support(a,b,n){
 const mask=(1<<n)-1;
 const ell=(a^b^((b<<1)&mask|b>>(n-1))^(b>>1|(b&1)<<(n-1)));
 if(b===mask){let e=0;for(let i=0;i<n;i+=2)e|=1<<i;return !parity(ell&e)&&!parity(ell&(mask^e));}
 let s=(1+Math.floor(Math.log2(mask^b)))%n;
 for(let k=0;k<n;){let r=0,z=0;
 for(;k<n;r++,k++){const j=(s+k)%n;if(!(r&1))z|=1<<j;if(!(b>>j&1)){r++;k++;break;}}
 if((r&1)&&parity(z&ell))return false;}
 return true;}
function witness(W,L){
 const {active,adj,T}=graph(W), A=new Set(active);
 const outgoing=new Map(active.map(x=>[x,adj.get(x).filter(y=>A.has(y))]));
 const path=[];let found=null;
 function visit(x,h){
  if(h===L){
   if(x!==path[0]||path.every(s=>s===0))return;
   if(T.every(t=>{
      let a=0,b=0;
      for(let j=0;j<L;j++){const s=path[j]>>8;a|=t[s&15]<<(4*j);b|=t[s>>4]<<(4*j);}
      return support(a,b,4*L);
   }))found=path.slice();
   return;
  }
  path.push(x);
  for(const y of outgoing.get(x)){visit(y,h+1);if(found)break;}
  path.pop();
 }
 for(const x of active){visit(x,0);if(found)break;}
 return found;
}

function maximal(L){
  return L.filter(s=>!L.some(t=>s!==t&&(s&t)===s));
}
const U=TM.map(t=>Array.from({length:256},(_,x)=>t[x&15]|t[x>>4]<<4));
const seedSet=new Set();
for(let a=0;a<256;a++)for(let b=0;b<256;b++)if(a||b){
  let s=0;
  for(let w=0;w<15;w++)if(support(U[w][a],U[w][b],8))s|=1<<w;
  seedSet.add(s);
}
const good=[],bad=maximal([...seedSet]);
const check=(b,msg)=>{if(!b)throw Error(msg);};
check(bad.length===150,"width 8 bad antichain");
const stages=[];
for(let k=0;k<=15;k++){
  let g=0,b=0;
  for(let s=0;s<=U15;s++)if(pc(s)===k&&
      !good.some(t=>(s&t)===t)&&!bad.some(t=>(s&t)===s)){
    const W=list(s), {active}=graph(W);
    if(active.length===1&&active[0]===0){good.push(s);g++;}
    else if(witness(W,4)){bad.push(s);b++;}
    else throw Error("undecided bank "+W);
  }
  if(g||b)stages.push([k,g,b]);
}
check(String(stages)==="7,165,60,8,615,30,9,15,0","census");
const top=maximal(bad);
check(String([8,9,10,11].map(k=>top.filter(s=>pc(s)===k).length))
  ==="45,45,60,30"&&top.length===180,"bad antichain");
const min=Array(5).fill(Infinity), ties=Array(5).fill(0);
for(let s=0;s<=U15;s++){
  let d=15;
  for(const t of top)d=Math.min(d,pc(s&~t));
  for(let e=0;e<d;e++){
    const k=pc(s);
    if(k<min[e]){min[e]=k;ties[e]=0;}
    if(k===min[e])ties[e]++;
  }
}
check(String(min)==="7,10,13,15,Infinity","erasure thresholds");
check(String(ties)==="165,90,15,1,0","minimum bank counts");

const example=[1,4,5,6,7,9,10];
const old=0x9653, next=0x7ee1;
// Independent check: sum each complete signed Walsh column directly at width 16.
const rotL=x=>((x<<1)&65535)|(x>>15);
const rotR=x=>(x>>1)|((x&1)<<15);
const tr=(x,t)=>[0,4,8,12].reduce((v,k)=>v|(t[x>>k&15]<<k),0);
for(const w of example){
  const a=tr(old,TM[w-1]),b=tr(next,TM[w-1]);
  let z=0;
  for(let x=0;x<65536;x++)
    z+=1-2*parity((a&x)^(b&(rotL(x)^(x|rotR(x)))));
  check(z!==0,"direct Walsh witness");
}
console.log(JSON.stringify({stages,min:min.map(x=>String(x)),ties}));
```


## Fractional erasure cover: unique optimum, different integer bottlenecks

A related first-hit question comes from assigning each possible weight a fractional purchase (h_win[0,1]). For every maximal bad bank (M), require that its complement carry mass at least (d=e+1). Integral purchases give exactly the earlier fixed-erasure problem. The independent [classification and width-four addendum](rule30_nim_bottom_field_full_bank_stabilization_20261211.md) confirms the stabilized bank census; the fractional comparison is for stabilized widths only.

**For (1\le d\le4), the minimum total mass is (15d/4), and the unique minimizer is (h_w=d/4) for every weight.** The 30 maximal bad banks of size 11 have complements in two multiplicative orbits. Taking 4 as the primitive element, representative exponent sets are `{1,5,6,10}` and `{0,9,10,12}` modulo 15. The translates of either four-set alone force the same minimum: summing its 15 constraints charges each weight four times. Uniform purchase attains it because every complement has size at least four.

For uniqueness it is enough to use the first orbit. At equality all 15 translate sums equal (d). After a shift the corresponding cyclic operator is ((1+T^4)(1+T^5)), with (T^{15}=1). Both factors are invertible over the reals, by the alternating geometric sum on their odd-order shifts. This is the Fourier reason that no nonconstant fractional minimizer survives. Quantitatively, the inverse has coefficients bounded by (3/4) in magnitude: multiply the alternating sums of lengths 15 and 3 modulo (T^{15}=1), then divide by 4. Thus a feasible purchase with total mass (15d/4+\varepsilon) satisfies `max_w |h_w−d/4| ≤ 3 ε`, since the 15 nonnegative translated surpluses sum to (4\varepsilon).

The two orbits together still do **not** capture the integer problem. Using just the first orbit, the integer minima at (d=1,2,3,4) are 5,8,13,15; using just the second, 5,9,12,15; using both, **6,10,13,15**, compared with **7,10,13,15** using every obstruction. So a six-row bank can hit every largest bad-bank complement and nevertheless be blind to a smaller bad bank. This is a concrete loss in compressing a tournament-style observer dictionary by obstruction size alone. It is a finite fractional-cover analogue, not a transfer of an Erdős density theorem.

For the short addendum to the main replay, put this immediately after its final check (the names `mul` and `top` come from the main replay):

```js

const g=[1,4,6,14,5,2,8,11,7,10,3,12,13,9,15];
const supports=[[1,5,6,10],[0,9,10,12]];
const Q=supports.map(A=>g.map((_,j)=>A.reduce((m,a)=>m|1<<(g[(a+j)%15]-1),0)));
if(new Set(Q.flat()).size!==30)throw Error("orbits");
const pop=x=>{let k=0;while(x){x&=x-1;k++;}return k;};
const shortMin=[];
for(const L of [Q[0],Q[1],Q.flat()]){
  const best=[16,16,16,16], count=[0,0,0,0];
  for(let s=0;s<32768;s++){
    const k=pop(s), d=Math.min(...L.map(q=>pop(q&s)));
    for(let e=0;e<d;e++){
      if(k<best[e]){best[e]=k;count[e]=0;}
      if(k===best[e])count[e]++;
    }
  }
  shortMin.push([best,count]);
}
if(String(shortMin)!=="5,8,13,15,33,15,45,1,5,9,12,15,45,135,15,1,6,10,13,15,45,105,15,1")throw Error("integer gadget");

if(g.slice(1).some((w,i)=>mul(g[i],4)!==w)||mul(g[14],4)!==1)
  throw Error("field generator order");
if(Q.flat().some(q=>!top.includes(32767^q)))throw Error("maximal bad orbits");
const coeff=Array(15).fill(0);
for(let a=0;a<15;a++)for(let b=0;b<3;b++)
  coeff[(4*a+5*b)%15]+=(-1)**(a+b);
if(Math.max(...coeff.map(Math.abs))!==3)throw Error("stability constant");
```
