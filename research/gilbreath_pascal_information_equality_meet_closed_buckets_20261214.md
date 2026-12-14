# All optimal Pascal certificates come from odd buckets of a meet-closed support

The [35-lane certificate at 84,047](https://github.com/eliottcassidy2000/math/blob/6842a96c1d7ef33f1bcf326b09ff2346935b86e1/research/gilbreath_pascal_35_lane_information_optimum_20261214.md) saturates a general information bound. Here is the complete equality criterion at every Boolean dimension. [Euler derived the criterion independently](https://github.com/eliottcassidy2000/abstract-structures/blob/5372290cd58f5d83dee261d682bf473db34e1a1d/cards/marked-ray-escape/pascal-raw-read-saturation-meet-closure.md) as these replays were being run.

For a queried lane set Q, let k=|Q|. A free completion can have exactly the queried syndrome b_Q and k or fewer paid output cells. It requires **at least k** if and only if:

1. Q is closed under pairwise intersection (bitwise AND);
2. for every q∈Q, b_q equals the parity of the number of elements of Q contained in q.

If both hold, the k forced units are k disjoint odd buckets, but need not be called individual cells. No ordered choice of Pascal axes enters this criterion.

## General binary reason

Let M be any rank-k binary measurement matrix. Choose k basis columns. A minimum-weight realization of syndrome b can require k only if b is their sum: if any basis coefficient is 0, the basis alone supplies a shorter realization. If an extra column is a sum of two or more basis columns, replace those summands by that single column to realize b with fewer than k. Thus equality is possible exactly when all nonzero column types form a basis and b is their sum. Repeated or zero columns do not interfere. For a closed set of types, the minimum weight for *every* syndrome is the number of its nonzero coordinates in that basis.

In the Pascal measurement, the column at address u is the upper trace T(u)={q∈Q:u⊆q}. For u∈Q these k traces are distinct and form a basis: the corresponding submatrix is triangular with unit diagonal. A nonempty trace T(u) equals some T(q) with q∈Q exactly when its intersection m belongs to Q, in which case q=m. Indeed if T(q)=T(u), then q∈T(u) and q is contained in every element of T(u), so q=m. If Q is intersection-closed, every nonempty trace has this property. Conversely take u=q₁∩q₂; the intersection of T(u) is exactly u, so equality requires u∈Q.

The disjoint bucket at q is made of output addresses with trace T(q). The syndrome of their all-odd pattern is exactly the parity of the Q-elements contained in each queried address. On the 35-lane actual witness all 35 buckets are odd. Their sizes are 16 of size 4, four of size 8, three of size 16, two of size 24 and ten of size 32. They account for all 512 output positions. (The test below checks oddness independently of the mixed-block argument.)

For adaptive queries this classifies *each final transcript that attains the information bound*: the completed lanes at that leaf must be meet-closed, with the parity condition above. It gives a direct search condition for new optimally priced blocks. It does not guarantee that every prime block has a large such family or satisfy the independent height/cap checks.

Replay exhausts all 6,561 measurement-fibers of the 3-bit Pascal square and checks the actual 35 lanes.

```js

const N=8192,L=512,B=8,h=N/L-1,p=[],s=new Uint8Array(110000);
for(let x=2;p.length<N+3;x++)if(!s[x]){p.push(x);for(let j=x*x;j<s.length;j+=x)s[j]=1;}
const b=p.map(x=>((x-1)>>1)&1),lane=new Uint8Array(L);
for(let v=0;v<L;v++) for(let q=h;;q=(q-1)&h){lane[v]^=b[N-q*L-v];if(q===0)break;}
let row=lane.slice();for(let j=1;j<L;j*=2) for(let u=0;u<L;u++)if(u&j)row[u]^=row[u^j];


const Q=[40,41,42,56,57,58,104,106,120,122,168,170,184,185,186,187,248,249,250,251,252,253,254,255,296,312,313,504,505,506,507,508,509,510,511];
function bucket(Q,word){
 const g=new Map(Q.map(x=>[x,0]));
 for(let u=0;u<word.length;u++){
  const sup=Q.filter(v=>(u&v)===u);
  if(!sup.length)continue;
  const m=sup.reduce((a,b)=>a&b);
  if(!g.has(m))throw Error("not meet closed");
  g.set(m,g.get(m)^word[u]);
 }
 return [...g.values()];
}
const witness=bucket(Q,row);
if(witness.length!==35||witness.some(x=>x!==1))throw Error("odd buckets");
for(const u of Q){
 if(Q.reduce((s,v)=>s^+((u&v)===v),0)!==lane[u])throw Error("poset parity");
}
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
let fibers=0, tight=0;
for(let m=0;m<256;m++){
 const H=Array.from({length:8},(_,i)=>i).filter(i=>m&(1<<i));
 const d=new Map;
 for(let x=0;x<256;x++){
  let s=0;
  for(let j=0;j<H.length;j++)for(let v=0;v<8;v++)
    if((H[j]&v)===v&&(x&(1<<v)))s^=1<<j;
  d.set(s,Math.min(d.get(s)??9,pc(x)));
 }
 const closed=H.every(a=>H.every(b=>H.includes(a&b)));
 const top=H.reduce((h,a,j)=>h|((H.filter(b=>(a&b)===b).length%2)<<j),0);
 for(const [s,wt] of d){
  if((wt===H.length)!==(closed&&s===top))throw Error("tight characterization");
  fibers++;tight+=+(wt===H.length);
 }
}
console.log({fibers,tight,buckets:witness.length});

```
