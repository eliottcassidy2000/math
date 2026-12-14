# Near-minimal switches force a nearby stretched Newton word

For an all-odd run of normalized prime half-gap differences, the [residue rigidity theorem](https://github.com/eliottcassidy2000/math/blob/8bd74a8f52c4f63eeeaf41761a2732dc5d445add/research/gilbreath_odd_run_pascal_residue_rigidity_20261214.md) gives a periodic binary prime-label word satisfying Δ^r b=1. The [joint equality classification](https://github.com/eliottcassidy2000/math/blob/7825cd06fc699756572246e7f7e0b291b000aa42/research/gilbreath_odd_run_joint_minority_switch_extremizers_20261214.md) says that minimum weight and minimum switches together force a block stretch with one alignment. Here is a stability statement for the distance to that class, with no dependence on the whole period.

Let P be the least power of two >r, Q=2^v₂(r), and suppose b has **minimum** weight w=P/2^popcount(r) for the specified label 1. Put A=w/Q. The cyclic 1-run count R is at least A; let s=R−A. If ℓ is the longest cyclic 1-run, then there is a joint extremizer b* with
```
   d_H(b,b*) ≤ 2[A(Q−ℓ)+Qs] ≤ 4Qs.
```
If there is even one full run, ℓ=Q, the bound improves to **2(Q−1)s**. The scale Qs is necessary: at r=3Q and any even Q there is a word with s=1 whose nearest joint extremizer is exactly Q edits away.

## Proof: pick one long run, then one retained lane

At minimum weight, the graph description of the 1s forces the bit at place Q to be a function of the low address modulo Q only. In particular no two 1s at separation Q are possible, so ℓ≤Q. Rotate the period so that a longest run starts at 0; rotation preserves the Newton equation. Then for every lane u mod Q, all 1s in that lane lie on one parity of aligned block indices, and for at least the ℓ lanes used by the longest run that parity is even (the block index 0). Call the even-parity lanes good.

Each lane is itself an order-r/Q Newton word because Δ^r=(1+S^Q)^(r/Q), and has exactly A ones: each must have at least A by the source minimum-weight bound on the compressed family, and their totals sum to QA. The total 1s in bad lanes is therefore at most A(Q−ℓ). The good-lane 1s are confined to some C≤R even blocks: a run of length ≤Q cannot meet two such blocks, since consecutive even blocks have an entire Q-block between them. Choose any good lane used by the longest run and stretch its A entries to Q cells each. Its block support lies among these C blocks and is a joint extremizer by the equality classification. The original support not retained is at most A(Q−ℓ)+Q(C−A). Both words have weight w, so double this for Hamming distance. Finally Rℓ≥AQ implies A(Q−ℓ)≤sℓ≤sQ.

When ℓ=Q all lanes are good. Write a_B for the number of original 1s in a nonempty aligned block B. Stretch a uniformly chosen lane. The expected loss of original 1s is Σ_B a_B(1−a_B/Q), at most (1−1/Q)Σ_B (Q−a_B) ≤(Q−1)s. Some lane achieves at most that loss. Both words have the same weight as before, giving the improved estimate.

For sharpness of the order, put r=3Q, P=4Q; thus A=1. Put 1s exactly at 0,…,Q/2−1 and 3Q/2,…,2Q−1. Each lane has exactly one 1 in its four-block period, hence satisfies Δ³=1. The word is a minimum-weight member and has s=1. No cyclic Q-block can meet both runs (the shorter separating gap already has Q zeros), so every stretched-singleton extremizer retains at most Q/2 of its 1s. A block including one entire run attains Q/2, proving distance exactly Q.

## Use and limits

The proof marks a **run alignment** and a **retained lane**, rather than using a shift that may independently optimize separate parts. The [curried Pascal boundary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) is the same distinction for a different response, and the [safe rotation clock](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/README.md) cautions that fixing a period alone fixes no distance. Here each excess cyclic switch *pair* has a uniform edit price at exact minimum minority weight. There is no claim for arbitrary heavier words, no assumed distribution of true prime classes within a period, and no upper bound on the length of an actual odd strip.

## Replay

137,850 minimum-weight words from orders 1–16 and the listed larger orders. The replay obtains the certifying stretch by explicitly trying lanes of the longest run. The equality classification supplies the fast enumeration of all minimum-weight words.

```js
const pc=x=>{let n=0;while(x){x&=x-1;n++}return n;};
function decode(r,word){
 let P=1;while(P<=r)P*=2;
 const Q=r&-r, a=Array.from({length:P},(_,i)=>(word>>>i)&1),W=pc(word), A=W/Q;
 let longest=0,anchor=0,R=0;
 for(let i=0;i<P;i++)if(a[i]&&!a[(i+P-1)%P]){
  R++;let h=0;while(a[(i+h)%P])h++;
  if(h>longest){longest=h;anchor=i;}
 }
 const s=R-A;
 const b=a.map((_,j)=>a[(anchor+j)%P]);let best=Infinity;
 for(let u=0;u<longest;u++){
  let z=0;
  for(let j=0;j<P;j++)z+=b[j]^b[j-j%Q+u];
  best=Math.min(best,z);
 }
 if(best>2*(A*(Q-longest)+Q*s)||best>4*Q*s||longest===Q&&best>2*(Q-1)*s)throw Error("stability");
 return {W,s,best,Q,longest,P};
}
function rec(r){
 let P=1;while(P<=r)P*=2;let free=[],ones=[];
 for(let j=0;(1<<j)<P;j++)((r>>j)&1?ones:free).push(j);
 const B=ones.map(j=>free.filter(i=>i<j));
 const E=B.reduce((a,b)=>a+(1<<b.length),0);
 let count=0,examples=[],rat=0;
 for(let m=0;m<2**E;m++){
  let word=0;
  for(let i=0;i<P;i++){
   let k=0,ok=true;
   for(let j=0;j<B.length;j++){
    let h=0;for(const v of B[j])h=2*h+((i>>v)&1);
    if(((m>>(k+h))&1)!==((i>>ones[j])&1))ok=false;
    k+=1<<B[j].length;
   }
   if(ok)word|=1<<i;
  }
  const a=decode(r,word);count++;
  if(a.s&&a.best/(a.Q*a.s)>rat){rat=a.best/(a.Q*a.s);examples=[word>>>0,a];}
 }
 return {r,count,rat,examples};
}
let sum=0;for(const r of [...Array.from({length:16},(_,i)=>i+1),24,25,26,27,28,30,31]){
 const R=rec(r);sum+=R.count;if([8,12,16,24,26,28,30].includes(r))console.log(R);
}
console.log({sum});
```
