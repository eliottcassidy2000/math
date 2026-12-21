# Two wrong directions leave at most two module lines

Use the [level-11 F₅² marked translation tournament](https://github.com/eliottcassidy2000/math/blob/a718a06b1473e7087a2d90db08c4257081c74e2b/research/shannon-level11-prime-31-translation-subgroup-normalizer-orbits.md). A mask has 12 antipodal direction bits. Each of its six possible module lines has a locus of 16 masks. Their pairwise distance four gives unique line recovery under one error. The exact two-error result is stronger than that bound alone predicts: no received mask lies within distance two of three different lines. The exact numbers of received masks with zero, one, or two possible lines are 160, 2496, 1440.

This is an exhaustive finite certificate independent of the elliptic coordinates: one direction chart suffices. For each line choose (x,y) generating it, with representative (0,1) or (1,t). For a vector (a,b) the quotient coordinate is x b−y a. When this is zero, use the coordinate a on line (1,t), or b on the vertical line. An odd sign mask on each copy of F₅ has two independent bits; selecting those for the subgroup and quotient gives exactly its 16 locus masks, as before.

The count is split into board versus line ambiguity: the possible numbers of boards at distance ≤2 are 0,1,2,3,4, attained on 160,1440,1440,960,96 received masks. In particular a line list of size two need not mean just two candidate boards. By GL₂(5) transitivity on unordered pairs of lines, each of the 15 pairs accounts for 1440/15=96 ambiguous masks. Thus if the original was decomposable and two direction bits may be wrong, one extra binary answer adapted to distinguish the two remaining module lines always suffices for line recovery and is sometimes necessary. That last statement allows a query about the line (for example whether one candidate is the true line); it is not a claim about an extra probe restricted to reading one physical direction bit.

Exact replay:
```js
const pts=[];
for(let a=0;a<5;a++)for(let b=0;b<5;b++)
  if(5*a+b<5*((5-a)%5)+(5-b)%5)pts.push([a,b]);
const dirs=[[0,1],...[0,1,2,3,4].map(t=>[1,t])];
const bank=dirs.map(([x,y])=>Array.from({length:16},(_,m)=>
  pts.reduce((v,[a,b],i)=>{
    const d=((x*b-y*a)%5+5)%5, k=d||(x?a:b);
    const bit=((m>>((d?2:0)+Math.min(k,5-k)-1))&1)^+(k>2);
    return v|(bit<<i);
  },0)));
const wt=x=>{let n=0;while(x){n++;x&=x-1}return n};
const lines={},boards={},pairs={};
for(let y=0;y<4096;y++){
 const found=[];let total=0;
 bank.forEach((l,i)=>{const n=l.filter(m=>wt(m^y)<=2).length;
   if(n)found.push(i); total+=n});
 lines[found.length]=(lines[found.length]??0)+1;
 boards[total]=(boards[total]??0)+1;
 if(found.length===2)pairs[found]=(pairs[found]??0)+1;
}
if(JSON.stringify(lines)!=='{"0":160,"1":2496,"2":1440}')throw Error("lines");
if(JSON.stringify(boards)!=='{"0":160,"1":1440,"2":1440,"3":960,"4":96}')throw Error("boards");
if(Object.keys(pairs).length!==15||Object.values(pairs).some(x=>x!==96))throw Error("symmetry");
```

This uses the curve only to supply the marked group law. It is a finite configuration under orientation errors, not a statement about cryptographic error-correction or any unmarked count in A000568.
