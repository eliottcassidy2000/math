# Nine Latin cell reads certify a constant-direction register

Consider one ternary order-four block of the [four-affine-direction dictionary](https://github.com/eliottcassidy2000/math/blob/5674357b8caf12527f1817ae8723f3a717742dad/research/split-witt-four-affine-directions-latin-hypercubes.md) on a fixed linear Q₁₆ shore. Its constant-direction-zero partner is the table F₀(a,b,c)=a+b+c over F₂². The unknown table may be *any* ternary quasigroup on the same alphabet; the task is only to decide whether it is F₀. A clean named cell read (equivalently one physical parent direction) suffices in **nine** positions and cannot suffice in eight, even adaptively. Across both independent blocks this is **18** clean reads.

For a fixed bank with e wrong reads and s flagged erasures, the exact single-block budget is 8q for q=2e+s+1 in {2,3,4}; double the budget for two blocks. Thus one erasure needs 16 per block, and one wrong read needs 24. This is certification of a specified constant-direction board, not reconstruction of an arbitrary unknown quasigroup, and the adaptive claim is only for clean reads.

## Eight reads hit the minimum trades but miss a larger one

For any nonzero δ∈F₂², the domain splits into eight 2×2×2 boxes obtained by choosing a coset of {0,δ} in each input coordinate. Adding δ to F₀ within any one such box is legal: along every touched axis line two values exchange. Thus every certifying eight-bank must hit exactly once in each of these partitions, simultaneously for δ=1,2,3.

Write the full domain as pairs (x,y)∈F₂³×F₂³, the three low bits and three high bits of the input symbols. The three box partitions are indexed by x, y, and x+y. An eight-bank meeting all three is therefore the graph y=π(x) with both π and x↦x+π(x) permutations. By translating the two domain vectors and adjusting the output by a constant, normalize it to contain (0,0); this preserves F₀ and the candidate class. The replay enumerates the 48 normalized possibilities. Every one leaves exactly one other legal table, and that table differs from F₀ in 48 cells, not eight. Thus even hitting every minimum box trade is inadequate. Any strategy that tries to certify F₀ adaptively has a fixed query path on its F₀ transcript, so this is also the adaptive lower bound.

Encode cells as a+4b+16c, with each symbol in {0,1,2,3}. One eight-bank and the extra point are
```
T = {0,9,36,45,26,19,62,55},  extra point = 1.
```
The eight-bank leaves a single alternative whose first mismatch is at 1; the ninth read excludes it. The same construction certifies either block, and an alternative can change just one block, proving additivity.

## Fault budgets with a fixed bank

On a fixed bank, the radius-e report balls about F₀ and a competitor (after s erasures) are disjoint precisely when their bank distance is at least q=2e+s+1. Each of the eight disjoint boxes for a fixed nonzero δ therefore requires at least q reads. For q=2,3,4 take the union of T+j under bitwise XOR translation j=0,…,q−1 in the integer cell coordinates. They are disjoint and the replay checks the minimum projected distance exactly q in each case. One can also see why: each translate alone excludes all but one competitor; those exceptional difference supports are translates of the witness for T. They are distinct, and any competitor missed by one translate disagrees at every cell in each of the other three translates, so in a union of at least two such banks it cannot defeat distance q. In two blocks the same argument must apply separately, because competitors with a change in only one block are allowed.

## Replay

The program uses named difference bitmaps from the [Latin table census](https://github.com/eliottcassidy2000/math/blob/f4afb58a77ba4d662bcb6585b399f42fd22d0194/research/split-witt-four-affine-directions-complete-contact-histogram.md) method. The multiplicities are retained, so an agreement check distinguishes one alternative from multiple alternatives with the same changed support.

```js
function Q(l) {
 const N=4**l,A=new Uint8Array(N); A.fill(4);
 const mask=new Uint8Array(N*l);
 const lines=Array.from({length:N},(_,x)=>Array.from({length:l},(_,j)=>j*N+x-(x>>>(2*j)&3)*4**j));
 const D=new Map(); let n=0;
 function go(x) {
  if(x===N){let z=0n;for(let y=0;y<N;y++)if(A[y]!==((y&3)^((y>>2)&3)^(y>>4)))z|=1n<<BigInt(y);D.set(z,(D.get(z)??0)+1);return;}
  let used=0;for(const k of lines[x])used|=mask[k];
  for(let b=1;b<16;b<<=1)if(!(used&b)){
   for(const k of lines[x])mask[k]^=b;
   A[x]=Math.log2(b);go(x+1);
   for(const k of lines[x])mask[k]^=b;
  }
 }
 go(0);return D;
}

const D=Q(3);
if([...D.values()].reduce((a,b)=>a+b,0)!==55296||D.get(0n)!==1)throw Error("census");
const bit=i=>1n<<BigInt(i),mask=T=>T.reduce((v,x)=>v|bit(x),0n);
const wt=x=>{let s=0;for(;x;x&=x-1n)s++;return s};
const layout=(x,y)=>(x&1)|((x&2)<<1)|((x&4)<<2)|((y&1)<<1)|((y&2)<<2)|((y&4)<<3);
function missed(T){
 const B=mask(T);
 return [...D].filter(([d,n])=>d!==0n&&(d&B)===0n);
}
let count=0;
function orthos(p,U,V){
 const x=p.length;
 if(x===8){
  count++;const M=missed(p.map((y,j)=>layout(j,y)));
  if(M.length!==1||M[0][1]!==1||wt(M[0][0])!==48)throw Error("eight-bank");
  return;
 }
 for(let y=1;y<8;y++)if(!(U>>y&1)&&!(V>>(x^y)&1))orthos([...p,y],U|1<<y,V|1<<(x^y));
}
orthos([0],1,1);
const T=[0,9,36,45,26,19,62,55];
if(count!==48||missed([...T,1]).length)throw Error("clean optimum");
for(let q=2;q<=4;q++){
 const A=Array.from({length:q},(_,j)=>T.map(x=>x^j)).flat(),B=mask(A);
 let min=64;
 for(const d of D.keys())if(d)min=Math.min(min,wt(d&B));
 if(wt(B)!==8*q||min!==q)throw Error("fixed fault budget");
}
```

The hidden alternative is a finite counterexample to using only minimum-switch witnesses as an audit. No arithmetic gluing is used.
