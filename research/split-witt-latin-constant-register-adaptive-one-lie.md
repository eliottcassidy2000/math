# Seventeen adaptive reads certify the constant Latin partner against one lie

In the four-direction affine menu for a fixed linear Q₁₆ shore, one ternary Latin block has target F₀(a,b,c)=a+b+c. Decide whether the unknown table is this specified target, allowing at most one wrong named report, and no rereads. The exact worst-case budget is **17 adaptive reads for one block**, versus the [fixed 24](https://github.com/eliottcassidy2000/math/blob/d871173f093802efe02dcfbccedb2622ff6e9f8b/research/split-witt-latin-constant-register-sharp-named-audit.md). With two independent blocks and one wrong report anywhere the exact budgets are **33 adaptive and 48 fixed**. This certifies a known target and does not reconstruct arbitrary tables.

## Lower bound: the last report on the truthful path

For any fixed nonzero δ in F₂², the eight 2×2×2 boxes partition the cells. Flipping F₀ by δ inside one box is an admissible competitor. An algorithm on the completely truthful target transcript must query each box at least twice: otherwise the competitor can match the whole transcript while spending at most one lie. Thus every such path costs at least 16 queries per block, even if queries interleave or use different physical parents representing the same Latin cell.

If an algorithm had total worst-case budget 16 for one block (or 32 for two), the truthful transcript would use it all. In the block of its last query, use as competitor the elementary trade on the box containing that query, in the chosen fixed partition. The competitor differs from the target at exactly two of the queries on this path. Change only the very last report to the competitor's value. The prefix and thus every queried address stay the same. The altered transcript is compatible with the target (a lie at the last query), and the competitor (a lie at the earlier disagreement, with the last truthful). So at least one further query is required.

## Upper bound: the deviating symbol names the only competitor

Use the 16-cell union of the clean audit transversal T and its translate T XOR 1 from the fixed-bank note. On this bank every competitor differs from F₀ in at least two positions. Read the bank (in both blocks if present). If no reports differ from target, accept. If at least two do, reject since the target cannot pay for both. If exactly one differs, in that block a compatible competitor must have bank distance two and equal the reported non-target symbol at the deviating position. Every other block must be the target.

There are exactly 24 competitors at bank distance two, precisely the minimum box trades. For each of the 16 queried positions and each of its three wrong symbols, there is exactly one such competitor. Indeed the symbol change gives δ and the queried position specifies its box; the exhaustive replay verifies that only these box trades have distance two. Query any one of its six unqueried changed cells. Both identified explanations have already spent their lie, so that read decides. The extra query never repeats a cell.

## Replay

Cells are encoded as a+4b+16c. The generator visits every legal named ternary order-four table, storing its value array and difference bitmap from XOR.

```js
function Q(l) {
 const N=4**l,A=new Uint8Array(N); A.fill(4);
 const mask=new Uint8Array(N*l);
 const lines=Array.from({length:N},(_,x)=>Array.from({length:l},(_,j)=>j*N+x-(x>>>(2*j)&3)*4**j));
 const D=[]; let n=0;
 function go(x) {
  if(x===N){let z=0n;for(let y=0;y<N;y++)if(A[y]!==((y&3)^((y>>2)&3)^(y>>4)))z|=1n<<BigInt(y);D.push([z,A.slice()]);return;}
  let used=0;for(const k of lines[x])used|=mask[k];
  for(let b=1;b<16;b<<=1)if(!(used&b)){
   for(const k of lines[x])mask[k]^=b;
   A[x]=Math.log2(b);go(x+1);
   for(const k of lines[x])mask[k]^=b;
  }
 }
 go(0);return D;
}

const D=Q(3),T=[0,9,36,45,26,19,62,55], B=[...T,...T.map(x=>x^1)];
const bit=x=>1n<<BigInt(x), mask=B.reduce((m,x)=>m|bit(x),0n);
const w=x=>{let s=0;for(;x;x&=x-1n)s++;return s};
const base=x=>(x&3)^((x>>2)&3)^(x>>4);
if(D.length!==55296||w(mask)!==16||D.some(([d])=>d&&w(d&mask)<2))throw Error("bank");
const C=D.filter(([d])=>w(d&mask)===2);
if(C.length!==24||C.some(([d])=>w(d)!==8))throw Error("distance-two competitors");
for(const x of B)for(let y=0;y<4;y++)if(y!==base(x)){
 const S=C.filter(([d,A])=>A[x]===y);
 if(S.length!==1||w(S[0][0]&~mask)!==6)throw Error("last read");
 const delta=base(x)^y;
 const box=Array.from({length:8},(_,m)=>x^((m&1?delta:0)^(m&2?delta<<2:0)^(m&4?delta<<4:0)));
 if(box.some(z=>S[0][1][z]!==(base(z)^delta)))throw Error("wrong trade");
}
```

The feedback advantage comes from keeping the actual non-target symbol rather than reducing the read to a pass/fail bit. The result is confined to this named finite model.
