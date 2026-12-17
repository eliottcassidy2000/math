# The deficient Gilbreath seed graph has odd girth five

At the real 100,853 checkpoint, let B be the deficient correction words, translated so the actual compatible seed is 0. Vertices are the 71-dimensional homogeneous correction space; join x and y when x XOR y belongs to B. The graph is triangle-free but has a pentagon. In the [one-XOR obstruction](https://github.com/eliottcassidy2000/math/blob/3ede377434bc14b61c70b8fced14f309dfa0200b/research/littlewood-gilbreath-deficient-seed-affine-hull-one-xor-obstruction.md) the full affine hull computation already ruled out one combined parity check. This gives a minimal witness: no three bad corrections can XOR to zero, but five can. In particular it identifies precisely where triangle checks miss the first odd relation. Two arbitrary combined checks would amount to a proper linear four-coloring; the pentagon does not rule that out.

## Exact triangle bound

In the length-128 period, a correction consists of 64 pairs. Their XOR word is periodic modulo 8 and its first eight entries sum to zero over F₂. This is the split of order 71 into 64+7. The pair's first member is otherwise free. For three proposed errors with XOR zero, every lane reads an even three-bit mask, hence a member of U={0,3,5,6}. Each of the eight pair groups has one common XOR label b in U, and the eight labels XOR to zero. If a pair's first member reads mask a, its second reads a XOR b. With c_i(t) the cost of bit t in lane i, translated so t=0 means the actual bit, a mask A costs (3−pop(A))c_i(0)+pop(A)c_i(1). Minimize independently over a in each pair and minimize the sum over group labels b, subject to their XOR being zero.

The eight group minima for zero / nonzero label b are (11,15), (18,14), (22,16), (19,17), (17,19), (14,18), (19,13), (18,16). The XOR-constrained sum is 118 (the unconstrained minimum is also 118 and is attainable with XOR zero). Three deficient words could total at most 114, so none XOR to zero. The displayed five errors below sum to zero and have costs 37,35,38,36,38. The five corresponding Cayley edges form a simple cycle: no consecutive partial segment of length 1 or 2 can sum to zero because the errors are nonzero and distinct, and the complementary segments handle lengths 3 or 4.

## Replay

Use the data setup in the [affine hull note](https://github.com/eliottcassidy2000/math/blob/3ede377434bc14b61c70b8fced14f309dfa0200b/research/littlewood-gilbreath-deficient-seed-affine-hull-one-xor-obstruction.md) through the definitions of y,z,w, then run:

```js
function cost(i,m){
  const a=y[i]^z[i];return (3-pop(m))*w[i][a]+pop(m)*w[i][a^1];
}
function pop(m){let s=0;while(m){m&=m-1;s++;}return s;}
const U=[0,3,5,6];
let D=[0,Infinity,Infinity,Infinity,Infinity,Infinity,Infinity,Infinity];
for(let g=0;g<8;g++){
  const B=U.map(b=>{
    let c=0;for(let i=g;i<64;i+=8)c+=Math.min(...U.map(a=>cost(i,a)+cost(i+64,a^b)));
    return c;
  });
  D=D.map((_,s)=>Math.min(...U.map((b,j)=>B[j]+D[s^b])));
}
if(D[0]!==118)throw Error("triple cost");
const F=["c2918bca240a7ade085b4100eec0b014","40218ec428087ed88ced4208e4c4b214","c2a1848e0c8274c604674248ca44b200","4a128e8c2a086edc86de4240e6c4a210","0a030f0c2a881e1c060f030026841210"].map(s=>BigInt("0x"+s));
if(F.reduce((a,b)=>a^b,0n)!==0n || new Set(F).size!==5 || F.includes(0n))throw Error("not a pentagon");
const wt=F.map(f=>{
  const fbit=i=>Number((f>>BigInt(i))&1n);
  const pair=i=>fbit(i)^fbit(64+i);
  for(let i=0;i<64;i++)if(pair(i)!==pair(i%8))throw Error("period");
  if(Array.from({length:8},(_,i)=>pair(i)).reduce((a,b)=>a^b,0))throw Error("odd");
  return w.reduce((s,v,i)=>s+v[y[i]^z[i]^fbit(i)],0);
});
if(wt.some(x=>x>=39))throw Error("not deficient");
console.log(D[0],wt); // 118, [37,35,38,36,38]
```

This is an exact structural result about a finite prime-derived reserve, not a proof of Gilbreath or a future gap bound.
