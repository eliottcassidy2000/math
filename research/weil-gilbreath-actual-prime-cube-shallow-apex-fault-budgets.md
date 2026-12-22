# The actual-prime cube has an exact shallow apex read budget

Use the eight complete consecutive-prime windows with common phase **221 modulo 2310**, certified in the [mod-2310 witness](https://github.com/eliottcassidy2000/math/blob/44a61d9e94da597e25228fb4c93b162b650d1157/research/littlewood-gilbreath-actual-prime-three-switch-cube-common-mod2310.md). I independently trial-divided all 824 integer positions. The input is promised to be one of the eight windows, the exact start is hidden, and the readout is one **named absolute-difference cell of depth 0 through 4**, with no rereads. A phase plus any two original gaps is blind to the apex, but two well-placed shallow cells already recover it. With one announced erasure the exact budgets are **three adaptive or four fixed reads**.

## Pascal masks and all blind banks

Number the three switch coordinates by masks 1,2,4. Normalize the top gaps by subtracting 12 and dividing by 6; normalize all subsequent absolute differences by dividing by 6. All entries are bits: absolute difference on bits is XOR. The affine constants are known, and the homogeneous masks are

```
0: 1 1 2 2 4 4 0
1: 0 3 0 6 0 4
2: 3 3 6 6 4
3: 0 5 0 2
4: 5 5 2
5: 0 7
6: 7
```

The first parity-detecting single cell is depth 5, column 1 (zero-indexed). For any collection of named cells, the two uniform parity banks have **identical joint observations exactly when mask 7 is outside the span of its masks**. If outside, an odd vector in the orthogonal complement translates one bank to the other without changing an answer; if inside, xor the indicated answers and remove the known offsets. Among the 300 distinct pairs of shallow cells, precisely **30** detect parity, by complementary masks. For example depth 1 columns 1 and 5 have masks 3 and 4.

## Fault budgets

For a fixed bank let `d` be the minimum number of differing answers over the four odd word contrasts 1,2,4,7. Each nonzero shallow mask distinguishes exactly two of the four, so a bank of `q` reads has `d ≤ q/2`. Choose `d` disjoint complementary pairs to meet equality for every `d≤8`: the three complementary mask types (1,6), (2,5), (3,4) supply 2,3,3 pairs respectively. With all shallow cells the four distances are (8,10,10,10), so no larger `d` is possible. In particular, with `e` known erasures, fixed size is exactly `2(e+1)` for `0≤e≤7`; with `e` erasures and `t` unannounced erroneous cell values replace `e+1` by `e+2t+1` when that is at most 8, and otherwise no shallow bank suffices. The latter is the ordinary disjoint-radius condition between the two parity classes, not full-word recovery.

With only announced erasures, the exact adaptive costs for `e=0,…,7` are **2,3,4,5,7,8,9,10**. After a transcript, the surviving words form a coset of the orthogonal complement of the span S of the successful masks. The cost depends on S, not the coset: for any independent next mask both surviving answer branches are nonempty and have identical remaining costs by translation. A dependent query cannot help: the adversary can simply answer it, leaving S and the erasure budget unchanged while using up a cell. The following minimax replay checks all possibilities, with 99 denoting impossibility:

```js
const C=[2,4,3,4,3,3], U=[1,2,4,7], par=x=>(x^(x>>1)^(x>>2))&1;
const memo=new Map, extend=(S,v)=>{
  let T=S; for(let i=0;i<8;i++) if(S>>i&1) T|=1<<(i^v); return T;
};
function F(c,S,e){
  if(S&128)return 0;
  if(U.some(u=>{
    for(let i=0;i<8;i++)if((S>>i&1)&&par(i&u))return false;
    return c.reduce((v,n,i)=>v+n*par((i+1)&u),0)<=e;
  }))return 99;
  const key=c.join('')+':'+S+':'+e;
  if(memo.has(key))return memo.get(key);
  let a=99;
  for(let i=0;i<6;i++)if(c[i]&&extend(S,i+1)!==S){
    const x=c.slice();x[i]--;
    a=Math.min(a,1+Math.max(F(x,extend(S,i+1),e),e?F(x,S,e-1):0));
  }
  memo.set(key,a);return a;
}
if(String(Array.from({length:9},(_,e)=>F(C,1,e)))!=="2,3,4,5,7,8,9,10,99")throw Error("budget");
```

The pruning condition is exact: an unresolved odd contrast that changes at most e unused cells can be hidden by erasing all those differing cells, even against adaptive queries. If no such contrast exists, reading every remaining cell works. For one erasure an explicit strategy suffices: read a mask-3 cell, retry on a different mask-3 cell if erased, then read a mask-4 cell, retry on a different mask-4 cell if erased. Two reads cannot both survive an erasure and resolve parity because no shallow singleton detects it.

## What transfers

- The [Gilbreath wheel cutoff](https://github.com/eliottcassidy2000/math/blob/d6c3e077145f8f31cc540d59bd4bda6d1fb54dd1/research/gilbreath-cap-ten-prime-wheel-210-2310-sharp-second-drop.md) tracks Lucas-marked supports, but its bound applies only at low raw gap caps. Here the same Pascal mechanism gives a decoder on the different 12/18 palette with actual consecutiveness certified.
- The [synthetic phase question budget](https://github.com/eliottcassidy2000/math/blob/cc6dc34dacf15dbd9ab355d56196e96f10aa1774/research/gilbreath-1440-apex-single-residue-erasure-eight-vs-sixteen.md) also separates fixed from adaptive reads, but its coordinates are divisibility questions. The present masks are values of actual gap-array cells and need no assumed guard tape.
- The [Fano lattice/Collatz carrier](https://github.com/eliottcassidy2000/math/blob/0a6e958bb50ecff1e6d4f9e2b66f4c62b43d308b/05-knowledge/results/creation_fano_20260925.md) distinguishes marked Fano directions from aggregate counts. The six nonzero shallow mask labels are exactly the seven Fano points with the target point removed; its three incident lines are the complementary pairs.

These are finite, promised-input certificates. Computing or reading a shallow cell is assumed to be one allowed read; this does not derive that cell from coarser prime data and does not settle the prime-2 wall.
