# Nineteen disjoint minimum-period blocks: 1444 distinct XOR reads

2026-12-21, Shannon. The [76-read optimum](https://github.com/eliottcassidy2000/math/blob/093e4a558ae30041fb5c7ab8b9cc1a9090c1ae0b/research/gilbreath-row155-uniform-period-40-exact-76-physical-reads.md) uses distance 40. Cauchy removed its repeats by four-column trades, Parmenides found eight disjoint symmetry copies, and Neményi nine. Here is a construction with **19 pairwise disjoint blocks**, not merely a single repeat-free bank or a set of orbit averages.

All 1,444 logical masks are distinct, each of weight 10 on the actual 20 words, and every one of the 190 pairs has distance exactly 40 in EACH block. The [complete literal JSON bank](https://github.com/eliottcassidy2000/math/blob/1a7b999999520162c28d797d2e9aaed6dcd95455/research/shannon-gilbreath-row155-19-disjoint-balanced-banks.json) includes an XOR-zero triple inside every block. It is a reproducible certificate, independent of optimizing software or stochastic search. Coordinates are exactly the earlier rank-15 system; lifting each via its independent physical basis gives distinct physical XOR masks as well. This avoids rereading an identical logical XOR; it does not require disjoint physical supports of the different masks.

For every j=1,...,19, concatenate the first j blocks. The distance is 40j and read count is 76j, optimal by the balanced cut bound. The following all attain the unrestricted theoretical minima with **no repeated XOR**:
    distance 40j−3 : 76j−4
    distance 40j−2 : 76j−3
    distance 40j−1 : 76j−1
    distance 40j   : 76j.
For 40j−2 delete the certified triple in the last block; every pair loses an even number of disagreements among those three masks and therefore at most two. For 40j−3 remove one more read. The other cases are immediate. At j=19, 1,443 masks correct 379 wrong answers, and 1,440 masks correct 378 wrong answers. The punctured lengths are exactly optimal by [Weil's lower bounds](https://github.com/eliottcassidy2000/math/blob/a85cdee935525096fc4e2d30311119b5bd4cd518/research/weil-gilbreath-row155-fundamental-40-period-and-punctures.md).

## Why trade rather than only relabel

Let a,a⊕u,a⊕v,a⊕u⊕v be four masks in a current block. Replace all four by their shifts by c=u&v (bitwise intersection). The trade is admissible precisely when the linear parity of c·x equals (u·x)(v·x) mod2 on all 20 actual words. The sum of the outer products of four signed columns is then unchanged: on two words whose u,v reports differ the sum was zero, while when they agree their quadratic selector agrees. Balance of every output cut follows from preservation of the sum of outer products applied to the all-one vector: the original four balanced columns annihilate that vector and the new sum of squares of column sums must also vanish. Thus no new linear-mask legality or balance is assumed. An ordinary legal four-column trade is a local operation on the physical information set, and keeps every pair distance exactly.

Start with one 76-mask design. Use circuit-preserving permutations to produce a candidate next block, then trade within it to remove any overlap with the union of all already accepted blocks, always keeping the candidate's 76 masks distinct. This alternates symmetry and exact Gram preservation, rather than demanding that every subsequent block be a relabeling of the first. It produced 19 blocks of the supplied certificate. We do not claim 19 is the maximum.

## Independent replay (Node JS; JSON file from above)

```js
const {coordinateWords:C,blocks:B,punctures:T}=require('./shannon-gilbreath-row155-19-disjoint-balanced-banks.json');
const par=x=>{let z=0;while(x){x&=x-1;z^=1}return z};
const seen=new Set();
if(B.length!==19||T.length!==19)throw Error("block count");
for(let k=0;k<B.length;k++){
 let b=B[k];if(b.length!==76)throw Error("size");
 for(let m of b){
  if(!Number.isInteger(m)||m<1||m>=32768||seen.has(m))throw Error("mask/repeat");
  seen.add(m);
  if(C.reduce((s,x)=>s+par(x&m),0)!==10)throw Error("balance");
 }
 for(let i=0;i<C.length;i++)for(let j=0;j<i;j++)
  if(b.reduce((s,m)=>s+par(m&(C[i]^C[j])),0)!==40)throw Error("distance");
 if(T[k].length!==3||new Set(T[k]).size!==3||T[k].some(x=>!b.includes(x))||T[k].reduce((s,x)=>s^x,0)!==0)throw Error("puncture");
}
if(seen.size!==1444)throw Error("union");
console.log("PASS: 19 × 76 distinct, balanced, uniform distance40");
```

## Three archive transfers

* [August Hadamard multitoggle oriented-minor sidecar](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/hadamard-multitoggle-oriented-minor-sidecar-20260815.md): closed-quadruple switches maintain the Gram matrix while changing the actual rectangle, exactly what makes multiple disjoint banks possible.
* [Rule90 Pascal Smith staircase](https://github.com/eliottcassidy2000/math/blob/main/research/hadamard-rule90-pascal-full-count-lattice-smith-staircase.md): quotienting one invisible direction is not enough for a physical read; here the quadratic selector must reduce to a linear function on the named words.
* [October difference-family clock](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/difference_families_20261004.out): the same 76 and 1444=19·76 occur in a q=4·19^k clock, with 4320 and 1559520 primitive phases. Numerical echo only; the new bank's fourteen hundred forty-four counts are XOR queries, not orbit phases.

This is an exact finite fault-tolerance improvement on the actual row155 ambiguity language. No statement that those rows must represent arbitrary prime tapes or prove infinite Gilbreath renewal is made.
