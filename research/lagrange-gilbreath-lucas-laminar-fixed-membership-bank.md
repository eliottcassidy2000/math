# A fixed Lucas membership bank needs 120 reads where feedback needs seven

In the [charge-table fiber problem](https://github.com/eliottcassidy2000/math/blob/fe0457b4a673ffc991b2c832bfa314a011ec1bae/research/gilbreath-lucas-charge-exact-fiber-count-and-adaptive-bit.md), one literal query asks whether one specified nonzero width-s pattern has charge one. There are N(s) distinct tables. The [adaptive scheme](https://github.com/eliottcassidy2000/math/blob/a25e2a413841964002236024294b8a73b1d3434a/research/lagrange-gilbreath-lucas-fiber-optimal-single-membership-reads.md) needs ceil(log₂ N(s)) queries in the worst case. A **fixed** bank needs **exactly N(s)−1**. For width 64 this is 120 versus seven.

The reason is that every literal membership query has a yes-set that is empty or **one single dyadic residue class** of row addresses. This is a statement about a specified column, not the compound query “does any column exhibit a particular pair separation?”

## The parity recursion proves the residue-class claim

Extend every Lucas row by zeros to the entire integer line. Write T_a for its zero-padded binary indicator. Its two exact identities for all integers k are
```
T_(2a)(2k) = T_a(k),       T_(2a)(2k+1) = 0;
T_(2a+1)(2k) = T_(2a+1)(2k+1) = T_a(k).
```
Reflecting a window if needed preserves occurrence, so use left-to-right patterns.

A width-one nonzero pattern occurs in every row. At larger width a lone one at either boundary is also universal by zero padding. For every other nonzero pattern:

1. If its ones all have one parity, the row must be even. In an odd row each one is paired with its adjacent equal partner. A pattern with only one parity of ones could only hide partners outside the window, so all ones would need to be at the boundaries. A singleton there is the universal case already handled. For two boundary ones of the same parity, the two edges would need opposite pair-start alignments, impossible. In an even row the parity alignment is uniquely determined by the ones; delete the forced zero positions and test one shorter pattern in T_a.
2. If its ones have both parities, the row must be odd. There are two ways to align the equal pairs (partially seen boundary pairs are legal). If the pattern is not constant, at most one alignment is possible: the equality tests of both alignments together cover every adjacent pair, so satisfying both would make the word constant. Collapse the pairs, including partial pairs at the boundaries, and test just that shorter pattern in T_a. The only nonzero constant case is the all-one word. Its two alignments collapse to all-one words whose lengths differ by at most one; existence of the longer implies existence of the shorter, so use only the shorter one.

Each case is an exact occurrence equivalence, because a shorter occurrence lifts to the designated alignment. The retained width strictly decreases whenever recursion is needed. Thus either the pattern becomes impossible, or the test reads one fixed parity at each recursion step and then stops at a universal pattern. Equivalently its entire yes-set is one residue class modulo a power of two. No union of distinct address patterns is hidden in a single literal query.

## Sharp fixed count

Two dyadic residue classes are nested or disjoint. Their restrictions to one representative of each charge-table fiber are still nested or disjoint. A family of k nested-or-disjoint sets cuts the universe into at most k+1 distinct membership vectors: inside each inclusion-minimal selected set there is at most one new vector, and each point outside every selected set has the zero vector. Thus k≥N(s)−1. Conversely, since distinct charge tables have distinct charge-one signatures, repeatedly take any query that separates two still-unseparated tables. Each new fixed query increases the class count by at least one, so at most N(s)−1 suffice.

This gives a literal readout analogue of a rooted Young or decision diagram: adaptive tests follow one branch, while the fixed bank must separate every branch simultaneously. It describes the universal local Pascal model only and does not change the certified prime-tail width or settle Gilbreath.

## Finite check

```js
function sgn(s,j){let out=new Set();for(let k=0;k<j+s;k++){let w=0n;for(let i=0;i<s;i++)if(0<=k-i&&k-i<=j&&(((k-i)&j)===k-i))w|=1n<<BigInt(i);if(w)out.add(w);}return out;}
const pop=m=>{let c=0;while(m){m&=m-1n;c++;}return c;};

let checked=0;
for(let s=2;s<=100;s++){
 const P=1<<Math.ceil(Math.log2(s)),Q=new Map();
 for(let j=0;j<2*P;j++)for(const w of sgn(s,j))Q.set(w,(Q.get(w)??0n)|(1n<<BigInt(j)));
 const valid=new Set();
 for(let d=1;d<=2*P;d*=2)for(let a=0;a<d;a++){
  let v=0n;for(let j=a;j<2*P;j+=d)v|=1n<<BigInt(j);valid.add(v);
 }
 for(const v of Q.values())if(!valid.has(v))throw Error(s);
 checked+=Q.size;
}
console.log(checked);
```
