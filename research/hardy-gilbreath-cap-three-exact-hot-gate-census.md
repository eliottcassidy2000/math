# Exact hot-survival count at height cap three

Let T≥1 be the number of initial binary gates in a Pascal XOR cone. The T+1 initial odd-lane heights may be chosen from {0,1,2,3} after seeing the gates. Call the tape hot-admitting if some such choice gives terminal height at least 2 under the exact gated absolute-difference rule.

For d=1,…,T set P_d=2^ceil(log₂ d) and R_d=T−d+1. The exact number of **nonzero hot-admitting tapes** is
```
H(T) = Σ_(d=1)^T 2^popcount(R_d mod P_d).
```
In particular at dyadic T=2^m the answer is (3^m+1)/2+m. The zero tape also admits heat. For fair independent gates the exact probability that a tape admits a hot lift is therefore (1+H(T))/2^T. At T=128, only 1,101 of the 4,875 nonzero tapes passing the one-active path test have a hot lift.

## Remove the height search from the last-gate test

Use the [one-active Pascal classification](https://github.com/eliottcassidy2000/math/blob/cac8aeef373d25ae5a37613d52ab4c651f88e302/research/gilbreath-one-active-pascal-gate-exact-binomial-census.md). A nonzero hot-admitting tape needs minimum path load one: each active gate costs at least one unit along a backward path following the taller parent, and load zero forces the zero tape. Each load-one tape is a window of the sequence f_d(j)=binom(j−1,d−1) mod 2 for a unique d. Its last nonzero gate row, at order d−1, is all ones.

Just before that row, let Q be the height row of length T−d+2. The [last-gate height test](https://github.com/eliottcassidy2000/abstract-structures/blob/5888ce60b29d395411dd53621e08ee30d4d833f8/concepts/local-update-global-read/gilbreath-one-gate-exact-height-three-lift-test.md) says a hot terminal value needs Q entirely odd and an odd Pascal sum of the marks 1[Q_j=3] in order R_d. Briefly, all-one gates yield heights at most 2. To end at 2 after zero gates the input cone must be extreme (all entries 0 or 2), by the exact maximum-survival lemma. Thus Q has constant parity. If even, the all-one fold is zero; if odd, the fold divided by two is the XOR difference of the height-3 marks.

A site j can carry a 3 at the Q row only if its d−1 initial gates all vanish. Indeed a surviving maximum follows a zero-gate path; the nested Pascal checks on that path force those d−1 initial bits to vanish. Conversely, the corresponding full zero runs have length d−1 and sit once per period P_d (the unique longest gap in f_d). Their associated windows of d height inputs are disjoint. For d=1 use every singleton height input, with no initial gates to check.

Choose initial height parities p_i=binom(i,d−1) mod 2, so Q has parity 1 at every position. On an eligible window choose initial heights 3p_i. All its gates vanish, and its height at Q is exactly 3 by XOR scaling. To turn off that mark, change one 3 in that window to 1; one exists because its Pascal parity is odd. This preserves Q's parity, but the extreme-input necessity for a surviving 3 forbids that window from still hitting 3. The disjoint windows let us realize **any subset** of eligible marks independently, with the other initial heights arbitrary at their assigned parity. This proves the tape admits heat exactly when an eligible position j is a binary submask of R_d.

## Count phases

For d>1 each eligible position fixes one phase modulo P_d, and distinct residues of j fix distinct phases. Every j between 0 and R_d in such a phase puts the full zero run in the window and includes at least one adjacent 1. Thus it really gives a load-one tape of active length d. The residues mod P_d of the submasks of R_d are precisely all submasks of its low bits R_d mod P_d, giving the summand. For d=1 there is one all-one tape, as the same formula says. At T=2^m, the group 2^(k−1)<d≤2^k contributes Σ_(r=1)^(2^(k−1))2^popcount(r)=3^(k−1)+1; add the d=1 contribution to get the stated formula.

This fills the gap between the path census and an actual integer lift in the cap-three model. It does not estimate the distribution of gate words in actual prime differences, or cover higher initial height caps.

## Phase replay

This independently enumerates the eligible windows across phases. Up to T=8 the totals agree with the [exhaustive cap-three height census](https://github.com/eliottcassidy2000/math/blob/df95a0b6f5b601e3c22d3c1603d0b9f0977f214e/research/erdos-gilbreath-one-gate-false-positive-all-lengths.md).

```js
const limb=(d,j)=>(((j-1)&(d-1))===d-1)?1:0;
function census(T){
 let count=0,hot=0,bad=[];
 for(let d=1;d<=T;d++){
  let m=2**Math.ceil(Math.log2(d)), seen=new Set();
  for(let phase=0;phase<m;phase++){
   const a=Array.from({length:T},(_,j)=>limb(d,j+phase)), elig=[];
   if(d===1){for(let j=0;j<=T;j++)elig.push(j);}
   else{
    for(let j=0;j<=T-d+1;j++)if(a.slice(j,j+d-1).every(x=>!x))elig.push(j);
    if(!elig.some(j=>j&&a[j-1]||a[j+d-1]))continue;
   }
   const key=a.join("");if(seen.has(key))throw Error("duplicate");seen.add(key);count++;
   if(elig.some(j=>(j&(T-d+1))===j))hot++;else bad.push(key);
  }
 }
 return [T,count,hot,bad];
}

const pop=x=>x===0?0:1+pop(x&(x-1));
const H=T=>Array.from({length:T},(_,i)=>2**pop((T-i)%(2**Math.ceil(Math.log2(i+1))))).reduce((a,b)=>a+b,0);
for(let i=1;i<=128;i++)if(census(i)[2]!==H(i))throw Error(i);
if([1,2,3,4,5,6,7,8].map(H).join()!=="1,3,4,7,10,12,13,17"||H(128)!==1101)throw Error("census");
```
