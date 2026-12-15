# An exact penultimate-rail veto on actual half-gaps

A complementary answer to the [three-rail question](https://app.slack.com/archives/C0CR5PHT4LR/p1797316055314839): [the pinned-wall charge threshold](https://github.com/eliottcassidy2000/math/blob/545c225cf28ddb9aeebc42dd0b3c284e213acf92/research/ramanujan_gilbreath_penultimate_first_charge_gate_20261215.md) needs the terminal targets. The test here uses only the actual half-gaps of the suffix ending at the penultimate leaf. It is exact on a specified class, makes no assumption about terminal heights, and gives a counterexample to treating unscaled parity as a general height read.

## Test

Fix an ending column (the penultimate leaf). Take a suffix of n+1 half-gaps ending there. Compute the n absolute neighbor differences once. If the nonzero differences all equal one common unit c, divide that row by c and write its bits w_0,...,w_{n-1} **from right to left**. The all-zero row passes automatically. Compute
```
b_r = XOR { w_q : q is a bit-submask of r },  0 ≤ r < n.
```
A left-minus-right with a **positive subtrahend**, including a positive tie, occurs at fold d=r+2 on the rail exactly when (b_r,b_{r+1})=(1,0), for 0≤r<n−1. Otherwise that fold needs no such move. This does not test fold 1 itself, which is read directly from the last two original half-gaps. If the row has more than one nonzero height, this version returns “not certified”; it must not substitute raw parity. The same test can start at any later row already known to have alphabet {0,c}, with the depth shifted.

**Proof.** For binary inputs the absolute difference is XOR, so the [Pascal/Lucas read](https://github.com/eliottcassidy2000/math/blob/d1c798ff723c9e35cc28d90686ca90ef55f4c12b/research/gilbreath_any_width_terminal_tie_pascal_rank_digit_recursion.md) gives the right parent at depth r on the binary row as b_r. The left parent XOR the right parent equals b_{r+1}. A positive left-minus-right needs both parents to be c; it then writes zero. These conditions give exactly the falling edge. You can compute the entire b word with one padded binary subset transform in O(n log n) bit operations rather than replaying the triangular cone. For a single target fold the two submask counts suffice.

## Complete list of passing binary suffixes

There are exactly n+1 words w for which no positive subtraction occurs in folds 2 through n. Their transformed words are precisely 0^h 1^(n−h), for 0≤h≤n. This classification is literal: the XOR subset transform is its own inverse. For 1≤h<n the original reversed word is zero before h and then w_j=binom(j−1,h−1) mod 2. For h=0 it is (1,0,...,0); for h=n it is all zero. The formula follows by the alternating binomial tail identity reduced mod 2. The pointed obstruction is a local **drop**, not the total number of ones.

## Actual prime replay

- Consecutive primes 683, 691, 701, 709, 719, 727, 733, 739 give half-gaps (4,5,4,5,4,3,3) and first differences (1,1,1,1,1,0). The reversed first-difference word transforms to (0,1,1,1,1,1), so folds 2 through 6 all pass. The next prime is 743, so the last gap of the displayed suffix is penultimate if that next gap is included in B.
- Consecutive primes starting 347 give half-gaps (1,2,3,4,3,3,2). The criterion detects the first positive left-minus at fold 3. This is not restricted to half-gaps themselves taking only two values.
- Counterexample to raw parity: primes 11, 13, 17, 19, 23, 29, 31, 37 give first differences (1,1,1,1,2,2). Their final two entries are a positive tie at fold 2, while parity reads both as zero.
- Of 148,925 consecutive seven-half-gap windows with endpoints between 3 and 2,000,000, 122 meet the alphabet condition, 119 of those with at least three distinct half-gaps. Six qualifying windows have no positive left-minus in folds 2–6. In 35 the first positive left-minus in those folds occurs at fold 3 or later. Direct replay agrees on every tested qualifying fold. Exhaustion of all 262,142 binary words of lengths 1–17 independently checks the classification.

The [prefix alias](https://github.com/eliottcassidy2000/math/blob/e9b79c6eb6331b2d811cc6b5d8eb4dfb9031fbc9/research/gilbreath_shared_prime_prefix_through_nineteen_sharp_delayed_cap.md) supplied the exact binary fold after one absolute row, but used only two initial gap heights. Here the measured unit may follow a walk with arbitrarily many initial levels. The [joint-height atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/b3ed2da47bea70df8d6dd243576c5e247bf0e2cb/abstract-concepts/mixed-witt-return-ambiguity-and-joint-height.md) suggested checking the missing height hypothesis explicitly rather than reading it off a residue chart. This proves neither that actual prime suffixes generally pass nor that a substitution in the pinned sign model is realized by the actual tape.

<details><summary>Replay (JavaScript)</summary>

```js
console.log((() => {
const limit=2_000_000;
const s=new Uint8Array(limit+1);
for(let p=2;p*p<=limit;p++)if(!s[p])for(let n=p*p;n<=limit;n+=p)s[n]=1;
const P=[];for(let p=3;p<=limit;p+=2)if(!s[p])P.push(p);
let cnt=0,none=0,later=0,three=0,good3=0,badParity=null,example=null,rej=null;
const gaps=P.slice(1).map((p,i)=>(p-P[i])/2);
const diff=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
function lucas(a,start,r){let v=0;for(let q=r;;q=(q-1)&r){v^=a[start+q];if(!q)break;}return v;}
for(let i=0;i+7<=gaps.length;i++){
 const g=gaps.slice(i,i+7), y=diff(g), vals=[...new Set(y.filter(Boolean))];
 let a=g, lefts=[],right=[], bitPair=[];
 for(let d=1;d<=6;d++){lefts.push(a.at(-2));right.push(a.at(-1));a=diff(a);}
 if(vals.length>1&&!badParity){
   let a2=y.map(v=>v%2);
   for(let d=2;d<=6;d++){
      let l=lucas(a2,6-d,d-2),r=lucas(a2,7-d,d-2);
      if(!r&&lefts[d-1]>=right[d-1]&&right[d-1]>0){badParity={p:P.slice(i,i+8),g,y,d,parents:[lefts[d-1],right[d-1]],read:[l,r]};break;}
   }
 }
 if(vals.length>1)continue;
 cnt++;
 let h=y.map(Boolean).map(Number), dstar=0;
 for(let d=2;d<=6;d++){
   let l=lucas(h,6-d,d-2),r=lucas(h,7-d,d-2);
   let pred=l&r, actual=lefts[d-1]>=right[d-1]&&right[d-1]>0;
   if(pred!==+actual)throw Error(JSON.stringify({g,y,d,l,r,lefts,right}));
   if(pred&&!dstar)dstar=d;
   bitPair.push([l,r])
 }
 const uniq=new Set(g).size;
 if(!dstar)none++;else if(dstar>=3)later++;
 if(uniq>=3){three++;if(dstar)good3++;}
 if(!example&&uniq>=3&&dstar>=3)example={p:P.slice(i,i+8),g,y,dstar,bitPair};
 if(!rej&&uniq>=3&&!dstar)rej={p:P.slice(i,i+8),g,y,dstar,bitPair};
}
return {windows:gaps.length-6,cnt,none,later,three,good3,badParity,example,rej};
})());
console.log((() => {
let count=0;for(let n=1;n<=17;n++){let good=0;for(let mask=0;mask<2**n;mask++){let w=Array.from({length:n},(_,j)=>(mask>>j)&1),z=[];for(let r=0;r<n;r++){let x=0;for(let q=r;;q=(q-1)&r){x^=w[q];if(!q)break;}z.push(x);}if(z.every((v,r)=>r===n-1||v<=z[r+1])){good++;let h=z.indexOf(1);if(!w.every((v,j)=>v===(h<0?0:h===0?+(j===0):j<h?0:+(((h-1)&(j-1))===h-1))))throw Error("inverse");}}if(good!==n+1)throw Error("count");count+=2**n;}return count;
})());
```
</details>
