# A linear first-probe height floor for universal Gilbreath observation

This extends the [cap-three obstruction](https://github.com/eliottcassidy2000/math/blob/6b0ba0b2651b11a468d8390a2d51c37f82d75623/research/weil-gilbreath-cap-three-linear-pairwise-no-universal-drive.md) and gives a general lower-bound mechanism beneath the [finite causal caps](https://github.com/eliottcassidy2000/math/blob/8e2dc463278778c2297e7622761e8d4975d086ff/research/gilbreath-causal-boundary-probe-width-six-eight.md). Use width k≥3 and initial heights in [0,H], H≥3. A first probe is **unsafe** if it irreversibly merges two different two-boundary records with the same old right edge, regardless of any later probes. Write a=floor((H+1)/4). Every first probe from zero through
```
H + (2k−5)a
```
is unsafe. Thus a universal fixed drive, even with no horizon limit or prescribed input parity, needs maximum probe at least H+(2k−5)a+1. In particular at H=3 the first probe must be at least 2k−1. If the first probe may depend on the old terminal value alone, the same argument with one extra padding site shows the lower bound H+(2k−7)a+1 for k≥4. These statements concern initial height and probe budgets, not prime-gap upper bounds.

## One translated block yields a full interval of failures

Fix a length r between 3 and k and positive integers d and 0≤e≤H−2d. Use the pair
```
A = (e+2d, e,…,e, e+2d, e+d)
B = (e+2d, e,…,e, e,    e+d)
```
with r−3 middle copies of e. Their old right edges agree. At each positive depth where a discrepancy survives, only the penultimate position differs, by 2d, and the last position is d. Applying a difference shortens the same pattern, until the sole discrepant pair 0 versus 2d folds against d to give d in both. The boundary b on the left is identical except at entry r−1 (indexing from 1), where it is 0 versus 2d. Before that, the first entry is e+2d and the next r−3 entries are 2d. The first probe x=e+(2r−3)d arrives at the differing entry with height d, folding the pair together; its subsequent left cascade is identical. These assertions also hold at r=3 by direct calculation. If a common suffix is appended, its later values agree: a discrepancy cannot propagate across its old right neighbor d while the two discrepant values are 0 and 2d, and it disappears at the same depth from the entire extended row. Hence any common suffix gives the same first-probe obstruction at width k.

For fixed d=a, varying e and r covers [3a,H+(2k−5)a] without holes: successive intervals start 2a apart and have H−2a+1 integers, at least 2a. For x between 1 and H−1 use the reflected pair (x−1,x,x) and (x+1,x,x) before padding. For x=0 use (1,3,2) and (1,1,2). Together these cover the bottom of the interval because 3a≤H. For the adaptive statement with the old terminal value known, put the witnesses in width k−1 and supply the desired last height as the common final site. The old full right edge may differ *between* choices of first probe; the stronger side-information model requires separate witnesses.

## Every width-three failure up to four has a real same-depth pair

For H=3,k=3 the interval is exactly 0 through 4. Below are independently checked consecutive-prime pairs showing that all five probe values can merge actual strips, even with equal depth within a pair. In each window the listed numbers are the consecutive half-gaps, starting at the named prime. After taking the indicated depth of absolute differences they give four entries: the common incoming height followed by the initial width-three strip. The last columns record the unaltered old right edge and the common new left cascade.

| Probe | Row depth | Start prime and half-gaps A | Start prime and half-gaps B | Strips | Right edge | New left |
|---:|---:|---|---|---|---|---|
| 0 | 2 | 9613: 3,2,3,1,6,3 | 14411: 4,2,4,3,5,1 | 132 / 112 | 211 | 110 |
| 1 | 1 | 67: 2,1,3,2,3 | 359: 4,3,3,2,3 | 211 / 011 | 101 | 101 |
| 2 | 0 | 67: 2,1,3,2 | 1597: 2,3,1,2 | 132 / 312 | 211 | 110 |
| 3 | 2 | 1493: 3,6,6,4,6,3 | 5869: 5,1,8,3,10,2 | 201 / 221 | 111 | 110 |
| 4 | 1 | 3187: 2,6,3,4,2 | 156631: 5,9,6,3,1 | 312 / 332 | 211 | 110 |

Each prime list is uniquely reconstructed by doubling the gaps and adding them successively; trial division over each entire interval independently verified consecutiveness. This is a local statement about merging if the contexts are replaced by a **common** subsequent drive. The two actual prime continuations need not agree. It does not prove a bound on small gaps or on the leading 1.

### Replay of the synthetic obstruction

```js

function boundary(s){let a=s.slice(),L=[],R=[];while(a.length){L.push(a[0]);R.push(a.at(-1));a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));}return {L,R};}
const update=(b,x)=>b.map(v=>x=Math.abs(x-v));
function pair(k,H,x){
 let A,B;
 if(x===0){A=[1,3,2];B=[1,1,2];}
 else if(x<H){A=[x-1,x,x];B=[x+1,x,x];}
 else outer:for(let d=1;d<=Math.floor(H/2);d++)for(let r=3;r<=k;r++){
  let e=x-(2*r-3)*d;if(e<0||e+2*d>H)continue;
  A=[e+2*d,...Array(r-3).fill(e),e+2*d,e+d];B=A.slice();B[r-2]=e;break outer;
 }
 if(!A)throw Error("missing");
 return [A.concat(Array(k-A.length).fill(0)),B.concat(Array(k-B.length).fill(0))];
}

let checked=0;
for(let H=3;H<=24;H++)for(let k=3;k<=25;k++){
  for(let x=0;x<=H+(2*k-5)*Math.floor((H+1)/4);x++){
    const [A,B]=pair(k,H,x),a=boundary(A),b=boundary(B);
    if(a.R.join()!==b.R.join() || a.L.join()===b.L.join() ||
       update(a.L,x).join()!==update(b.L,x).join())throw Error([H,k,x]);
    checked++;
  }
}
if(checked!==45425)throw Error(checked);
```

Archive connections: [cap-two effective toggles](https://github.com/eliottcassidy2000/abstract-structures/blob/eeee16d26d32b1d9bd397f51312afe2ff84eede9/abstract-concepts/gilbreath-cap-two-effective-toggle-address.md) motivate the absorbing midpoint; [ordered gap observers](https://github.com/eliottcassidy2000/abstract-structures/blob/eeee16d26d32b1d9bd397f51312afe2ff84eede9/abstract-concepts/disjoint-alias-exchanges-and-ordered-gap-observers.md) show why an irreversible first merger cannot be repaired by later counts; the [localized prime boundary certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/eeee16d26d32b1d9bd397f51312afe2ff84eede9/abstract-concepts/gilbreath-boundary-certificate-first-failure.md) separates this local observation obstruction from the genuine leading-edge conjecture.
