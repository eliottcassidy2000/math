# The tight two-cell Gilbreath reserve under several wrong comparisons

Extend the [one-lie short-certificate model](https://github.com/eliottcassidy2000/math/blob/a4ea8a207aa6601f45acba8a61f3ef549daf2706/research/gilbreath-reserve-short-certificates-exact-one-lie.md), not the universal reconstruction bank. The certifier knows a particular binary lane and gives its truthful reports on named pairwise XORs. From those reports the verifier must prove reserve at least two even if up to t of the comparisons are wrong. Assume the true lane has exactly two minority cells. Denote by touches the number of reports, with repeated comparisons counted separately.

* If repetitions are allowed and there are at least t+2 majority cells, the sharp budget is **ceil((3t+4)/2)** for all t≥0.
* If only distinct comparisons are allowed and the lane has at least max(3,2t) majority cells, the sharp budget is **2t+1** for t≥2, **4** for t=1, and **2** for t=0.
* In particular two wrong comparisons cost just **five** reports on a six-cell lane with two minority cells. Repeating each of two isolated comparisons three times would cost six.

This certificate concerns the parity reserve of a specified tape. It does not count prime gaps or use the integer budget of the Gilbreath wall.

## Exact cut constraints

Let U be the pair of true minority cells. The false reserve-below-two tapes, up to global complement, are the all-majority tape and all tapes with only one minority cell. Relative to the true tape, their flip sets are U, either singleton in U, and U∪{v} for every majority v. The number of comparisons on which a flip set changes the report is its edge cut in the query multigraph. Thus certification is exactly the requirement that all these cuts have size at least t+1.

Let r count reports on the internal pair U, B count reports from U to majority cells, and M count reports solely among majority cells. The two singleton cuts give B≥2(t+1−r). The cut of U gives B≥t+1. In fact B+M≥t+2: if equality in B≥t+1 held while M=0, flipping U plus any incident majority vertex would remove at least one boundary report and add none. Hence any bank has size at least
```
r + max(2(t+1−r), t+2).
```
Minimizing over nonnegative integer r gives ceil((3t+4)/2). With no repeated comparisons r≤1; minimize over r=0,1 to get the distinct-case lower bounds stated above.

For equality with repetitions, take r=ceil(t/2) internal reports, and use t+2 distinct majority leaves, each attached to one minority vertex. Distribute them so both minority vertices have at least t+1−r leaves; their sum fits. Every cut of U plus one majority vertex removes at most one boundary edge; hence all the cut tests pass. For the distinct construction with t≥2, use one internal comparison and t private leaves per minority vertex. For t=1 use one internal comparison and three distinct leaves split as 1+2; for t=0 use two opposite-sign pairs. The extra internal comparison is what lets both singleton vetoes share a query without losing the combined veto.

For t=2 and six sites numbered 0,…,5 with minority sites 0 and 1, one witness is (0,1),(0,2),(0,3),(1,4),(1,5). There are six optimal distinct banks, obtained by choosing the two leaves for site 0. The following independent exhaustive check includes every kind of same-sign comparison:

```js
const n=6,E=[],truth=3;
for(let i=0;i<n;i++)for(let j=0;j<i;j++)E.push((1<<i)|(1<<j));
function pc(x){let r=0;for(;x;x&=x-1)r++;return r;}
let best=Infinity,ways=0;
for(let q=0;q<1<<E.length;q++){
 const k=pc(q);if(k>best)continue;let pass=true;
 for(let x=0;x<1<<n;x++){
  let c=pc(x);if(Math.min(c,n-c)>=2)continue;let distance=0;
  for(let i=0;i<E.length;i++)if(q>>i&1)distance+=pc((x^truth)&E[i])&1;
  if(distance<3){pass=false;break;}
 }
 if(pass){if(k<best){best=k;ways=0;}ways++;}
}
if(best!==5||ways!==6)throw Error([best,ways]);
```

This can certify the multiplicity asked for in the short-tape discussion when both protected odds come from the same lane. Two different lanes would not permit the internal comparison, so the calculation must not be transferred just from the aggregate reserve value two.
