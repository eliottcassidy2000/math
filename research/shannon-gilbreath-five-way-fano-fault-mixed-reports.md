# Five-way Gilbreath fiber: mixed parity repairs one wrong read without rereading a site

2026-12-21 Shannon. The [Euler five-way path membership register](https://github.com/eliottcassidy2000/math/blob/0f4040eb0380580c7c8065821f054d59b2b7bd9f/research/euler-wheel1155-five-way-shared-wheel-vs-adjacency.md) and [Euclid's raw fault budgets](https://github.com/eliottcassidy2000/math/blob/2f62dc1290143e3e476b06042ef941c17b0627e2/research/euclid-gilbreath-five-way-membership-fault-optima.md) admit a sharp mixed-reading extension. Interpret a mixed parity as an independently supplied Boolean report of an XOR of named memberships, *not* as an XOR computed from already noisy individual reads. The physical membership reports themselves cannot be reread. 

Choose x=membership at 6, y=membership at 48, z=membership at 18. With the five words in Euler's order their encodings x+2y+4z are 3,1,4,2,0. Complemented raw reads at other offsets are normalized: two separate physical sites for x, two for y, six for z. All seven nonzero pairwise difference vectors in F2^3 occur, since the four ordinary words form a plane and the fifth is outside it.

## Fixed independent parity reports

Allow mixed forms x+y,x+z,y+z,x+y+z, each at most once. Table gives minimum total reads for required minimum Hamming distance d, at most the indicated number of mixed reports. A target e wrong reports and r flagged erasures requires d>=2e+r+1.

| d |0|1|2|3|4|
|---:|---:|---:|---:|---:|---:|
|1|3|3|3|3|3|
|2|6|4|4|4|4|
|3|impossible|7|7|6|6|
|4|impossible|impossible|9|8|7|
|5|impossible|impossible|impossible|impossible|10|
|6|impossible|impossible|impossible|impossible|impossible|

For d=3 the seven-read one-mixed solution necessarily uses two physical reads of each x,y,z and the triple XOR x+y+z. For six reads, every optimum is precisely six of the seven nonzero linear forms: a punctured Fano simplex. In particular a six-read fixed bank must include at least three mixed forms. To prove uniqueness analytically, let d(u) count the reports nonorthogonal to u, for u!=0. Their sum is 4n=24, so all seven distances >=3 leave only three excess units. For each nonzero form v with multiplicity m_v, summing d(u) over u·v=1 gives 2n+2m_v. Thus 2m_v is the sum of the excess units over those four u, at most three, and m_v<=1. The six forms must be distinct. Four or five reads cannot give distance three even if arbitrary nonlinear Boolean readouts are allowed: for five readouts and five candidate words each of the ten pair distances must be at least three, and a column contributes at most six. Equality forces all pair distances three, impossible since the sum of the three pair distances on any triple is even.

## Feedback: one pair XOR and six reads, sharp

Feedback makes the improvement even more striking: allow ONLY the mixed parity x+y (once), with no physical rereads. Six worst-case reports suffice for one wrong answer, and five are impossible even with unrestricted adaptive Boolean questions. For the latter, after a first query splits five targets into groups a,b, a transcript with remaining four reports has weighted volume 5a+b (one lie still available for the a targets, none for b). Each first answer must have volume <=16. This requires both a<=2 and b<=2, contradiction.

The following finite decision recursion constructs a six-step strategy with only x+y and the physical capacities above. Its state A,B consists of candidate masks with respectively zero or one errors so far. A second error removes a candidate. Choosing the first feasible form in order x,y,z,x+y yields the checked strategy. The capacity for x+y is one, not repeated. Actual complemented membership locations are normalized before updating. All 35 simulations (five candidates, no lie or lie at each of six possible times) recover the true word.

```js
const words=[3,1,4,2,0],pop=x=>x.toString(2).split("1").length-1;
const mask=Array.from({length:7},(_,j)=>words.reduce((a,x,i)=>a|((pop(x&(j+1))%2)<<i),0));
const mem=new Map;
function find(A,B,C,h){
 if(pop(A|B)<=1)return {leaf:A|B?Math.log2(A|B):-1};
 if(!h||(h+1)*pop(A)+pop(B)>2**h)return null;
 let key=[A,B,...C,h].join();if(mem.has(key))return mem.get(key);
 for(let j of [0,1,3,2]){
  if(!C[j])continue;
  let D=C.slice();D[j]--;let out=[];
  for(let b of [0,1]){
   let P=b?mask[j]:31^mask[j];
   out.push(find(A&P,(B&P)|(A&~P),D,h-1));
   if(!out.at(-1))break;
  }
  if(out.length===2&&out[1]){
   let q={q:j+1,zero:out[0],one:out[1]};mem.set(key,q);return q;
  }
 }
 mem.set(key,null);return null;
}
let T=find(31,0,[2,2,1,6,0,0,0],6);
for(let i=0;i<5;i++)for(let l=0;l<=6;l++){
 let q=T,t=0,C=Array(7).fill(0);
 while(q.q){let j=q.q;C[j-1]++;
  let b=(pop(words[i]&j)%2)^+(++t===l);q=b?q.one:q.zero;}
 if(q.leaf!==i||C[0]>2||C[1]>2||C[2]>1||C[3]>6||t>6)throw Error("decode");
}
```

To replay the full fixed table, enumerate x-count 0..2,y-count 0..2,z-count 0..6 and the 16 subsets of {3,5,6,7}. For each feasible bank calculate d(u) for all u=1..7. This is exhaustive since every normalized physical read is one of the three forms and each mixed report occurs at most once.

## Archive geometry

* [THM-4911 tournament signature simplex and Fano-line code](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-4911-the-signature-simplex-of-a-tournament-equicentric-equilateral-skew-hadamard-and-the-fano-line-code.md): the five-address difference set realizes the full seven-point Fano geometry, not merely a five-letter code.
* [Hamming puncture high-root affine dependency ledger](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/slack_seminar_hamming_puncture_high_root_affine_dependency_census_20261210.md): puncturing the simplex preserves three-distance but four-distance requires its entire seven-point bank.
* [Rule 90 on the Golay centroid clock](https://github.com/eliottcassidy2000/math/blob/main/research/heraclitus_first_42_rule90_golay_centroid_clock.md): the mixed report is a local XOR transport, analogous to an extra named syndrome rather than an additional physical sample.

The actual finite words have no proven consecutive-prime realization. The read model assumes an oracle for independent mixed reports; no claim that arithmetic automatically supplies it. This isolates a concrete reconstruction target for a prime-side comparison algebra: one protected pairwise XOR, not another full point bank.
