# Mondrian Ferrers atlas: sharp outer checks for one lie and one erasure

Keep all seventeen physical contact reports in [Hardy's Ferrers atlas](https://github.com/eliottcassidy2000/math/blob/27240133a6600790e8d06e10fd77875122d0194b/research/mondrian-24-ferrers-contact-atlas-and-binary-read-budgets.md). Additional reports are independently evaluated pooled parities as in [Shannon's one-lie code](https://github.com/eliottcassidy2000/math/blob/0ff151575fd535e0ea363eeec10c9364fb383af5/research/mondrian-ferrers-contact-outer-one-error-checks.md), not repeats of physical contact reads.

**One error plus one flagged erasure (distance four): exactly two additional bits on the 60 generic charts, and exactly five on the 369 charts including ties.** The same figures apply to correcting three flagged erasures. **Two errors (distance five): nine independent linear checks suffice on the tied atlas; at least eight are necessary for linear checks, and at least seven for arbitrary checks.** The remaining distances in this second result are bounds, not claims of optimality.

## Distance four

For generic charts all physical distances are even. At distance two the known Ferrers-area parity XOR both height signs flips. Evaluate that parity twice in independent reports: a distance-two pair now reaches distance four; other pairs already suffice. An existing distance-two pair needs at least two additional bits.

For ties, one face has eight physical distance-one neighbors, mutually distance two. Their additional words must be distinct, and each at least distance three from the center's additional word. Four bits offer only five such words. This lower bound applies even to nonlinear checks.

For the upper bound take the existing four-bit color assignment on the seventeen contacts. Where two contacts can constitute a physical distance-two difference, their colors differ. Replace its eleven color words by the ten five-bit words of weight three and the one of weight five. All new columns have weight at least three; distinct columns differ in at least two positions. Whenever three physical contacts differ, the XOR of their columns has odd weight, hence is nonzero. These three facts give distance four for physical distances one, two, and three respectively; larger distances need no help. In the same contact ordering as Shannon, one bank is:
```
25 21 26 19 22 25 21 28 19 22 28 19 31 7 11 13 14
```

## Distance five bounds

For a nonlinear lower bound consider the eight-neighbor star again. With at most six added checks, pad to length six and XOR all words by the center's word. Neighbors have weight at least four and mutual distance at least three. Complement them: the supports now have size at most two. Two sets of size two must be disjoint, and at most one singleton is allowed, disjoint from the two-sets. The empty set cannot coexist with another word. Six positions cannot hold eight such supports. This proves the seven-bit lower bound.

For linear checks every one-contact difference forces its column to have weight at least four. Use the eleven-clique on contact labels from Shannon's proof: those eleven columns must be mutually at distance at least three. With seven added bits, complement their supports; all now have size at most three. Three-sets in this family cannot share a pair; two-sets are disjoint from other two-sets and no pair used by a two-set is in a three-set. There are at most three two-sets. If there is neither an empty set nor a singleton, the 21 pairs give 3t+e≤21 for t triples and e pairs; hence there are at most nine words. With an empty set only triples are possible besides it, giving at most eight. With a singleton there can be only one, and all other supports avoid it, so the analogous pair bound is on six positions and gives fewer than eleven. This excludes seven linear checks.

A nine-bit linear code beating the generic ten-bit BCH upper bound for a full seventeen-bit cube uses these columns:
```
345 357 279 463 370 481 254 476 463 360 401 457 440 179 450 427 503
```
It is tailored to actual atlas differences: 17 masks of physical weight one, 100 of weight two, 306 of weight three, and 596 of weight four. The replay verifies distance four and five respectively for the two printed banks.

```js
const W=[];
function walk(i,j,m) {
  m|=1<<(3*i+j);
  if(i===4&&j===2){W.push((m&~(1|1<<14))>>1);return;}
  if(i<4)walk(i+1,j,m);
  if(j<2)walk(i,j+1,m);
  if(i<4&&j<2)walk(i+1,j+1,m);
}
walk(0,0,0);
const A=W.flatMap(w=>[0,1,2].flatMap(x=>[0,1,2].map(y=>w|(x<<13)|(y<<15))));
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const D=Array.from({length:5},()=>new Set());
for(let i=0;i<A.length;i++)for(let j=0;j<i;j++){const z=A[i]^A[j],d=pop(z);if(d<=4)D[d].add(z);}
if(String(D.map(s=>s.size))!=="0,17,100,306,596")throw Error("atlas");
for(const [m,C] of [[4,[25,21,26,19,22,25,21,28,19,22,28,19,31,7,11,13,14]],[5,[345,357,279,463,370,481,254,476,463,360,401,457,440,179,450,427,503]]]){
  for(let d=1;d<m;d++)for(let z of D[d]){
    let x=C.reduce((v,c,j)=>v^(z>>j&1?c:0),0);
    if(d+pop(x)<m)throw Error([m,d,z]);
  }
}
```

Archive transfers: [Golay trit labels](https://github.com/eliottcassidy2000/math/commit/a39bad737c16866fe440b1f95a10b8895e6c7c0f) separate one output bit from the comparison that produces it; [the authenticated Mondrian bank](https://github.com/eliottcassidy2000/math/blob/db6f960239af6b3c71ef2b012a12d71644161bce/research/mondrian-24-authenticated-sites-one-error-one-erasure.md) repairs a different layer by guaranteeing some reads are truthful; [the suffix-path mixed-precision classification](https://github.com/eliottcassidy2000/math/blob/7eabad8e60d463376741e3d50d932eca8f2b7690/research/mondrian-24-shifted-path-mixed-precision-fixed-banks-classification.md) retains scalar magnitude separately. Here no physical contact is dropped and none is trusted.
