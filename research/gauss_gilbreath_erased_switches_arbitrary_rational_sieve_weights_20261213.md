# Arbitrary rational prime-tuple weights on one unchanged Gilbreath row

[Littlewood’s programming construction](https://github.com/eliottcassidy2000/math/commit/78cb18e433224be102f71174b466f75b79b1eee0) realizes a prescribed pattern bonus at each target prime q>16. Varying the two inner steps independently of the common midpoint yields **every positive rational weight table, up to a common constant**, and lowers the first active prime to the sharp value **5** in this midpoint-box model. The whole union is admissible, so this is about weights even when no setting is vetoed. Requiring consecutive-prime realization would be an additional conjectural step. There is no fixed gap cap.

## One box, two independent local parameters

Use five labels
```
b, b+M, b+M+A or b+3M−A, b+3M, b+4M,
```
with b,M,A even and 0<A<M. The raw gap words are (M,A,2M−A,M) and (M,2M−A,A,M). Normalization g=gap/2−1 followed by D gives the same three internal outputs ((M−A)/2,M−A,(M−A)/2). The first and last gaps are M, independent of the switch, so disjoint boxes with fixed external labels have exactly the same entire first difference row in every setting.

## Prime q realizes any adjacent-rational bonus with denominator ≤q−3

Let q≥5 be prime and choose integer 1≤r≤q−3. Program any nonempty partial assignment c on the switch bits. Set each b,M≡0 mod q. For bits participating in the request choose A≡+1 or −1 depending on whether the first or second location is meant to be preferred. Its preferred lift then hits +1 and the other −1. Nonparticipating boxes take A≡0. Fix additional labels at +1 and at enough further distinct residues so that permanent occupation, including the 0 hit by the boxes, is exactly v=q−r−1; leave −1 and r other residues unoccupied permanently. This is possible since 2≤v≤q−2.

The common union uses v+1=q−r≤q−1 residues. A setting that matches the partial assignment occupies v residues while every other setting occupies v+1. The ordinary singular-series factor for equal-cardinality patterns is proportional to q−ν_q, so the ratio of these weights is (r+1)/r. In particular q=5 can isolate an interaction among *any number of bits* with exact ratio 2, by occupying permanent residues {0,1,2} and making 4 the sole variable residue. Using r=2 gives ratio 3/2 instead.

Local optimality in the model: if a wheel factor varies, no setting can occupy just one residue. Otherwise all fixed locations of every box collapse to that residue, M≡0, and the two movable locations are opposites around it. Requiring either choice to stay at that residue forces the other choice there too. Thus for a factor which changes by exactly one occupied class, 1≤r≤q−3 is also necessary. At q=2 variation is impossible. At q=3, if M is nonzero then the fixed locations give two residues and reflection about 2M fixes the missing one, so either both middle choices hit the same missing residue or neither does. If M≡0 and A≠0 then the whole box union covers all three residues, forbidden by common-union admissibility. Hence 3 cannot vary for any common-admissible midpoint-box bank, and 5 is minimal.

## Global realization

Assign different sufficiently large primes to the finite list of requested adjacent-rational bonuses. Lift the residues of the even b,M,A by CRT, with A>0, M>A, and the bases far enough apart. The fixed labels can occupy a common list of positions (choose as many slots as the largest filler count among the primes, pad with repetitions of residue 0, then choose distinct even integer lifts). Let L be the span of the whole constructed union. Multiply every offset by the product of all nontarget primes ≤L. As in Littlewood’s isolation argument, the union then uses one class at each such prime, target occupation counts are preserved, and at all primes >L each pattern’s count is its cardinality. All nonconstant factors are the ones requested.

For a target positive rational table W(x), first clear its denominators to get positive integers N_x without changing ratios. For each full assignment x, create requests that only it satisfies, with bonuses (j+1)/j for j=1,…,N_x−1, each engineered at its own prime q≥j+3. Its product of bonuses is N_x. Thus the entire singular-series table is C·W(x) for one positive common constant C, and the normalized distribution on erased settings can be any strictly positive rational probability law. This does not realize zero weights (that would contradict common-union admissibility) and the construction is not asserted to have size polynomial in the bit length of W.

A more economical factor list needs O(log N_x) target primes per setting: factor an even N as 2(N/2), and an odd N>1 as 2((N−1)/2) times N/(N−1), then recurse. This improves the number of programmed primes, not necessarily the number of fixed labels or the resulting span. As an explicit small control, five target primes 5,7,11,13,17 give vacancy vectors (1,1,2,1,1), (2,1,2,1,1), (1,2,3,1,1), (1,1,2,2,2) on the four states of two switches. Their normalized weights are exactly 1,2,3,4, and a direct integer CRT build gives the same first difference row in all four cases.

## Local replay

```js
const check=(s,c)=>{if(!c)throw Error(s);};
for(const q of [5,7,11,17])for(let r=1;r<=q-3;r++){
 const u=q-r-1, keep=[...Array(u).keys()];
 for(let x=0;x<256;x++){
  const classes=new Set(keep);
  for(let i=0;i<8;i++)classes.add((x>>i&1)?1:q-1);
  check("ratio",q-classes.size===r+(x===255));
 }
}
for(let M=0;M<3;M++)for(let A=0;A<3;A++){
 const fix=new Set([0,M,3*M%3,4*M%3]);
 const modes=[(M+A)%3,(3*M-A+3)%3];
 const union=new Set([...fix,...modes]);
 if(union.size<3)check("q=3",modes.every(x=>fix.has(x))||modes[0]===modes[1]);
}
```
