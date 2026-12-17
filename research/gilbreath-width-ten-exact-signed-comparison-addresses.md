# Exactly fifteen fixed signed comparisons read the sharp trigram failure

The [width-ten reconstruction census](https://github.com/eliottcassidy2000/math/blob/9ca8746f0eadc8bde3adf2f838584068096c8a2d/research/gilbreath-width-ten-trigram-one-gap-reconstruction-and-fault-banks.md) allows a whole named gap, and the [one-bit mod-5 test](https://github.com/eliottcassidy2000/math/blob/29f5750e9f4691751343e964c58f7bd55a78960f/research/heraclitus-gilbreath-width-thirteen-five-wheel-bit-collision.md) has a four-gram obstruction. Consider instead a signed comparison of adjacent operands, at a fixed absolute-difference row and column. For pinned width-ten trigrams, **exactly fifteen** comparison addresses distinguish the failure depth whenever the record is ambiguous. Thirteen never use equality on either candidate; the other two can be used with the appropriate choice of strict orientation. For a fixed bit convention [right>left], exactly fourteen addresses work.

The result holds whether the prime wheel starts of competing words are shared or allowed to differ. It is a wheel-admissible result. In contrast, a [width-thirteen four-gram record](https://github.com/eliottcassidy2000/math/blob/c431dbf2c63cf68c2266b454c964018744f23885/research/gilbreath-sharp-fourgram-no-universal-signed-comparison.md) has no universal one-sign read. This is a genuine change of observable at the next sharp width, not a contradiction with reading an entire gap.

## The exact addresses and the bit

Use zero-based indices: (t,i) compares positions i and i+1 of row t, where row zero is the input. The lists of working columns are
```
row 0: 3,4
row 1: 1,3,4
row 2: 0,1,2,3,4
row 3: 0,1,4
row 4: 0
row 6: 0
```
At (1,1) the signs are (0,+), so [right>left] works; at (1,4) they are (−,0), so [left>right] works. All other listed addresses switch between + and −. My simplest choice is (0,3): compare the fourth and fifth half-gaps. If the fifth is greater, failure is at depth four; otherwise it is at depth three. This bit avoids taking even one row of differences.

## Why the classification is exact

The five equality patterns remaining in the pinned census, with or without a shared wheel start, have the same form after orienting the later failure first:
```
A = (1,2,4,6,x,2,4,x,2,y)
B = (1,2,4,x,2,4,6,x,2,y).
```
Only the last label y varies among the five patterns. The mod-3 wheel forces x to be a multiple of 3: nonzero gap residues must alternate on the two nonzero prime positions, and A already has the nonzero residue 1 before the 6 and then residue 2 after x. The label x is distinct from 6. At x=3 the first nine gaps of B occupy every prime position mod 7; at x=9,12,15 they occupy every position mod 5. Therefore x≥18, independently of y. The respective frontiers are x−9 at depth four and x−7 at depth three; all earlier leading entries are 1.

All fifteen addresses lie in the first-nine-gap triangle, so they do not depend on y. In that triangle, propagate affine expressions in x. No signed difference crosses zero on x≥18: at each stage the sign of its slope and the sign of its value at 18 are compatible. The replay checks both x=18 and the sign on x>18, to include all ties at the endpoint. This certifies the fifteen displayed addresses for all x≥18, not just a sampled height range.

For sharpness, take the two **common-wheel** records (x,y)=(33,1) and (33,9). At every address outside the display at least one of these records has the *same* signed comparison in its two words, despite their different failure depths. Both pass every wheel even with a shared start; the direct check only needs primes up to 19, since the union has at most 22 sites. Those failing addresses cannot work even with a ternary sign, so a binary one cannot rescue them.

## Exact replay

```js
const A=x=>[1,2,4,6,x,2,4,x,2],B=x=>[1,2,4,x,2,4,6,x,2];
function sign(w){let a=w.slice(),s=new Map(),h=[];
 for(let r=0,n=a.length;n;r++,n--){
  h.push(a[0]);
  for(let j=0;j+1<n;j++){
   const q=a[j+1]-a[j];s.set(r+":"+j,Math.sign(q));a[j]=Math.abs(q);
  }
 }return [s,h.findIndex(x=>x!==1)];}
function stable(w){
 const a=w.map(v=>v==="x"?[1,0]:[0,v]),s=new Map();
 for(let r=0,n=a.length;n>1;r++,n--)for(let j=0;j+1<n;j++){
   const u=a[j+1][0]-a[j][0],v=a[j+1][1]-a[j][1],t=18*u+v;
   if(u*t<0)throw Error("breakpoint");
   const p=Math.sign(t)||Math.sign(u);
   s.set(r+":"+j,[Math.sign(t),p]);a[j]=[p*u,p*v];
 }return s;}
function off(w){const a=[0];for(let x of w)a.push(a.at(-1)+2*x);return a;}
const a=stable(A("x")),b=stable(B("x"));
const lower=[...a].filter(([k,v])=>v.every((q,j)=>q!==b.get(k)[j])).map(([k])=>k);
for(const [x,p] of [[3,7],[9,5],[12,5],[15,5]])
 if(new Set(off(B(x)).map(x=>x%p)).size!==p)throw Error("small x");
const U=[];
for(const y of [1,9]){
 const X=[...A(33),y],Y=[...B(33),y],O=new Set([...off(X),...off(Y)]);
 const [a,i]=sign(X),[b,j]=sign(Y);
 if(i!==4||j!==3||[2,3,5,7,11,13,17,19].some(p=>new Set([...O].map(x=>x%p)).size===p))
   throw Error("upper witness");
 U.push([...a].filter(([k,v])=>v!==b.get(k)).map(([k])=>k));
}
const upper=U[0].filter(k=>U[1].includes(k));
const want="0:3,0:4,1:1,1:3,1:4,2:0,2:1,2:2,2:3,2:4,3:0,3:1,3:4,4:0,6:0";
if(lower.join()!==want||upper.join()!==want)throw Error([lower,upper]);
```

The comparison bit keeps the first-failure split without reconstructing the word. It is analogous to a [first-hit mark rather than a final meeting mark](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/first-drop-first-join-ferrers-frontiers.md), not a substitute for a proof of the prime-2 wall.
