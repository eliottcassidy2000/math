# Five-symbol exit fibers on wheel 15: all-length exact maximum

The [five-symbol mod-3 maximum](https://github.com/eliottcassidy2000/math/blob/4e00c7e1adc90f42eb9449e5b6762173d48909f5/research/shannon-gilbreath-five-symbol-wheel3-global-sharp-fiber.md) has a different exact successor when adding the prime 5.

Let n=m+1, fix an initial point modulo15 coprime to15, use positive half-gaps from {1,2,3,4,5}, and require every marked endpoint to be a unit modulo15. We seek the maximum size of a fiber with its full leading exit list T and total half-gap span S pinned (maximize also over the initial residue). Write m=5q+r, 0≤r<5.

**Theorem.** The exact maximum is
```
r=0: 6·8^(q−1)     (q≥1)
r=1: 8^q
r=2: 2·8^q
r=3: 3·8^q
r=4: 6·8^q
```
and m=0 gives 1. Thus m=0,1,2,... begins 1,1,2,3,6,6,8,16,24,48,48,... . It satisfies F(m+5)=8F(m) for every m≥1. Its exponential base is 8^(1/5), strictly below the mod-3 base 2. The r=2 class from m=7 onward needs a different extremizing family from the all-odd tail.

## 1. A finite exact upper certificate with only the first three exits

The initial gap w_0 is fixed by T, and the entire tail parity word is fixed by invertible Pascal transport mod2. The wheel has eight residue states V=(1,2,4,7,8,11,13,14). An odd step is one of gaps 1,3,5; an even step one of 2,4. Their two nonnegative transition matrices O,E count the eligible residue transitions. A pinned span fixes the final residue.

Retain the count vector on these eight states after the first three tail steps, grouping by initial residue, w_0, the three tail parity bits, and the first three tail exits. For any continuation parity word, the true fiber is a subset of the paths from its grouped count vector with that final residue. Forgetting later integer exits and exact span can only enlarge the count. As both matrices are nonnegative, componentwise dominated vectors can be discarded even before choosing a continuation. Thus form the exact antichain of maximal eight-coordinate count vectors, apply O and E, and Pareto-reduce.

At tail lengths 37 and 42 the two antichains coincide after multiplication by 8, with no approximation. The homogeneous transfer then proves the same equality after every five further steps. The maximum coordinate in this finite recursion at m=3..42 is exactly the table above. The first three exits are essential for this short upper certificate: retaining only two leaves a factor 4/3 slack in class r=0.

```js
const V=[1,2,4,7,8,11,13,14],T=[[1,3,5],[2,4]].map(gs=>V.map(v=>gs.map(g=>V.indexOf((v+2*g)%15)).filter(i=>i>=0)));
function reduce(M){
 const C=[...M.values()].sort((a,b)=>b.reduce((s,x)=>s+x,0)-a.reduce((s,x)=>s+x,0)),A=[];
 for(let x of C)if(!A.some(y=>y.every((z,i)=>z>=x[i])))A.push(x);return A;
}
const C=new Map();
for(let p of V)for(let g=1;g<=5;g++){
 let q=(p+2*g)%15;if(!V.includes(q))continue;
 function walk(q,E,T,par,r){
  if(!r){let key=[p,g,par,T].join();if(!C.has(key))C.set(key,V.map(()=>0));C.get(key)[V.indexOf(q)]++;return;}
  for(let a=1;a<=5;a++){let z=(q+2*a)%15;if(!V.includes(z))continue;let x=a,A=[x];for(let y of E)A.push(x=Math.abs(x-y));walk(z,A,T.concat(x),par+(a%2),r-1)}
 }walk(q,[g],[],"",3);
}
let A=reduce(new Map([...C.values()].map(v=>[v.join(),v]))),old;
const F=m=>{let q=Math.floor(m/5),r=m%5;return r===0?6*8**(q-1):[0,1,2,3,6][r]*8**q;};
for(let m=3;m<=42;m++){
 if(Math.max(...A.flat())!==F(m))throw Error("upper "+m);
 if(m===37)old=A;
 if(m===42){
  const x=A.map(v=>v.join()).sort().join(";"),y=old.map(v=>v.map(x=>8*x).join()).sort().join(";");
  if(x!==y)throw Error("scaled antichain");break;
 }
 const M=new Map();for(let a of A)for(let b=0;b<2;b++){let v=V.map(()=>0);for(let i=0;i<V.length;i++)for(let j of T[b][i])v[j]+=a[i];if(v.some(x=>x))M.set(v.join(),v)}
 A=reduce(M);
}
```

This finite equality is an exact inductive certificate for every length, not an assertion inferred from a growth plot.

## 2. All-odd lower families in four length classes

Take initial gap 2 or4 with starting residue aligned so the two legal first odd tail values straddle it. The special exit register is (w_0,1,...,1). Its all-odd tail must encounter gap3 before the first opposite extreme (5 at anchor2, 1 at anchor4); this is the known normalized ternary first-1 condition. Under the mod-3 wheel the non-hold switch values alternate, so if no gap3 occurs in the first two tail slots, the forbidden opposite extreme already appears. Thus the lower family is a fixed two-step prefix filter followed by unrestricted odd transitions.

Every odd tail gap is 3 (hold) or one of 1,5 (switch). Switch deviations from 3 alternate ±2, hence the tail span is determined by its final mod3 phase. In particular paths to one final residue have the same span. Direct multiplication gives O^6=8O, so after at least one unrestricted odd step this lower count also repeats by factor8 every five slots. The explicit lower cases (initial residue, first gap, tail length, pinned maximum) are (8,4,5,6), (4,2,6,8), (7,2,3,3), (8,4,4,6), covering residues m=0,1,3,4 mod5. These tiny cases follow by the two-step filter and the eight-state transition table. The corresponding m=1 and2 maxima are1 and2, by literal enumeration. 

## 3. The missing class uses a two-prefix splice

Start at residue14 with first gap4, and choose either of the two raw prefixes
```
(4,3,5,4),   (4,5,3,4).
```
Both end at residue1, spend span16, and have right edge (4,1,1,0) and left exits (4,1,1,0). Now append an arbitrary legal odd suffix of length L=5q−1 ending at residue14 (q≥1). There are exactly 8^q such suffixes, since O^4 has entry (1,14)=8 and O^(t+5)=8O^t for t≥1. Both prefixes therefore give 2·8^q words.

All these words have the same T. To show this without enumerating the suffixes, prepend only the last 4 to the odd suffix. Its resulting left-exit tail U is of the form 1, then a (possibly empty) run of 3s, then 1s forever. Indeed before the first odd gap3 the only legal alternatives are the alternating 5,1,5,1,...; after reflecting and dividing by2 the prior 0,2 alternation has first difference2 and higher differences0. The first normalized 1 has odd apex (all earlier normalized values even), and every later normalized apex is at most1 by the cap-two maximal-cone lemma. It follows that the outer 4-exit flips from 3 to1 at that first normalized1, and cannot return.

Now prepend the other three fixed values. The simultaneous three-fold state immediately after reading the inner 4 is (1,1,0) for either order of 3,5. Reading an inner tail symbol c updates (a,b,d) to (|a−c|, |b−|a−c||, |d−|b−|a−c|||). After the initial 1 the state is (0,1,1). The cycle under c=3 is
```
(0,1,1) → (3,2,1) → (0,2,1) → (3,1,0) → (0,1,1).
```
Once the input becomes 1, the cycle is
```
(0,1,1) → (1,0,1) → (0,0,1) → (1,1,0) → (0,1,1).
```
Switching at any phase enters this second cycle in the corresponding phase within at most two steps, with the intermediate third coordinate unchanged from the periodic pattern 1,1,1,0. Thus every legal suffix gives exactly that same repeated exit register. The two prefix spans are equal, and the final wheel state fixes switch parity and therefore suffix span. This proves the lower bound for m=3+L=5q+2.

The finite antichain certificate together with these constructive lower families closes all heights. This is a genuine wheel/state gluing theorem, not a claim that legal packets are realized by consecutive primes.
