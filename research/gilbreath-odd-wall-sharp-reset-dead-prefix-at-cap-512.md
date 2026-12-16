# Exact fastest odd-wall reset, with the first dead dyadic prefix at cap 512

The [cap-eight ordered reset](https://github.com/eliottcassidy2000/math/blob/58b5d9eed8a881e315679f3b420101df2e7156d3/research/gilbreath-cap-eight-ordered-two-reset-and-wall-machine.md) keeps first contact separate from subsequent height. [Cap sixteen already needs an actual block address](https://github.com/eliottcassidy2000/math/blob/712eca2fc5fafa9a0721f236f771b73f2ec95a99/research/gilbreath-cap-sixteen-ordered-reset-needs-a-block-address.md), not just a valuation. Here the physical fastest-reset problem has a sharp depth for every cap, but some exactly optimal prefixes cannot be extended.

## All caps: optimal depth and first synchronization height

At cap C≥1 start with all positive odd heights at most C, and even top entries in [0,C] next to the wall. Let N=ceil(C/2). The t-th driver c_t is the apex of the first t even top entries, and the wall map is x→|x−c_t|. Every fold takes an interval of consecutive odd numbers to an interval of consecutive odd numbers: it either translates/reflects the whole interval, or folds the interval about an even point and takes both runs starting at 1. Also every output has at most two preimages. Thus synchronization needs at least t=ceil(log₂ N) folds. Every **first** nontrivial synchronization occurs at height 1, since immediately before it there must be two consecutive odd possibilities, with an even midpoint. No permanence follows.

This depth is attainable by an actual tape. If t=0 there is nothing to do. Otherwise choose top entries (2^t,2^(t−1),…,2). They are within the cap since 2^t≤2N−2≤C. They have exactly these same apex drivers: a difference row on descending powers of two is the list with its first term removed. The first driver folds the original set onto the odd interval [1,2^t−1], since the upper endpoint is ≤2^(t+1)−1 and the left arm supplies the entire interval. Every subsequent driver halves that interval size.

## Dyadic caps: unique greedy drivers, but not a freely extendible tape

At C=2^m any fastest reset must halve the active set at every fold. This requires pairing every term with its unique partner across the even midpoint. Thus the only fastest driver word is C/2,C/4,…,2, though many physical tapes can give it. At depth j, the new top input a_j must be an odd multiple of C/2^j: prior entries are multiples of twice that number, so the extreme path preserves its residue up to sign. Hence dividing a length-t fastest prefix at cap C by C/2^(t+1) gives exactly a fastest tape at cap 2^(t+1), bijectively.

Counts of ordered physical fastest tapes for caps 4,8,16,32,64,128,256,512 are respectively
```
1, 2, 6, 32, 282, 4148, 102488, 4264136.
```
At cap 512, six seven-step prefixes attain every ideal driver so far but admit **no** eighth input yielding driver 2. All shorter prefixes in the census have an admissible next step. In particular this is the first **dyadic** refinement at which next-step extension can fail, not a claim about the first failure over all non-dyadic caps.

One dead prefix is (256,384,192,288,48,504,324), with drivers 256,128,64,32,16,8,4. For a new value x, its path through the triangle folds against the old suffix apices, longest last. To work backward from target 2, process the old suffix apices longest first (4,12,12,60,276,180,324), at each step replacing z by d±z restricted to [0,C]. After the first six inverse folds every candidate is at least 366. For the last inverse, d=324; no z>324 can give either 324−z≥0 or 324+z≤512. So this prefix cannot reset at the optimal depth, even with an arbitrary next input of the proper parity. This is a physical continuation obstruction, not a counterexample to Gilbreath or to existence of an optimal staircase at cap 512.

## Exact inverse-suffix census

```js
function ap(a){while(a.length>1)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));return a[0];}
const C=512, expected=[1,2,6,32,282,4148,102488,4264136];
let A=[[]];
for(let t=1;t<=8;t++){
 const N=[],z=C/2**t;let dead=0,count=0,max=0,first=null;
 for(const a of A){
  let poss=new Set([z]);const suffix=a.map((_,j)=>ap(a.slice(j)));
  for(const d of suffix){
   const next=new Set();for(const y of poss)for(const x of [d+y,d-y])if(x>=0&&x<=C)next.add(x);
   poss=next;
  }
  if(!poss.size){dead++;if(!first)first={a,suffix};}
  for(const x of poss){if(x/z%2!==1)throw Error("precision");if(t<8)N.push([...a,x]);}
  count+=poss.size;max=Math.max(max,poss.size);
 }
 if(count!==expected[t-1]||t<8&&dead)throw Error("census");
 console.log({t,count,dead,max,first});A=N;
}
```
