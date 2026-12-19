# The first failure invisible to all one- and two-omission wall checks

In the genuine prime prefix through **43**, omit the three nonadjacent primes **19, 29, 37**. Every proper subset of these omissions preserves every leading one through 43. The full three-omission tape first heats at 43: the final half-gap parents are (1,3), so its leading half-gap is 2 and the original prime-2 leading entry becomes 3. This is the earliest possible endpoint for a three-omission failure invisible to all proper-subset **wall** checks. Allowing adjacent omissions adds exactly one other witness at that first endpoint: {31,37,41}.

This is complementary to the [exact double-overlap test](./littlewood-gilbreath-exact-double-overlap-packing-51.md). A pair's leading-one history is much less information than all its overlap cells. There is no contradiction to a seam proof requiring every cell of the relevant double overlap to stay binary.

## Exact marked readings

Use the subset masks in the displayed order of the two triples, with the first mark the least significant bit. The half-gap apices at 43 are:
```
omit from (19,29,37):  0,1,1,1,1,0,0,2
omit from (31,37,41):  0,0,1,1,1,1,1,2
```
In both full triples the final half-gap parents are (1,3). In the first triple all proper-subset parents at 43 are binary themselves; the only hot parent in the second triple's proper-subset table is (1,2) on the {31,37} tape, which still yields a cold apex. This makes the first example a failure even of a rule that checks the **two final named parents** for each proper subset, in addition to its entire preceding wall history. It is not a failure of a check of the entire double overlap.

To relate the half-gap computation to the prime-2 wall, while the previous leading value is one, a new right parent coming from the doubled half-gap triangle has value 2a. The new leading value is |1−2a|, so half-gap apex 0 or 1 preserves it, and the first apex 2 produces a 3.

## Minimality replay

Any deletion at or after a candidate retained endpoint cannot contribute to its first failure. Thus checking all triples drawn strictly below each retained endpoint through 43 proves there is no earlier endpoint; it does not require assuming anything about primes after 43. The code also tests every stage on each proper-subset tape.
```js
const P=[];
for(let p=3;p<=43;p+=2)if(P.every(q=>p%q))P.push(p);
function trace(end,skip){
  let prev=0,edge=[],ap=[];
  for(const p of P){
    if(p>end)break;
    if(skip.includes(p))continue;
    if(prev){
      let x=(p-prev)/2;
      for(let i=0;i<edge.length;i++){
        const y=x;x=Math.abs(x-edge[i]);edge[i]=y;
      }
      edge.push(x);ap.push(x);
    }
    prev=p;
  }
  return ap;
}
const out=[];
for(let j=1;j<P.length;j++){
  const end=P[j];
  for(let a=1;a<j;a++)for(let b=a+1;b<j;b++)for(let c=b+1;c<j;c++){
    const v=[P[a],P[b],P[c]];
    const full=trace(end,v);
    if(full.at(-1)<=1||full.slice(0,-1).some(x=>x>1))continue;
    if(Array.from({length:7},(_,m)=>m).some(m=>
      trace(end,v.filter((_,i)=>m>>i&1)).some(x=>x>1)))continue;
    out.push([end,...v,...Array.from({length:8},(_,m)=>
      trace(end,v.filter((_,i)=>m>>i&1)).at(-1))]);
  }
}
if(JSON.stringify(out)!==
  '[[43,19,29,37,0,1,1,1,1,0,0,2],[43,31,37,41,0,0,1,1,1,1,1,2]]')
  throw Error(JSON.stringify(out));
```

The prime lists are genuinely consecutive before editing. These are deliberately edited tapes, not a counterexample on the actual consecutive primes.
