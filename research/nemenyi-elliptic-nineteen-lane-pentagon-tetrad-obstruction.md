# A pentagon-tetrad obstruction for 19 elliptic trace lanes

The [Golay 20-lane bank](https://github.com/eliottcassidy2000/math/blob/adfaa5d154f22dae15eb0b473c51a7ea89b78356/research/elliptic-nine-cm-three-erasure-golay-19-20.md) leaves 19 open. A different, self-dual 20-coordinate parent with five disjoint tetrads also nearly reaches 19: **all 640 codimension-one-and-puncture choices have twelve eligible CM words, all of weight five, but they span exactly eight dimensions**. This is not a classification of 19-coordinate codes.

## Parent and complete search

Take five blocks of four coordinates indexed in a cycle. Each tetrad T_i is 1111 on block i and zero elsewhere. A generator G_i is 0011 on block i and 0101 on each of its two neighboring blocks. Take the binary span E of all ten rows. They are independent and mutually orthogonal, so E is self-dual. Its only weight-four words are the five tetrads, as the direct enumeration below verifies.

A length-19 solution cannot have a weight-four word except possibly a named weight-four row: if an unnamed weight-four word meets any named row, that row's outside test fails; if it meets none it is orthogonal by disjoint support to the entire named basis and has support on unused coordinates, impossible in the span. Named weight-four rows were ruled out at length 19 by the [existing lower bound](https://github.com/eliottcassidy2000/math/blob/adfaa5d154f22dae15eb0b473c51a7ea89b78356/research/elliptic-nine-cm-three-erasure-golay-19-20.md). Thus a nine-dimensional pre-puncture subcode of E must omit all five T_i. As a hyperplane in the ten-dimensional parent, it must evaluate to one on every tetrad under its defining functional; the five evaluations on the G_i are free. This gives 32 hyperplanes, and each can be punctured at 20 coordinates. Testing every nonzero word as a candidate named row allows arbitrary changes of all nine CM basis rows.

The proof uses the parity and support pattern only; it does not concern cryptographic protections. The trace implication uses the established row criterion: all words except zero and the named word must have at least four ones outside its support. This is an obstruction to infinite exact trace identification after lane loss in this fixed family, not a finite BSD test.

## Replay

```js
const pc=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
const T=Array.from({length:5},(_,i)=>15<<(4*i));
const G=Array.from({length:5},(_,i)=>(3<<(4*i))^(5<<(4*((i+1)%5)))^(5<<(4*((i+4)%5))));
const B=[...T,...G], F=Array.from({length:1024},(_,u)=>B.reduce((s,x,i)=>s^((u>>i&1)?x:0),0));
if(new Set(F).size!==1024||F.filter(x=>pc(x)===4).sort((a,b)=>a-b).join()!==T.join())throw Error("parent");
const ranks={}, weights={};let winner=null;
for(let m=0;m<32;m++){
 const E=F.filter((_,u)=>!(pc(u&(31|(m<<5)))%2));
 for(let a=0;a<20;a++){
  const mask=((1<<20)-1)^(1<<a), S=E.map(x=>x&mask);
  if(new Set(S).size!==512||S.some(y=>y&&pc(y)<4))throw Error("ambient");
  const good=S.filter(x=>x&&S.every(y=>!y||x===y||pc(y&~x)>=4));
  const bb=[];for(let x of good){for(const v of bb)x=Math.min(x,x^v);if(x)bb.push(x);}
  ranks[bb.length]=(ranks[bb.length]??0)+1;
  const w=good.reduce((a,x)=>(a[pc(x)]=(a[pc(x)]??0)+1,a),{});
  weights[JSON.stringify(w)]=(weights[JSON.stringify(w)]??0)+1;
  if(bb.length===9&&!winner)winner=[m,a,good];
 }
}
console.log(ranks,weights,winner);
```
