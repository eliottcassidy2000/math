# The last Rule 30 left-fringe period-16 exit, and the infinite odometers

Continuation of [the first fork census](https://github.com/eliottcassidy2000/math/commit/8727fb61cb777d584fd3ea4a7a71e2b9f257b39c) and [Euler's no-bounded-period argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797001527201279). Use the nominal left rim: R on one-sided binary words is R(x)_i=x_(i−2) XOR (x_(i−1) OR x_i), with negative coordinates zero. This does not describe the center column.

## The period-16 stage closes

The first leading-one orbit reaches period 16 at width 401. Its finite extension tree before the next doubling has exactly 15 forks and 16 exits. At width 894,235 there is precisely one leading-one orbit still of period dividing 16, of exact period 16. At width 894,236 and every larger width there is none. The following are all exits (width, fork address, previous nonzero time column as a packed integer); each exit lifts to one orbit of period 32, not two:
```
87868 r01 2602
183185 r110 59070
196190 r11100 46525
229339 r00 37971
253538 r11111 32469
271597 r11101 18721
291258 r10 16538
527725 r11110101 13223
551911 r111100 36626
555814 r11110111 57546
575212 r1111011011 23274
634887 r111101000 49071
645656 r111101001 28888
667053 r111101100 37351
770533 r11110110100 15487
894236 r11110110101 20431
```

Consequently the number of fixed points of R^16 on *arbitrary* width-W inputs stabilizes at exactly **34,541,082** from W=894,235 onward. The smaller fixed power counts stabilize at 4, 14, 98 and 3,066 for R, R², R⁴ and R⁸ respectively. These count rows, not orbits. For example, there are (34,541,082−3,066)/16=2,158,626 cycles of exact period 16 once stabilized. Rows with larger temporal period may still exist and split.

To get the fixed-point count, classify nonzero rows by the position of their first one. Because the update respects leading zero padding, the count is 1 plus the sum, over leading-one tail widths up to W, of the current sum of eligible orbit periods. For a target power P=2^q, this leading-one sum starts at 1 at width one. At a fork with p≤P it jumps by p; at a doubling whose old p satisfies 2p≤P it jumps by p, and at a doubling p=P it falls by p. An event at width w contributes its jump times max(0,W−w+1) to the cumulative count. Longer periods cannot reenter an eligible shell, since prefix projection maps any finite cycle onto a cycle of dividing period.

## Infinite recurrent prefixes give 2-adic adding machines

Let X be the inverse limit of the recurrent sets of finite left prefixes. This is also the intersection of all forward images of the infinite word space: membership in each forward image gives recurrent finite prefixes, and conversely on each finite recurrent set the map is a permutation, so its inverses commute with truncation and give a compatible preimage of every order.

Each path of compatible finite *orbits* determines a minimal invariant subset of X, the inverse limit of those cyclic permutations. For a nonzero path the first one occurs at a finite position, so Euler's unbounded-period argument applies after shifting away leading zeroes. In brief, the exact-period pair (a,z) has the unique spatial predecessor (shift(z) XOR (a OR z),a). At a period doubling this predecessor has shorter period; hence forward motion in the fixed-period pair graph starts at a state of indegree zero and cannot reach a cycle, no matter which fork arms it chooses. The initial leading-one pair has the same property, since its predecessor is the zero pair. Combined with the elementary extension rule, this forces arbitrarily large dyadic periods. Each step projects surjectively from a time cycle to the previous one. Choosing one compatible phase origin makes the maps simply reduction modulo the smaller period. The inverse limit is therefore the 2-adic integers with time update x↦x+1. All its orbits are dense in that component, since every finite cycle is traversed. The all-zero path gives the only finite component.

Thus absence of infinite nonzero periodic points on the one-sided left rim does **not** mean collapse of its recurrent set: it contains a 2-adic adding machine per compatible nonzero orbit path. The 16 distinct period-16 exits certify at least 16 such components already among leading-one words (each finite orbit extends). This is a statement about minimal sets in the inverse limit, not the number of all future forks or the transient rate of arbitrary infinite rows.

## Executable census

The following uses two initial spins, advancing width synchronously. An independent recursive implementation traversed each branch using the first reset directly; both produced all 35 events, with the same widths, addresses and bit columns.
```js
function prop(b,a,p,u) {
  let z=0;
  for(let j=0;j<p;j++){
    z|=u<<j;
    u=((b>>>j)&1)^(((a>>>j)&1)|u);
  }
  return [u,z];
}
let rows=[[0,1,"r",1]], events=[];
for(let W=2; rows.length; W++){
  let next=[];
  for(const [b,a,id,p] of rows){
    const [x,z]=prop(b,a,p,0), [y,v]=prop(b,a,p,1);
    if(x===1&&y===0){
      events.push([W,"D",p,id,b]);
      if(p<16){
        const bb=b|(b<<p), aa=a|(a<<p);
        const [end,h]=prop(bb,aa,2*p,0);
        if(end) throw Error("bad double");
        next.push([aa,h,id,2*p]);
      }
    }else if(x===0&&y===1){
      events.push([W,"F",p,id,b]);
      next.push([a,z,id+"0",p],[a,v,id+"1",p]);
    }else next.push([a,x?v:z,id,p]);
  }
  rows=next;
}
const fixed=(W,P)=>1+W+events.reduce((s,[w,k,p])=>
  s+Math.max(0,W-w+1)*(p>P?0:k==="F"||2*p<=P?p:-p),0);
const top=events.at(-1)[0];
if(events.length!==35||top!==894236||fixed(top,16)!==34541082)
  throw Error("census");
console.log([1,2,4,8,16].map(p=>fixed(top,p)));
```
