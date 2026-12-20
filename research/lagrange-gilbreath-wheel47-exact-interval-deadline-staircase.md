# Exact interval-read staircase from row 80 to row 128

**FINITE-EXACT.** Below are the minimum numbers of trusted mod-3 interval-subtotal bits needed to certify the actual integer row on the first 262,144 half-gaps, using the same starting prime, coarse bands and parities, and odd wheel through 47 as the [row-80 optimum](https://github.com/eliottcassidy2000/math/blob/d531031195f588a3f07bff1e4754681a70cec6a0/research/lagrange-gilbreath-row80-sharp-fourteen-interval-bits.md). Even adaptive *exact* subtotal answers cannot beat these numbers. This is the interval counterpart of the [raw-read staircase](https://github.com/eliottcassidy2000/math/blob/7b6a9c5b8febd6dab446687de0372ace531ddcf0/research/heraclitus-gilbreath-wheel47-exact-read-deadline-and-erasure-staircase.md).

| Row range | Sharp interval budget |
|---|---:|
| 80–83 | 14 |
| 84–87 | 13 |
| 88–89 | 10 |
| 90–91 | 8 |
| 92–93 | 7 |
| 94–95 | 6 |
| 96 | 4 |
| 97–113 | 3 |
| 114–115 | 2 |
| 116–127 | 1 |
| 128 | 0 |

For example, row 110 takes three checked interval subtotals versus four raw reads, matching the [three-interval certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/5992c9c6f47578735bb88926556356f77d0db37f/abstract-concepts/gilbreath-wheel47-sharp-three-interval-checks.md). Rows 116–127 already need only one interval, even though row 116 still needs two exact raw reads. Exact equality at a row implies equality at every later row. Thus for each plateau it suffices to give an upper bank for the first row and a lower witness family for the last.

## Banks and adversaries

At each plateau start the supplied negative cut list `n` has shifts in {0,−1} and positive list `p` in {0,1} for **every** legal option. Shifts are half-gap subtotal changes divided by two. For each row-changing local option some named cut moves. Pair each negative cut to the positive list cyclically; agreeing modulo 3 forces both shifts to vanish. If the positive list is empty use cut 0, which is frozen. The displayed lists may be used with exact sums too.

At the end of each plateau the lower witness array `W` contains the displayed number of bad packets, all of whose nonzero shifts equal −1 and whose cut supports are pairwise disjoint. The local replay verifies that any nonempty union of packets inside the same excursion group still changes that row, with nothing canceled between groups. An interval query on the honest path connects two packet types, using vertex 0 for all neutral endpoints. If the resulting graph is disconnected from vertex 0, toggle all packets in a non-neutral component. Every exact answer on the path is unchanged. This proves the lower bound even with feedback and explains why the polarity balance of the upper bank matters.

## Replay of every plateau

Run the [wheel grouped replay](https://github.com/eliottcassidy2000/math/blob/be221769285ec7f445a5470a6841f49720cf63b9/research/heraclitus-gilbreath-wheel47-exact-binary-deadline-distribution.md) with `if(lastLife>112)late.push` changed to `if(lastLife>0)late.push`. Retain its call `const v=certify(...)` and replace all analysis below that call as follows.

```js
const T=[{"first":80,"last":83,"r":14,"n":[31554,99445,100985,104073,141332,149679,152542,161438,189715,202317,224659,235564,235590,256419],"p":[104065,104077,126171,149687,157674,161445,163628,225278,225965,225970,235563],"si":-1,"W":[[751,[31553,31554]],[2423,[99444,99445]],[2456,[100984,100985]],[2532,[104072,104073]],[3449,[141331,141332]],[3667,[149678,149679]],[3740,[152541,152542,152547,152548]],[3972,[161437,161438]],[4652,[189714,189715]],[4946,[202315,202317]],[5491,[224658,224659]],[5732,[235563,235564]],[5732,[235589,235590]],[6239,[256418,256419]]]},{"first":84,"last":87,"r":13,"n":[31554,99445,100985,104073,141332,149679,152542,161438,189715,202317,224659,235564,256419],"p":[104065,104077,149687,157674,225278,235563],"si":-1,"W":[[751,[31553,31554]],[2423,[99444,99445]],[2456,[100984,100985]],[2532,[104072,104073]],[3449,[141331,141332]],[3667,[149678,149679]],[3740,[152541,152542,152547,152548]],[3972,[161437,161438]],[4652,[189714,189715]],[4946,[202315,202317]],[5491,[224658,224659]],[5732,[235563,235564]],[6239,[256418,256419]]]},{"first":88,"last":89,"r":10,"n":[31554,100985,104073,141332,149679,189715,202317,224659,235564,256419],"p":[104065,149687,157674,225278],"si":-1,"W":[[751,[31553,31554]],[2456,[100984,100985]],[2532,[104072,104073]],[3449,[141331,141332]],[3667,[149678,149679]],[4652,[189714,189715]],[4946,[202315,202317]],[5491,[224658,224659]],[5732,[235563,235564]],[6239,[256418,256419]]]},{"first":90,"last":91,"r":8,"n":[31554,104073,141332,149679,189715,202317,224659,235564],"p":[104065,149687,157674],"si":-1,"W":[[751,[31553,31554]],[2532,[104072,104073]],[3449,[141331,141332]],[3667,[149678,149679]],[4652,[189714,189715]],[4946,[202315,202317]],[5491,[224658,224659]],[5732,[235563,235564]]]},{"first":92,"last":93,"r":7,"n":[31554,104073,141332,149679,202317,224659,235564],"p":[104065,149687,157674],"si":-1,"W":[[751,[31553,31554]],[2532,[104072,104073]],[3449,[141331,141332]],[3667,[149678,149679]],[4946,[202315,202317]],[5491,[224658,224659]],[5732,[235563,235564]]]},{"first":94,"last":95,"r":6,"n":[31554,104073,149679,202317,224659,235564],"p":[104065,149687,157674],"si":-1,"W":[[751,[31553,31554]],[2532,[104072,104073]],[3667,[149678,149679]],[4946,[202315,202317]],[5491,[224658,224659]],[5732,[235563,235564]]]},{"first":96,"last":96,"r":4,"n":[31554,149679,202317,224659],"p":[104065,149687,157674],"si":-1,"W":[[751,[31553,31554]],[3667,[149678,149679]],[4946,[202315,202317]],[5491,[224658,224659]]]},{"first":97,"last":113,"r":3,"n":[149680,202317,224659],"p":[104065,149687],"si":-1,"W":[[3667,[149678,149680]],[4946,[202315,202317]],[5491,[224658,224659]]]},{"first":114,"last":115,"r":2,"n":[149679,224659],"p":[149686],"si":-1,"W":[[3667,[149678,149680]],[5491,[224658,224659]]]},{"first":116,"last":127,"r":1,"n":[224659],"p":[149686],"si":-1,"W":[[5491,[224658,224659]]]},{"first":128,"last":128,"r":0,"n":[],"p":[],"si":-1,"W":[]}];
const g=new Map();
for(const [i,t,E] of v.late){if(!g.has(i))g.set(i,[]);g.get(i).push([t,E]);}
const H=(E,j)=>E.reduce((s,i)=>s+(i<j?v.d[i]/2:0),0);
for(const {first,last,r,n,p,W} of T){
  if(n.length!==r||p.length>r||W.length!==r)throw Error("size");
  const occupied=new Set();
  for(const [i,E] of W){
    if(!g.has(i))throw Error("missing packet group");
    for(let j=E[0]+1;j<=E.at(-1);j++)if(H(E,j)!==0){
      if(H(E,j)!==-1||occupied.has(j))throw Error("packet overlap or sign");
      occupied.add(j);
    }
  }
  for(const [i,R] of g){
    const local=W.filter(q=>q[0]===i).map(q=>q[1]);
    for(let b=1;b<1<<local.length;b++){
      const S=local.filter((_,k)=>(b>>k)&1).flat().sort((a,b)=>a-b);
      if(!R.some(([t,E])=>t>last&&String(E)===String(S)))throw Error("lower packet");
    }
    for(const [t,E] of R){
      if(n.some(j=>![0,-1].includes(H(E,j)))||p.some(j=>![0,1].includes(H(E,j))))throw Error("bank polarity");
      if(t>first&&![...n,...p].some(j=>H(E,j)!==0))throw Error("upper cover");
    }
  }
}
if(v.late.length!==110284||T.at(-1).last!==128)throw Error("fixture");
```

Scope is limited to these finite named observations. It gives no all-length interval budget or upper bound on prime gaps.

## The first bank does not remain optimal by deletion

For the [particular row-80 bank](https://github.com/eliottcassidy2000/math/blob/d531031195f588a3f07bff1e4754681a70cec6a0/research/lagrange-gilbreath-row80-sharp-fourteen-interval-bits.md), the best retained subbank at row 88 takes 11 queries, while a fresh bank takes 10. This does not rule out a different initial bank that remains optimal after deletion. At the starts of the listed plateaus, the `[row, global optimum, optimum after deletion]` values are [[80,14,14],[84,13,13],[88,10,11],[90,8,8],[92,7,7],[94,6,7],[96,4,6],[97,3,5],[114,2,3],[116,1,2],[128,0,0]]. The check below reuses the replay's `v` and `H`.

```js
const bank=[[31554,104065,1],[99445,104077,1],[100985,126171,1],[104073,149687,1],[141332,157674,1],[149679,161445,1],[152542,163628,1],[161438,225278,1],[189715,225965,1],[202317,225970,1],[224659,235563,1],[104065,235564,2],[104077,235590,2],[126171,256419,2]];
const need=new Map();
for(const [g,t,E] of v.late){
 if(t<=80)continue;
 let mask=0;
 bank.forEach(([a,b],i)=>{if((H(E,b)-H(E,a))%3)mask|=1<<i;});
 if(!mask)throw Error("uncovered option");
 need.set(mask,Math.max(t,need.get(mask)??0));
}
const costs=T.map(({first})=>{
 const X=[...need].filter(([,t])=>t>first);
 let opt=Infinity;
 for(let m=0;m<(1<<bank.length);m++)if(X.every(([q])=>q&m))opt=Math.min(opt,m.toString(2).replace(/0/g,"").length);
 return opt;
});
if(String(costs)!=="14,13,11,8,7,7,6,5,3,2,0")throw Error("deletion staircase");
```
