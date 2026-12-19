# Two spare slots are exactly enough to reconfigure the Gilbreath read banks

[Littlewood's four-island computation](https://github.com/eliottcassidy2000/math/blob/main/research/littlewood-gilbreath-optimal-pin-bank-reconfiguration-cubes.md) leaves a precise gap: a 16-slot cap cannot connect all [59 optimal banks](https://github.com/eliottcassidy2000/math/blob/0322201a6ae52af1069fd537860eca3373b99a77/research/heraclitus-gilbreath-all-optimal-fifteen-third-row-banks.md), and direct unions give an 18-slot cap. **The exact answer is 17 slots.** The model is fixed: the 7-wheel, no trusted span, noiseless reads, and add/delete one address at a time without admitting any extra tape.

A bank's validity is monotone under adding reads. Within one island every single exchange uses a temporary union of size 16. Between islands a direct union of two endpoints differing in two reads gives a size-17 bridge. The remaining gap is where the closest endpoints differ in three reads: their union has size 18, but a working, nonminimal, 16-read bank intercepts both sides.

Use the following zero-based banks. The first two rows join the four-island graph's three easy vertices via their unions; the third joins the last island to that connected group.
```
bridge 1
  A = 2,3,9,10,12,18,19,22,23,26,30,31,36,38,42
  B = 2,3,9,10,12,18,19,22,24,28,30,31,36,38,42

bridge 2
  A = 2,3,9,10,12,18,19,22,24,27,30,31,36,38,42
  B = 2,3,9,10,12,14,18,19,23,27,30,31,36,38,42

bridge 3
  A = 2,3,9,10,12,14,18,19,23,25,28,36,37,38,42
  B = 2,3,9,10,12,14,18,19,23,27,30,31,36,38,42
  C = 2,3,9,10,12,14,18,19,23,27,28,30,36,37,38,42
```
For the third bridge the route is A → A∪C → C → B∪C → B. Perform each stage by additions alone or removals alone, as appropriate; each intermediate bank contains a working endpoint. Both unions have size 17, and C works on the native prefix oracle. In fact C contains neither of its size-15 endpoints: it shares their 12 common reads and takes two from each of their three-address difference sets.

The lower bound does not require searching all larger banks. Since 15 is the minimum, under cap 16 the only possible moves between distinct 15-read banks are through a single 16-read common superset. They are therefore single exchanges and cannot leave their island. Thus two spare slots are necessary, not just sufficient for our route.

## Replay

Use the same exact rival oracle as in the linked 59-bank census. For each bank below, check that the oracle returns no rival. The component computation in Littlewood's note identifies the endpoints; the union-cardinality checks verify the upper bound independently of any search over 17-read banks.
```js
const O=[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292];
const E=[[3],[10],[42],[1,2],[8,12],[12,16],[14,18],[15,19],[16,18],[4,7,9],[7,8,9],[27,28,30],[31,37,39],[31,37,41],[34,36,37],[38,39,41],[6,16,23,24],[23,24,25,26],[25,26,29,30],[31,32,35,36],[21,22,23,33,34,40],[14,21,22,33,35,36,37],[18,21,22,25,26,38,39],[21,22,23,33,35,36,37],[24,26,27,28,29,33,34,40],[6,16,20,24,25,26,27,29],[25,26,27,28,33,35,40,41],[4,6,11,13,14,16,22,24,25,29],[4,6,11,13,14,17,19,20,25,26,27,28],[4,6,11,13,14,17,20,21,22,24,30,34],[6,8,11,13,14,15,16,17,25,26,27,28]];
const diff=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
const G=diff(O).map((_,i)=>(O[i+1]-O[i])/2), W=diff(diff(diff(G)));
const bit=i=>1n<<BigInt(i), F=E.map(e=>e.reduce((m,i)=>m|bit(i),0n));
const seen=new Set(), pool=new Set();
function hit(m,left){
 if(seen.has(m))return; seen.add(m);
 let next;
 for(let j=0;j<F.length;j++)if((m&F[j])===0n&&(!next||E[j].length<next.length))next=E[j];
 if(!next){if(left)throw Error("size below 15"); pool.add(m);return}
 if(left)for(const i of next)hit(m|bit(i),left-1)
}

const T=new Uint8Array(6**4);
for(let a=1;a<=5;a++)for(let b=1;b<=5;b++)for(let c=1;c<=5;c++)for(let d=1;d<=5;d++)
 T[216*a+36*b+6*c+d]=diff(diff(diff([a,b,c,d])))[0];
const order=G.map(a=>[a,...[1,2,3,4,5].filter(b=>b!==a)]);
function rival(m){
 const pin=W.map((_,i)=>(m&bit(i))!==0n), g=[];
 let mismatch=0n;
 function go(s,m3,m5,m7,changed){
  const L=g.length;
  if(L===46){
   if(!changed)return false;
   for(let i=0;i<W.length;i++)if(T[216*g[i]+36*g[i+1]+6*g[i+2]+g[i+3]]!==W[i])
    mismatch|=bit(i);
   return mismatch!==0n;
  }
  const h=L<3?0:216*g[L-3]+36*g[L-2]+6*g[L-1];
  for(const a of order[L]){
   if(L>=3&&pin[L-3]&&T[h+a]!==W[L-3])continue;
   const y=s+2*a,u=m3|(1<<(y%3)),v=m5|(1<<(y%5)),w=m7|(1<<(y%7));
   if(u===7||v===31||w===127)continue;
   g.push(a);if(go(y,u,v,w,changed||a!==G[L]))return true;g.pop();
  }
  return false;
 }
 go(0,1,1,1,false);return mismatch;
}

const bridges=[{"a":[2,3,9,10,12,18,19,22,23,26,30,31,36,38,42],"b":[2,3,9,10,12,18,19,22,24,28,30,31,36,38,42],"c":null},{"a":[2,3,9,10,12,18,19,22,24,27,30,31,36,38,42],"b":[2,3,9,10,12,14,18,19,23,27,30,31,36,38,42],"c":null},{"a":[2,3,9,10,12,14,18,19,23,25,28,36,37,38,42],"b":[2,3,9,10,12,14,18,19,23,27,30,31,36,38,42],"c":[2,3,9,10,12,14,18,19,23,27,28,30,36,37,38,42]}];
const pack=A=>A.reduce((z,i)=>z|bit(i),0n);
const pop=x=>{let n=0;while(x){x&=x-1n;n++}return n};
for(const {a,b,c} of bridges){
 const x=pack(a),y=pack(b);
 if(rival(x)||rival(y))throw Error("bad endpoint");
 if(!c){if(pop(x|y)!==17)throw Error("bad direct union");continue}
 const z=pack(c);
 if(rival(z)||pop(z)!==16||pop(x|z)!==17||pop(y|z)!==17)throw Error("bad bridge");
}
```
This is reconfiguration of test banks in a finite inverse problem. It does not produce any new admissible tape or certify consecutive primes.


## All shortest bridges across the hard pair of islands

[Littlewood's parallel bridge](https://github.com/eliottcassidy2000/math/blob/4d8e7c625e631e66548dd3eed061425203b84c34/research/littlewood-gilbreath-optimal-pin-bank-reconfiguration-cubes.md#sharp-buffer-17-slots-suffice) independently closes the same slot gap. The bridge census sharpens existence: between the 11-bank island and the isolated 16-bank cube there are exactly **six** endpoint pairs at distance three in number of replacements. Each pair has **four** valid middle banks at move three, giving **24 distinct middle banks** and **96 shortest add/delete paths** at cap 17. Counts here are oriented from one island to the other; reversing every path doubles the number if both orientations are counted.

Any six-move route between one of these pairs adds each of the three missing reads once and drops each of the three excess reads once. After three moves the bank must have size 16 (18 and 14 are illegal), so it has the twelve common reads, two from each side's difference set. Test the nine such middle banks for each pair using the same rival oracle. In all six cases exactly four pass. For each of those four, the move ordering on either side is forced to add both needed reads before making the removal (the added reads can be ordered either way). Indeed the other possible order, add–remove–add, visits a 15-bank after the first add and remove. Check its two candidates against the complete list of 59: neither works on either side for any of these 24 middles. Therefore each middle gives 2·2 shortest paths.

For reproducibility the endpoint masks of the six pairs are listed below, with the four passing middle masks. Bit i records zero-based address i. To check exhaustiveness, pair the members of the 11-bank component with the members of the unique cube whose closest endpoint distance is three and retain those with XOR popcount six.
```
4879394035212 4745008535052 : 4880568440332 4880333559308 4745176307212 4744236783116
4879394034828 4745008534668 : 4880568439948 4880333558924 4745176306828 4744236782732
4879393543692 4745008043532 : 4880567948812 4880333067788 4745175815692 4744236291596
4879394035210 4745008535050 : 4880568440330 4880333559306 4745176307210 4744236783114
4879393543308 4745008043148 : 4880567948428 4880333067404 4745175815308 4744236291212
4879393543690 4745008043530 : 4880567948810 4880333067786 4745175815690 4744236291594
```


## The cost in visits to capacity, even on nonshortest routes

[Hardy's parallel census](https://github.com/eliottcassidy2000/math/blob/76bb1b22d744e424ddf9916bdf08afdd23650bdc/research/hardy-gilbreath-shortest-seventeen-slot-bridges.md) also obtains the 96 shortest bridges. A different invariant is the least number of visits to size 17, allowing arbitrarily long detours. Between optimum islands the exact costs are:
* among the three easy islands, one visit;
* from the hard cube to the 11-bank island, two visits;
* from the hard cube to either other cube, **three** visits;
* inside one island, zero visits.

For one visit to 17, immediately before and after that visit the size-16 banks must communicate with their respective optimal islands at cap 16. In particular that unique size-17 bank contains a size-15 bank from each island; a union at distance at most two is necessary. This proves the lower bound of two from the hard cube to anything else.

For two visits from the hard cube to another cube, if a size-15 bank occurs between the visits, it must still belong to the hard cube (one visit cannot leave it), and the second visit cannot leave it either. Otherwise the intermediate bank C between the two visits has size 16. Let A,B be the nearest size-15 banks before and after both visits, not chosen by distance but by their occurrence on the path. In this case |A∪C|≤17 and |B∪C|≤17 (their respective size-16 neighbors are the same as at the preceding or following size-15 move). Hence |A∩C|+|B∩C|≥28. But |A∩C|+|B∩C|≤16+|A∩B|≤27, since the hard cube and either other cube have minimum replacement distance four. Contradiction. The three-visit route via the 11-bank island attains the bound. Thus the number of visits has a sharp lower bound even when move count is not optimized.
