# Two spare reads connect all 59 optimal Gilbreath banks

**FINITE-EXACT.** This resolves the reconfiguration question in [Littlewood's four-island census](littlewood-gilbreath-optimal-pin-bank-reconfiguration-cubes.md). Use precisely the cap-ten 46-gap model, the wheel through 7, no supplied span, and the 43 prescribed third-row entries. A bank is legal when it forces exactly the two reference tapes. Each move adds or drops exactly one read. The sharp cap for connecting all 59 optimum banks is **17** slots, two above optimum.

The lower bound is the earlier census: 15 is minimal, so at cap 16 every segment between distinct size-15 banks is a single replacement (one add and one drop). Those replacements have four separate components.

The new upper bound uses a **nonoptimal 16-read bridge in each of three links**. Let A be in the 11-bank component and B in one of the three four-cubes. For each line below, I is a verified 16-read bank, and each of A and B differs from I by one element outside I. Thus `A → A∪I → I → I∪B → B` stays at size at most 17, using single additions/deletions (split each arrow into its single-read operations). All supersets of legal banks stay legal. The only new legality checks are the three I's. This is the same principle as reopening an inner routing layer in the [positive Petersen slice](euler-pollock-positive-inner-paths-reconnect-petersen.md), except the routing layer here is above the optimum in read count.

| Cube | Island bank A | Bridge I | Cube bank B | DFS states at I |
|---|---|---|---|---:|
| 1 | 1,3,9,10,12,14,15,18,23,27,30,31,34,38,42 | 1,3,9,10,12,14,15,18,22,24,27,30,31,34,38,42 | 1,3,9,10,12,15,18,22,24,27,30,31,36,38,42 | 14093 |
| 2 | 1,3,9,10,12,14,15,18,23,27,30,31,36,38,42 | 1,3,9,10,12,14,15,18,23,25,28,30,31,36,38,42 | 1,3,9,10,12,14,15,18,23,25,28,36,37,38,42 | 11341 |
| 3 | 1,3,9,10,12,14,15,18,23,27,30,31,34,38,42 | 1,3,9,10,12,14,15,18,22,23,26,30,31,34,38,42 | 1,3,9,10,12,15,18,22,23,26,30,31,36,38,42 | 9689 |

## Exact replay (JavaScript)

```js
const O=[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292];
const links=[[[1,3,9,10,12,14,15,18,23,27,30,31,34,38,42],[1,3,9,10,12,14,15,18,22,24,27,30,31,34,38,42],[1,3,9,10,12,15,18,22,24,27,30,31,36,38,42],14093],[[1,3,9,10,12,14,15,18,23,27,30,31,36,38,42],[1,3,9,10,12,14,15,18,23,25,28,30,31,36,38,42],[1,3,9,10,12,14,15,18,23,25,28,36,37,38,42],11341],[[1,3,9,10,12,14,15,18,23,27,30,31,34,38,42],[1,3,9,10,12,14,15,18,22,23,26,30,31,34,38,42],[1,3,9,10,12,15,18,22,23,26,30,31,36,38,42],9689]];
const D=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
const W=D(D(D(D(O).map(x=>x/2)))), ab=Math.abs;
const val=(a,b,c,d)=>ab(ab(ab(d-c)-ab(c-b))-ab(ab(c-b)-ab(b-a)));
function read(A){
  const pin=new Set(A), g=[], pos=[0], found=[]; let nodes=0;
  function f(s,a,b,c){
    nodes++;
    const j=g.length;
    if(j===46){found.push(pos.slice());return;}
    for(let x=1;x<=5;x++){
      if(j>=3&&pin.has(j-3)&&val(g[j-3],g[j-2],g[j-1],x)!==W[j-3])continue;
      const h=s+2*x, u=a|1<<(h%3), v=b|1<<(h%5), w=c|1<<(h%7);
      if(u===7||v===31||w===127)continue;
      g.push(x);pos.push(h);f(h,u,v,w);pos.pop();g.pop();
    }
  }
  f(0,1,1,1);
  const targets=new Set([O.join(),O.map(x=>x===78?82:x).join()]);
  if(found.length!==2||!found.every(x=>targets.has(x.join())))throw Error("bad bank");
  return nodes;
}
for(const [A,I,B,n] of links){
  if(A.length!==15||I.length!==16||B.length!==15||
     new Set([...A,...I]).size!==17||new Set([...B,...I]).size!==17)
    throw Error("bad link");
  read(A);read(B);if(read(I)!==n)throw Error("bridge count");
}
```

The seeds A in the table belong to the same 11-bank component; the seeds B lie one per cube, as in Littlewood's census. Inside any original component each exchange is realizable at cap 16, so the three verified bridges connect the whole set. This establishes paths among legal finite read banks, not actual prime adjacency.
