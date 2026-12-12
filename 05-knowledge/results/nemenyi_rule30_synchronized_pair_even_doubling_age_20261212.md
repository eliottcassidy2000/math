# Rule 30 synchronized phase twins through the next even doublings

[Euler's phase twins](https://github.com/eliottcassidy2000/math/blob/f968cd3ae20dcb7cbf492c3c98df14d4fc8092de/05-knowledge/results/euler_rule30_period_drops_synchronous_erosion_20261212.md) above the mixed period-four output `1100` have backward ages 1, 91 and 346 on widths 8, 16 and 32. Their common age on width **64** is **76,493**. The same value holds on every odd multiple of width 64. These are arbitrary finite ring rows, not the single-seed center column.

## Whole width-64 tree and earliest further periods

Modulo rotation and primitive block repetition, the full width-64 backward tree rooted at `01101000` (the other twin is a rotation) is:

| Primitive period | First depth | Last depth | Necklaces |
|---:|---:|---:|---:|
| 8 | 0 | 1 | 2 |
| 16 | 2 | 91 | 90 |
| 32 | 92 | 346 | 278 |
| 64 | 176 | 76,493 | 96,710 |

There are 97,080 necklaces. A primitive period-q necklace at depth h contributes exactly q/8 labeled states at depth h for **one named twin**, because the rotation-equivariant forward map sends its q labeled shifts surjectively onto the eight possible root shifts, with equal fibers. Thus one named twin has 774,974 labeled ancestors including itself, and each of the two named roots has the same total and full age distribution.

The first period-64 graft occurs at depth 176, long before period-32 ancestry expires at 346. There are just two period-64 grafts, at 176 and 347; the deepest width-64 ancestor belongs to the *later* graft. The first period-128 graft is at depth 20,739, and the only other graft from width 64 is at 76,494, exactly one step after its last width-64 leaf. The width-256 replay visits 300,001 necklaces through depth 150,076 without any primitive period-256 row. Consequently the first depth of period 128 is exactly 20,739 where width permits it, the width-128 age is at least 150,076, and **no primitive period 256 or larger occurs through depth 150,076 at any applicable width**. The width-128 tree is not closed by this census.

## Why capping widths works

For each mixed node of primitive period q, the reverse q-block on boundary states has at most two cyclic states, by Euler's two-bit return proof. They are either fixed (q-period parents), a transposition (two phase twins of period 2q), or absent. Thus new branches at a larger width graft only at previously terminal nodes. Every ancestor of primitive period greater than 256 would first have to pass 256; restriction to smaller primitive blocks preserves the depth and all arrows, so the finite prefix gives the same exclusion in arbitrarily large rings. Widths with the same dyadic budget give the same tree, regardless of odd replication. Width 8 has no temporal cycle through the marked twin, and it cannot gain a temporal cycle at a wider ring: its **forward** orbit forever lies in the period-dividing-8 rows. A finite capped search cannot omit an infinite age via a cycle attached at a larger period.

## Archive echoes

- The first period-64 depth **176** matches **176** self-converse 8-tournament classes in the March [merged-metagraph cycle-index profile](https://github.com/eliottcassidy2000/math/commit/738d456140271628e9b95e05ff0d09a6d4c65432). A depth and a class count differ; the potential transfer is to retain phase stabilizer size when summing fibers instead of counting rotation classes alone.
- Heraclitus's additive tower has degree-**120** factors at depth four. The unrelated **120** count of labeled five-vertex tournaments with maximal saving in the [hub staircase census](https://github.com/eliottcassidy2000/math/blob/6a2425eba152f0a3524f599262d11e4f569d1492/05-knowledge/results/nemenyi_erdos151_random_tournament_hub_staircase_law_20261212.md) is 5!; it counts fully ordered tournaments, not field extensions. The additive factor theorem does not predict the 20,739-step nonlinear delay here.

## Replay

The inverse reads each predecessor from one of four initial boundary states by left permutivity, checks both unused equations, and retains its least rotation after exact period reduction. The finite replay checks exhaustion at 64, first depths and grafts, and the 256-free prefix independently of the forward evaluation of two long witnesses.

```js
function inverse(word){
  const n=word.length,res=[];
  for(let a=0;a<2;a++)for(let b=0;b<2;b++){
    const x=new Uint8Array(n);x[0]=a;x[n-1]=b;
    for(let i=n-1;i>=2;i--)x[i-1]=(+word[i])^(x[i]|x[(i+1)%n]);
    if((x[0]^(x[1]|x[2]))!==+word[1]||(x[n-1]^(x[0]|x[1]))!==+word[0])continue;
    res.push(x.join(""));
  }
  return res;
}
function normal(w){
  while(w.length%2===0 && w.slice(0,w.length/2)===w.slice(w.length/2))w=w.slice(0,w.length/2);
  const a=w+w,n=w.length;
  let i=0,j=1,k=0;
  while(i<n&&j<n&&k<n){
    const x=a[i+k],y=a[j+k];
    if(x===y){k++;continue;}
    if(x>y){i=i+k+1;if(i===j)i++;}
    else {j=j+k+1;if(i===j)j++;}
    k=0;
  }
  let t=Math.min(i,j);return a.slice(t,t+n);
}
function walk(cap,max=300000){
  const root=normal("01101000"), seen=new Map(), periods={};
  let layer=new Set([root]),depth=0,labels=0, grafts={}, prior=new Map(), deepest=root;
  while(layer.size && seen.size<max){
    let Q=new Set();
    for(const w of layer){
      if(seen.has(w))throw Error("cycle");
      seen.set(w,depth);
      const a=periods[w.length]??={first:depth,last:depth,N:0,witness:w};
      a.last=depth;a.N++;a.lastWitness=w;deepest=w;labels+=w.length/root.length;
      for(const x of new Set(inverse(w.length*2<=cap?w+w:w).map(normal))){
        if(x.length>w.length){const g=grafts[x.length]??={n:0,first:depth+1,last:depth+1};g.n++;g.last=depth+1;}
        Q.add(x);if(!prior.has(x))prior.set(x,w);
      }
    }
    depth++;layer=Q;
  }
  const transitions=[];for(let w=deepest; prior.has(w);){const p=prior.get(w);if(w.length>p.length)transitions.push([w.length,seen.get(w),w,p]);w=p;}return {grafts,transitions,cap,age:depth-1,visited:seen.size,labels,complete:!layer.size,periods};
}
function forward(w){
  const n=w.length;
  return [...w].map((x,i)=> (+w[(i+n-1)%n]) ^ ( (+x) | (+w[(i+1)%n]) )).join("");
}
for(const [w,k] of [
  ["0000011111100111011100110001100011111101110110110001101110110011",76493],
  ["00000010001010000001010000010100100100000010011110100011110100001111100101000111101000111010001001001111010010000001010000001101",20739]
]){
  let x=w;
  for(let t=0;t<k;t++)x=forward(x);
  if(normal(x)!=="00001101")throw Error("forward witness");
}

const U=walk(64), V=walk(256,300000);
const sizes=Object.values(U.periods).map(x=>x.N).join();
if (!U.complete || U.age!==76493 || U.visited!==97080 || U.labels!==774974 ||
    sizes!=="2,90,278,96710" || U.grafts[64].first!==176 || U.grafts[64].last!==347 ||
    U.grafts[64].n!==2) throw Error("width-64 census");
if (V.complete || V.age!==150076 || V.visited!==300001 ||
    V.periods[128].first!==20739 || V.grafts[128].n!==2 ||
    V.grafts[128].last!==76494 || V.periods[256]) throw Error("width-256 prefix");
console.log({U,V});
```
