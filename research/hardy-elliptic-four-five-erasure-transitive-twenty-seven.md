# Row-transitive nine-CM banks need 27 lanes for either four or five erasures

This continues [the 21-lane transitive three-erasure bank](https://github.com/eliottcassidy2000/math/blob/b14056345a694826e67381fcd3382dea25e5a78d/research/hardy-elliptic-three-erasure-transitive-named-bank.md). The unrestricted four-erasure question [has a 24-lane construction and a lower bound of 23](https://github.com/eliottcassidy2000/math/blob/dfe05dee00fc7f0fd2ec6d936f4f89288ff82bef/research/elliptic-four-erasure-23-qr-residual-pivot-orbits.md). If the nine named CM rows must be treated transitively, there is no solution below **27 lanes**. The same minimum of **27** holds for five erasures.

Every transitive stabilizer on nine names contains a regular subgroup isomorphic to cyclic \(C_9\) or to the translations of the \(3\times3\) grid. The earlier proof uses a transitive Sylow 3-subgroup, a central fixed-point-free element of order three, and an element moving its three blocks. Therefore the exact check need only enumerate unions of orbits of these two fixed actions up to row relabeling. Nonzero column orbits have lengths one, three, or nine; the only possible singleton, the all-ones column, contributes nothing to any split-side weight. In particular there are no transitive banks of sizes 23 or 26, and size 25 has the same split-side behavior as size 24. Size at most 20 already fails three erasures in the transitive model.

| Fixed regular row action | Max split distance at 21/22 | Max at 24/25 | 27-lane banks with split distance 5 | 27-lane banks with split distance 6 |
|---|---:|---:|---:|---:|
| Cyclic \(C_9\) | 4 | 4 | 570 | 12 |
| Grid \(C_3^2\) | 4 | 4 | 486 | 0 |

The counts concern sets of distinct nonzero lane masks for the indicated action on the named rows, not isomorphism classes. An explicit five-erasure bank is the union of the three cyclic orbits of masks **3, 11 and 37**, with the low bit the first coordinate:
```
3,6,12,24,48,96,192,384,257,
11,22,44,88,176,352,193,386,261,
37,74,148,296,81,162,324,137,274
```
The 255 nonzero linear forms on one named split side have weights at least six; cyclic symmetry gives all nine sides. The split-side tests also imply the ambient one, by evaluating that same nonzero combination on the split side of some different named row.

Thus a 27-lane bank that withstands five erasures can be cyclic, but cannot have a regular elementary-abelian row action. This is a sharp restriction on a symmetric finite trace bank. It does not rule out an asymmetric 23-lane four-erasure bank or yield a finite rank test.

## Standalone replay

```js
const text=console.log;


const pc=new Uint8Array(512);for(let i=1;i<512;i++)pc[i]=pc[i>>1]^(i&1);
const inputs=[[Array.from({length:9},(_,j)=>(j+1)%9)],[Array.from({length:9},(_,j)=>3*Math.floor(j/3)+(j+1)%3),Array.from({length:9},(_,j)=>(j+3)%9)]];
const result=[];
for(let t=0;t<inputs.length;t++){
 const act=inputs[t], T=act.map(g=>Array.from({length:512},(_,s)=>g.reduce((m,x,i)=>m|(((s>>i)&1)<<x),0)));
 const O=[], Seen=new Set();for(let s=1;s<512;s++)if(!Seen.has(s)){let l=[s];Seen.add(s);for(let i=0;i<l.length;i++)for(const a of T)if(!Seen.has(a[l[i]])){Seen.add(a[l[i]]);l.push(a[l[i]]);}O.push(l);}
 const W=O.map(L=>Uint8Array.from({length:255},(_,i)=>L.reduce((p,a)=>p+(!(a&1)&&pc[a&(2*(i+1))]),0)));
 const S=new Uint8Array(255), X=[];
 const hist={},small={},rowWeights={};let witness=null;
 const order=O.map((_,i)=>i).sort((a,b)=>O[b].length-O[a].length);
 function go(j,n){
  if(n>=21){
    const k=Math.min(...S); const h=hist[n]??={};h[k]=(h[k]??0)+1;
    if(n===19&&k===3){const w=X.flatMap(i=>O[i]).filter(a=>a&1).length;rowWeights[w]=(rowWeights[w]??0)+1;}
    if(k>(witness?.[0]??0))witness=[k,n,X.flatMap(i=>O[i])];
  }
  for(let k=j;k<O.length;k++){
   const i=order[k],m=n+O[i].length;if(m>27)continue;
   X.push(i);for(let u=0;u<255;u++)S[u]+=W[i][u];go(k+1,m);for(let u=0;u<255;u++)S[u]-=W[i][u];X.pop();
  }
 }
 go(0,0);result.push({t,hist,rowWeights,witness});
}
text(result);


const [c,g]=result;
if(c.hist[24][5]||c.hist[25][5]||g.hist[24][5]||g.hist[25][5]||
   c.hist[27][5]!==570||c.hist[27][6]!==12||
   g.hist[27][5]!==486||g.hist[27][6])throw Error("histogram");
const L=[3,6,12,24,48,96,192,384,257,11,22,44,88,176,352,193,386,261,37,74,148,296,81,162,324,137,274];
if(new Set(L).size!==27||
   Math.min(...Array.from({length:255},(_,i)=>L.filter(v=>!(v&1)&&pc[v&(2*i+2)]).length))!==6)
 throw Error("explicit witness");
```

## Six erasures: the next transitive minimum is 33

To extend the same census, set the orbit-union cap to 30. The largest split distance at 30 is six for both regular actions; there are 582 passing distance-six unions for the fixed cyclic action and 1,050 for the fixed grid action. Thus neither 30 nor 31 works at distance seven (31 differs from 30 by the useless all-ones lane), and 29 and 32 cannot occur by orbit length. Along with the above 27-lane census this excludes every smaller transitive bank. The following 33 masks give distance seven, using three length-nine orbits and two length-three ones:
```
17,34,68,136,272,33,66,132,264,
21,42,84,168,336,161,322,133,266,
25,50,100,200,400,289,67,134,268,
73,146,292,219,438,365
```
It suffices to check the first row as before. Extending the full census to 33 gives 6 such cyclic banks and 549 grid banks. The exact symmetry-restricted sequence for three through six erasures is therefore **21,27,27,33**.
