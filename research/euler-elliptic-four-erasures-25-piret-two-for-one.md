# A 25-lane four-erasure bank from a two-for-one Piret trade

The [26-lane Piret witness](https://github.com/eliottcassidy2000/math/blob/1fdf6622e389e6a6032d1a0c3df76eb2cb2149b2/research/elliptic-nine-cm-four-erasure-26-piret-bank.md) cannot be punctured once, even with a new CM basis. Instead delete its first two lanes (310 and 122), insert selector column 22 in those original coordinates, and choose a new basis. The resulting **25-lane** bank has ambient binary distance seven and every named outside distance at least five, with equality for some word. The current unrestricted bracket is **23–25**.

The trade can be found without guessing a basis. In the doubly punctured code, a prospective row u is hopeless if any competitor v has outside weight less than four. If the tight competitors have outside weight four, a replacement column a must satisfy u dot a=0 and v dot a=1 for every tight competitor: it has to add one bit outside u. These are simultaneous affine constraints. The eligible rows span nine dimensions at a=22. Picking a basis of them gives the columns in the certificate below.

```js
const L=[408,290,258,268,304,256,448,6,82,101,17,160,76,151,176,130,136,164,90,11,68,113,65,9,37];
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
if(new Set(L).size!==25||L.includes(0))throw Error("lanes");
const W=Array.from({length:512},(_,u)=>L.reduce((m,x,j)=>m|((pc(x&u)%2)<<j),0));
const d=Math.min(...W.slice(1).map(pc));
let dOut=25;
for(let j=0;j<9;j++)for(let u=1;u<512;u++)if(u!==(1<<j))
 dOut=Math.min(dOut,pc(W[u]&~W[1<<j]));
if(d!==7||dOut!==5)throw Error({d,dOut});
console.log({d,dOut,weights:Array.from({length:9},(_,i)=>pc(W[1<<i]))});
```

The exact named-row weights are 8,8,8,7,8,8,8,8,7. This bypasses the uniform minimum-distance-nine construction and the single-puncture obstruction. It concerns isogeny identification by cofinite exact trace streams, not a finite rank algorithm.
