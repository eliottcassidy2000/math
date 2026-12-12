# A sharp ternary cutoff for cap-five Gilbreath windows

Once the odd wheel includes 11, every window of 42 half-gaps in \(\{1,2,3,4,5\}\) has 41st difference at most 2. Depth 41 is sharp for this wheel. By contrast the wheel through 7 has a periodic cap-five word with a cell of value 3 at **every** depth from 2 onward. Thus 11 is the first prime in the successive wheel giving a uniform ternary cutoff. The result applies locally to actual consecutive primes above 11, but sharpness is claimed only for the wheel. Binary extinction and Gilbreath remain open.

This extends the [cap-four local bound](./cauchy_gilbreath_sharp_local_cap_four_wheel_20261212.md). The product state borrows the residue synchronization of Parmenides and Heraclitus; the terminal check uses the same Pascal probes as Hadamard's [borrow-register certificate](https://github.com/eliottcassidy2000/math/commit/bb47ab0e6c2341a093c77d932c39098847d23427), here on finite words small enough to audit directly.

## Why a graph on residue and two gaps suffices

First differences are at most 4. A 4 can only come from neighboring 1 and 5. It cannot be adjacent to a 0: the repeated 1 or repeated 5 needed on the equal pair would cover all residues modulo 3. Thus the second row is bounded by 3. For a 3 at depth \(2+t\), its \(t+1\) second-row ancestors must all be 0 or 3 by the maximum-cone theorem; on that alphabet the descendant is 3 times the XOR of Lucas taps.

Put \(W=3\cdot5\cdot7\cdot11\); take states \((x,a,b)\) with \(x,x+2a,x+2a+2b\) units modulo \(W\). Allow a directed transition \((x,a,b)\to(x+2a,b,c)\) only when the next site is a unit and \(\left||a-b|-|b-c|\right|\in\{0,3\}\). Thus a path of \(k\) edges records exactly \(k\) consecutive second-row ancestors of a possible 3. There are 1,440 states and 1,233 edges. The graph is acyclic, and the longest path has exactly 39 edges (two such paths). Topological elimination plus longest-path recursion gives a finite certificate, independent of integer comparison chambers beyond the three-gap read on each edge. Hence 40 second-row ancestors, as required at depth 41, are impossible. At depth 40 the replay finds a surviving path from start 727 mod 1155 and checks the actual integer difference is 3.

## Failure one prime earlier

From residue 11 modulo 105, repeat the 28 gaps printed in the replay. A period advances ordinary positions by 210 and avoids 0 mod 3, 5 and 7. Its cyclic second row is \(3\) times the binary mask **1010100000000000000000001000**, not of period dividing four. On a cyclic 28-bit tape the only vectors killed by some power of \(I+S\) have period dividing four: if a power kills a vector, a larger power of two does, so \(S^{2^k}\) fixes it, and \(\gcd(28,2^k)\) divides 4 for every \(k\). Therefore that mask never disappears, and any requested depth has a finite local witness by truncation of the periodic tape. This is an exact permutation-module obstruction, not a claim about a prime period.

## Replay

```js
const D=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
const W=1155,P=[3,5,7,11],unit=x=>P.every(p=>x%p);
const id=(x,a,b)=>x*25+(a-1)*5+b-1,G=new Map();
for(let x=0;x<W;x++)for(let a=1;a<=5;a++)for(let b=1;b<=5;b++){
  if(!unit(x)||!unit(x+2*a)||!unit(x+2*a+2*b))continue;
  const e=[];for(let c=1;c<=5;c++){
    const d=Math.abs(Math.abs(a-b)-Math.abs(b-c));
    if(unit(x+2*a+2*b+2*c)&&(d===0||d===3))e.push(id((x+2*a)%W,b,c));
  }G.set(id(x,a,b),e);
}
const deg=new Map([...G.keys()].map(u=>[u,0]));
for(const e of G.values())for(const v of e)deg.set(v,deg.get(v)+1);
const Q=[...G.keys()].filter(u=>!deg.get(u)), L=new Map(Q.map(u=>[u,0]));
let max=0;for(let i=0;i<Q.length;i++)for(const v of G.get(Q[i])){
  L.set(v,Math.max(L.get(v)??0,1+L.get(Q[i])));max=Math.max(max,L.get(v));
  deg.set(v,deg.get(v)-1);if(!deg.get(v))Q.push(v);
}
if(G.size!==1440||[...G.values()].flat().length!==1233||Q.length!==1440||max!==39)
  throw Error('graph');
const w=[2,1,5,4,5,4,5,4,3,2,1,5,1,5,1,2,1,5,1,5,1,2,3,4,3,2,1,2,3,4,5,4,5,4,3,2,3,4,3,2,3];
let x=727,b=w;for(const g of w){if(!unit(x))throw Error('site');x+=2*g}
if(!unit(x)||w.length!==41)throw Error('endpoint');
while(b.length>1)b=D(b);if(b[0]!==3)throw Error('sharpness');
const r=[1,5,4,5,1,5,4,5,4,5,4,3,2,3,4,5,4,5,4,3,2,3,4,5,4,5,1,5];
x=11;for(const g of r){
  if([3,5,7].some(p=>x%p===0))throw Error('period site');
  x+=2*g;
}
const cyclic=a=>a.map((v,i)=>Math.abs(v-a[(i+1)%a.length]));
const m=cyclic(cyclic(r));
if(x-11!==210||m.map(v=>v/3).join('')!=='1010100000000000000000001000'
   ||m.every((v,i)=>v===m[(i+4)%28]))throw Error('period mask');
console.log({states:G.size,edges:1233,max,lastThreeDepth:40});
```
