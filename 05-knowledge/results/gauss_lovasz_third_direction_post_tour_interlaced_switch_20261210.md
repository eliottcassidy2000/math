# A third missing Hamilton direction via an interlaced post-tour switch (2026-12-10)

**Proved and exactly replayed.** [Cauchy's compatible-tour construction](https://github.com/eliottcassidy2000/math/commit/8e985fa75dcaa8b9598808a88cbb70765662d7dd) fills two missing directions but one fixed closing band cannot give three independent common-prefix returns. The actual binary lift can nevertheless fill a third direction: complete the two-direction tour, then switch two interlaced matching pairs in a band invisible to that intermediate deck. This gives a binary four-layer example on **432 vertices**, with full deck \(\mathbb F_2^2\times\mathbb F_3^3\), zero hidden span over the original binary quotient, and no single-tour explanation over that quotient.

## Interlaced pairs survive two switches and change the drift

Let a directed Hamilton cycle select both base edges, or both alternative edges, on a two-vertex exchange orbit in a binary band. Switching that pair swaps the successors of its two tails. One swap splits the cycle into two. A second disjoint pair of tails rejoins it exactly when its two tails occur on opposite arcs of the original cycle cut by the first pair. This is precisely cyclic interlacing of the four tails, independently of the positions of their successors.

Suppose the deck now to be added is \(\mathbb F_p\), and the alternative label of the band adds one to that new coordinate compared with the base. If two base pairs are switched, the new total return is increased by four. If two alternative pairs are switched, it decreases by four; switching one of each has no effect. The two exchanges can occur after construction of the projected Hamilton cycle; no common-prefix compatibility is being asserted for the bigger deck. Once the projected return is nonzero in the added coordinate, repeat that projected cycle \(p\) times to get a Hamilton cycle: the starting labels run through all \(p\) levels and the prefix at any projected vertex is the same on each repeat.

## Apply it to the 144-vertex projected tour

Use Cauchy's two quotient tours and the Cayley word \((a,a,b)^3\) on \(\mathbb F_3^2\). The first three binary layer base shifts are zero; the fourth is \(2\) in XOR notation. The four binary switch directions are \(2,1,3,1\). In the intermediate deck, the two labels of band 2 (zero-based indexing) are both zero, although the binary shift differs by 3. Thus on the 144-vertex projected tour there are two-vertex exchange orbits in that band, not six-vertex exchanges.

Encode vertices by \(9q+z\), where \(q\) is the quotient layer-and-binary label and \(z\) is the intermediate two-trit coordinate. The pairs of tails \((72,99)\) and \((73,100)\) interlace in the projected Hamilton cycle and both use base edges initially. Switch both. The original count of alternative edges in band 2 is six (the return word uses the second quotient tour three times, at two alternatives each); the new count is ten. The extra coordinate has unit increment on band 2 alternative edges, zero elsewhere, so its drift is \(10\equiv1\bmod3\). The three repeats give the advertised Hamilton cycle. Since all binary differences are nonzero, no original hidden switch generated any of these three directions. A lifted traversal over a single fixed quotient Hamilton cycle only has one return and cannot connect the three-dimensional hidden deck by that mechanism.

The method does not contradict the affine-line ceiling for fixed-band compatible returns: the third direction is introduced by a projected exchange on a cycle already built from multiple tours.

## Exact replay

The replay checks the original cycle against the band labels, tries every pair of exchange orbits in band 2, verifies the new projected order, and enumerates the 432 lifted vertices. Among 153 candidate pairs, 30 retain a Hamilton cycle and 24 also give nonzero third drift.

```js
const Q=4,p=3,labels=9,points=16*labels,base=[0,0,0,2],diff=[2,1,3,1],marks=[0,3,0,3,0,0,1,2];
const orders=[[0,6,10,14,1,5,8,12,2,4,9,13,3,7,11,15],[0,6,10,13,3,7,11,15,1,5,8,12,2,4,9,14]];
const pref=[[0,5,6,4],[0,5,3,4],[8,3,3,4],[8,3,3,4]].flat();
const add=(x,y)=>3*((Math.floor(x/3)+Math.floor(y/3))%3)+(x%3+y%3)%3;
const v=(q,x)=>q*labels+x;
function advance(x,t){
 const q=Math.floor(x/labels),z=x%labels,l=q>>2,b=q&3;
 return v(4*((l+1)%4)+(b^base[l]^(t?diff[l]:0)),add(z, marks[2*l+t]));
}
let x=0;const tourSequence=[0,0,1,0,0,1,0,0,1],orig=[];
for(const j of tourSequence){for(const q of orders[j])orig.push(v(q,add(x,pref[q])));x=add(x,3+j);}
if(x!==0||new Set(orig).size!==points)throw Error("orig");
const outgoing=Array(points).fill(0);
orig.forEach((u,i)=>{const w=orig[(i+1)%points];if(advance(u,0)===w)outgoing[u]=0;else if(advance(u,1)===w)outgoing[u]=1;else throw Error("edge")});
const pairs=[];
for(let b=0;b<4;b++)if(b<(b^3))for(let z=0;z<9;z++){
 const u=v(8+b,z),w=v(8+(b^3),z);
 if(outgoing[u]!==outgoing[w])throw Error("wrong band pairing");
 pairs.push([u,w,outgoing[u]]);
}
function getCycle(second){const seq=[],seen=new Set();let u=0;while(!seen.has(u)){seen.add(u);seq.push(u);u=advance(u,second[u]);}return u===0&&seq.length===points?seq:null}
let ntr=0,bad=0, win;
for(let i=0;i<pairs.length;i++)for(let j=i+1;j<pairs.length;j++){
 const t=outgoing.slice();for(const k of [i,j])for(const u of pairs[k].slice(0,2))t[u]^=1;
 const cyc=getCycle(t);if(!cyc)continue;
 ntr++;const sum=cyc.filter(u=>Math.floor(u/labels)>>2===2).reduce((s,u)=>s+t[u],0);
 if(sum%3!==0){bad++;win??={i,j,ps:[pairs[i],pairs[j]],sum,cyc};}
}
if(!win)throw Error("missing");
let seq=[],z=0;
for(let i=0;i<3;i++)for(const u of win.cyc){
 seq.push(3*u+z);if(Math.floor(u/labels)>>2===2){
  let m=outgoing[u];if(win.ps.some(x=>x[0]===u||x[1]===u))m^=1;
  z=(z+m)%3;
 }
}
if(z!==0||new Set(seq).size!==432)throw Error("lift");
console.log({numHamiltonSwitchPairs:ntr,numNonzeroDrift:bad,selected:win.ps,drift:win.sum,lift:seq.length});
```
