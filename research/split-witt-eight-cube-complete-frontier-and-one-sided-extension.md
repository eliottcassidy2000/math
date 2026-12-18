# The last eight-cube mark frontiers and a one-shore compression

The mixed open/closed center-packing frontier in dimension eight is now closed. The new part is
```
number of required marks       14  15  16  17  18  19  20  ≥21
maximum number of centers      22  22  22  21  21  21  20  infeasible
```
The 14-mark entry is [Euler’s result](https://github.com/eliottcassidy2000/absolute-shtuka/blob/19e307d823d4f31fd685e41f6e80736f36d35831/sources/split-witt-eight-cube-fourteen-mark-frontier.md); the new proof also compresses its joint step, from 479,424 candidate pairs of mark receipts to 512 single-side residual tests. For marks 7–13 see [the coupled frontier](https://github.com/eliottcassidy2000/math/blob/d50c30b188c5c04c12248022fdb305deccbb2bd4/research/split-witt-eight-cube-coupled-mark-frontier.md); the initial entries for marks 0–6 are 32,31,30,29,28,27,26 in the earlier [four-mark](https://github.com/eliottcassidy2000/math/blob/4c4a0b12a8dc85a46e695035be03c7ae0cf8ed52/research/split-witt-four-mark-frontier-and-near-perfect-isolation.md), [five-mark](https://github.com/eliottcassidy2000/absolute-shtuka/commit/f04cb2f3850885f1d0832c9561df512bf84e0ee0), and [six-mark](https://github.com/eliottcassidy2000/absolute-shtuka/blob/36d5615f56e95e8c394ba7b9321769e746562612/sources/split-witt-eight-cube-three-hole-mark-surplus.md) reports.

## The right test is a one-sided extension test

Let A be a parity shore with intrashore Hamming distance at least four and H(A) its opposite-parity holes, those not at distance one from A. For any compatible opposite shore B, the cross contacts form a matching. The number of contacts equals the number of B words outside H(A), so **no A marks have to be chosen first**.

For prescribed opposite size b and maximum c contacts, it suffices and is necessary to choose a distance-four set P of size b−c inside H(A) and extend P to a distance-four B of size b. Optionally some of the c added words can also lie in H(A). Even if every added word has a contact, there are at most c contacts because none can touch two points of A. The maximum number of marked centers of the composite is |A|+b−2c_actual. This is dimension-free and preserves all information needed for the scalar mark budget, though it discards which named A centers survive (recover those from the witness).

## Last frontiers

- For 22 centers with at least 17 marks, require at most two contacts by parity. A shore of size at least 14 completes, giving at most 10 marks by deficit charging; a 13+9 split forces at least 5 contacts because the 13-shore’s opposite mark cap is four.
- Thus only 12+10 and 11+11 can compete at 22. In 12+10 at least 8 opposite marks force the 12-shore into the prior unique high-capacity orbit Astar. Its sixteen opposite 8-sets cannot extend by two vertices (eight can extend by exactly one, eight by none). For 11+11, the replay classifies the 46,656 normalized 11-shores into thirteen affine-coordinate orbits. Only one permits nine opposite marks. All sixteen of its nine-mark sets are already maximal distance-four sets, so they cannot be completed to eleven. In particular the same argument also rules out a contact-free 11+10.
- At 21 centers, at least 20 marks would force 21 marks and zero contacts. A shore of size at least 13 is impossible by completion or the cap of four opposite marks. A 12+9 split would require nine opposite marks, but the 12-shore cap is eight. The 11+10 case was just excluded. There can be no packing of any order with ≥21 marks, since a subset of 21 marked centers would be contact-free.
- The three witness pairs below have respectively (22 centers, 3 contacts), (21 centers, 1 contact), and (20 centers, 0 contacts). They attain 16, 19, and 20 marks. All are checked directly. This also gives a self-contained finite upper certificate for the classical 20-word size of a length-eight binary distance-three code given the earlier small-shore censuses; that extremal code size is not a new coding-theory claim.

## Replay

As before, any shore of size ≥6 has a distance-four pair: after translating to contain 0, otherwise its other words have weight six or eight. Weight-eight cannot coexist with weight-six, and weight-six words must have disjoint two-coordinate complements. Thus normalize to 0 and 15. Every cube isometry preserving parity is a coordinate permutation followed by an even translation. To enumerate the normalized orbit, choose an ordered distance-four pair, send its first endpoint to 0, move the pair support to the first four coordinates, and finish by arbitrary permutations of that support and its complement. These are exactly the operations in the replay. The prior 12-shore upper certificate is linked above; it is reused, not assumed for 11-shores.

```js
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const all=Array.from({length:256},(_,x)=>x);
const E=all.filter(x=>!(pop(x)&1)), O=all.filter(x=>pop(x)&1);
const d=all.map(x=>all.map(y=>pop(x^y)));
function cliques(L,k,f,S=[]){
 if(!k){f(S);return;}
 for(let i=0;i+k<=L.length;i++){
  const x=L[i];cliques(L.slice(i+1).filter(y=>d[x][y]>=4),k-1,f,[...S,x]);
 }
}
function find(L,k){
 if(!k)return [];
 for(let i=0;i+k<=L.length;i++){
   const x=L[i],R=find(L.slice(i+1).filter(y=>d[x][y]>=4),k-1);
   if(R)return [x,...R];
 }
 return null;
}

const Astar=[0,15,51,60,85,106,150,169,195,216,228,255];
const H=A=>O.filter(x=>A.every(y=>d[x][y]>1));
const C=A=>A.slice().sort((x,y)=>x-y).join(',');
const N=all.filter(i=>i<16);
let perms=[];
function perm(S,L){
 if(!L.length){perms.push(S);return}
 for(const x of L)perm([...S,x],L.filter(y=>y!==x));
}
perm([],[0,1,2,3]);
const mods=perms.map(P=>N.map(x=>P.reduce((y,t,i)=>y+((x>>i&1)<<t),0)));
const axes=all.filter(x=>pop(x)===4);
const maps={};
for(const x of axes){
 const I=[0,1,2,3,4,5,6,7];const P=I.filter(i=>x>>i&1).concat(I.filter(i=>!(x>>i&1)));
 maps[x]=all.map(y=>P.reduce((z,t,i)=>z+((y>>t&1)<<i),0));
}
function cover(A,seen){
 const roots=new Set();
 for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++){
  const x=A[i]^A[j];const m=maps[x];if(!m)continue;
  for(const a of [A[i],A[j]]){
   const R=A.map(y=>m[y^a]);const s=C(R);
   if(roots.has(s))continue;roots.add(s);
   for(const u of mods)for(const v of mods)seen.add(C(R.map(x=>u[x&15]|(v[x>>4]<<4))));
  }
 }
}
function visit(A,b,c,I){
 if(I.w)return;
 I.faces++;const B=H(A),k=b-c;
 cliques(B,k,P=>{
  if(I.w)return;
  I.tests++;
  const L=O.filter(x=>P.every(y=>d[x][y]>=4)),R=find(L,c);
  if(R)I.w={A,B:[...P,...R].sort((x,y)=>x-y),P};
 });
}

const limits=[[12,12,5,512],[12,11,4,512],[12,10,2,16],
              [11,11,2,16],[11,10,1,16]];
const classes11=[],seen=new Set();
let raw11=0;
cliques(E.filter(x=>d[x][0]>=4&&d[x][15]>=4),9,T=>{
 const A=[0,15,...T];raw11++;if(seen.has(C(A)))return;
 cover(A,seen);classes11.push(A);
});
if(raw11!==46656||seen.size!==raw11||classes11.length!==13)
 throw Error('11-shore orbits');
const H9=classes11.filter(A=>find(H(A),9));
if(H9.length!==1||find(H(H9[0]),10))throw Error('nine-mark orbit');
let terminal=0;
cliques(H(H9[0]),9,P=>{
 terminal++;
 if(O.some(x=>P.every(y=>d[x][y]>=4)))throw Error('nonmaximal nine');
});
if(terminal!==16)throw Error('terminal nine count');
for(const [a,b,c,n] of limits){
 const I={faces:0,tests:0,w:null};
 for(const A of a===12?[Astar]:classes11)visit(A,b,c,I);
 if(I.w||I.tests!==n)throw Error(JSON.stringify({a,b,c,I}));
}
const W=[[[0,15,51,60,85,106,150,169,195,216,228,255],[25,38,76,82,97,127,133,138,179,188],16],[[0,15,51,60,85,106,150,169,195,216,228,255],[25,38,76,82,97,127,133,138,176],19],[[0,15,51,60,85,106,150,169,216,231],[25,38,67,94,109,112,138,181,196,251],20]];
for(const [A,B,m] of W){
 if(![A,B].every((L,i)=>L.every(x=>(pop(x)&1)===i&&L.every(y=>x===y||d[x][y]>=4))))
  throw Error('same-shore distance');
 const c=A.reduce((z,x)=>z+B.filter(y=>d[x][y]===1).length,0);
 if(A.length+B.length-2*c!==m)throw Error('witness contact count');
}
console.log({raw11,orbits11:classes11.length,terminal,limits});

```

## Archive transfers

- [Local edits versus global reads](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/README.md): discovering the complete affected row is more expensive than charging the single edit. Here each appended center pays at most one contact, independently of which half-edge is affected. A labelled four-vertex tournament can carry six XOR decision coordinates; retaining coordinate identity repairs labelled contact questions while the total contact budget needs only one bit per chosen B word.
- [Adaptive pivot charging](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/adaptive-pivot-charging/README.md): the correct resource is the size of a sufficient family rather than the count of objects touched by probes. In this case the selected free points P are sufficient pivots, and the other shore's queries have no further contribution to the scalar count.
- [Row thinning and sparse exception charging](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/sparse-exception-charging/README.md): charge each affected physical row once, not by the number of codeword pairs inspected. Here the graph matching makes that conversion exact, without any probabilistic thinning.

This is a finite syndrome comparison. It does not identify an absolute shtuka or imply arithmetic descent.
