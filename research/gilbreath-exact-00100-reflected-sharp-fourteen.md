# Fourteen is sharp for the exact reflected Gilbreath terminal lift

The [eight-phase periodic core of height 14](https://github.com/eliottcassidy2000/math/blob/4ea6c8b5110dc92e6ac44853f75d294fb5796072/research/fermat-gilbreath-period-eight-sharp-fourteen-and-prime-wheel-eighteen.md) can be joined to the exact terminal word **(0,0,1,0,0)**. Thus the reflected lineage admits an infinite flag-free integer lift of height 14, improving the [exact height-16 construction](https://github.com/eliottcassidy2000/math/blob/bb9160b9879c5cc2dbdd00229c51f981eeddbfef/research/gilbreath-exact-00100-reflected-bounded-sixteen.md). The [cap-13 prefix obstruction](https://github.com/eliottcassidy2000/math/blob/30765586ef510f103db7f068d2d5f9883e25c294/research/gilbreath-isolated-flag-even-padding-linear-growth.md) is a matching lower bound. Here flag-free means every precursor has no negative adjacent difference of odd magnitude. The exact terminal row itself contains the flag.

## Geometric join

For depths 0 through 3, use the explicit rows in the replay. At depth i≥4, place a growing prefix of the periodic core on the left, of length i−1, followed by six even correction entries. The core phase is i−4 mod 8. The six corrections at depths 4 through 8 are explicit. At depth 9 they enter an exact eight-cycle for a right-moving strip with left inlet zero. The bulk has then used its final nonzero spatial column; all later added bulk columns are zero.

Why this certifies an infinite lift: the bulk obeys the cyclic absolute-difference equation, with odd differences rising. The finite join checks every boundary until depth 9. For the infinite part, the next row has one extra bulk zero before its corrections. Thus its correction vector w gives the old vector v by taking absolute differences of (0,w), in units of two. The listed cycle checks exactly those eight transitions. Every correction is even, so no correction can introduce a negative odd difference. Both systems may repeat without any bound on the reverse depth.

## Replay

```js
const transient=[[0,0,1,0,0],[1,1,1,2,2,2],[1,2,3,4,2,0,2],[2,3,1,4,0,2,2,0]];
const H=[[0,2,5],[1,1,3],[1,2,3],[2,3,5],[2,0,3],[1,3,3],[1,2,5],[2,3,1]];
const V=[[6,8,6,8,8,6,8,6],[0,14,14,14,0,14,14,14],[14,14,0,0,14,14,0,0],[14,0,14,0,14,0,14,0],[14,14,14,14,14,14,14,14]];
const join=[[3,1,1,2,1,1],[1,2,3,1,0,1],[6,4,1,0,0,1],[6,2,1,1,1,2],[1,3,2,1,2,0]];
const cycle=[[6,3,1,2,0,0],[6,3,2,0,0,0],[6,3,1,1,1,1],[6,3,2,1,2,1],[6,3,1,2,0,1],[6,3,2,0,0,1],[6,3,1,1,1,2],[6,3,2,1,2,0]];
function row(i){
 if(i<4)return transient[i];
 const phase=(i-4)%8,r=H[phase].slice();
 for(let j=0;j<i-4;j++)r.push(V[j]?.[phase]??0);
 const a=i<9?join[i-4]:cycle[(i-9)%8];
 return r.concat(a.map(x=>2*x));
}
function checkStep(a,b){
 if(a.length+1!==b.length||b.some(x=>x<0||x>14))throw Error("length or cap");
 for(let j=0;j<a.length;j++){
  const z=b[j+1]-b[j];
  if(Math.abs(z)!==a[j]||(z<0&&(z&1)))throw Error("difference");
 }
}
for(let t=0;t<8;t++){
 const bulk=t=>H[t].concat(V.map(c=>c[t]),[0,0]);
 checkStep(bulk(t).slice(0,-1),bulk((t+1)%8));
 checkStep(cycle[t].map(x=>2*x),[0,...cycle[(t+1)%8].map(x=>2*x)]);
}
for(let i=1;i<=17;i++)checkStep(row(i-1),row(i));

// Independent forward-coordinate replay of the five-column cap-13 obstruction.
// Integrate the five old increments into six new sites, then retain the first five.
let S=new Set(["0,0,1,0,0"]);const bit=[0,1,1,0];
for(let d=0;d<26;d++){
 const N=new Set();
 for(const key of S){
  const a=key.split(",").map(Number);
  function go(u,j){
   if(j===a.length){N.add(u.slice(0,5).join());return;}
   const x=u.at(-1),b=a[j];
   if(x+b<=13)go(u.concat(x+b),j+1);
   if(!(b&1)&&b&&x>=b)go(u.concat(x-b),j+1);
  }
  for(let x=bit[(d+1)%4];x<=13;x+=2)go([x],0);
 }
 S=N;
}
if(S.size)throw Error("cap 13 not excluded");
```

The cap-13 test is a relaxation: a genuine lift always projects to one of the retained first-five words. The allowed first-site parity is fixed by the reflected four-phase parity clock. This proves optimality only in that lineage. The cap-14 precursor is an integer construction, **not** a stretch of actual consecutive prime gaps. In particular the separate periodic-core residue obstruction continues to apply to the cap-14 bulk; this closes the exact terminal join, not Gilbreath's conjecture.
