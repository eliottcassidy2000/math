# One square veto saves a check but costs exact memory

Compare the [one-veto relaxation](https://github.com/eliottcassidy2000/math/blob/c94f57cbfd393f4dff7fba962cf33ddc405098e7/research/hardy-collatz-tight-triangle-single-residue-veto.md) with [the seven-added-state depth quotient](https://github.com/eliottcassidy2000/math/blob/b1fd6f94e202e644ef8828f900cf3aa2233ec714/research/collatz-selective-lift-seven-state-exact-two-price-optima.md) and [the optimal three-added-state path quotient](https://github.com/eliottcassidy2000/math/blob/b764be1e1a770b1b2b3565d1a3416df2ccfed8e3/research/collatz-square-mark-three-bit-exact-selective-quotient.md) for all square checks.

With just one forbidden residue at one chart, the three selected transfers make a **single path of twenty edges on 21 marked states**. Before the veto they made one 21-cycle, as the three chart moves compose to x→x+2 mod 7. Removing one edge leaves a path that visits each of the three base charts seven times. Any exact base-walk quotient needs seven states at each: identifying any two visits to the same base closes a selected-only walk. This argument also works for an exact nondeterministic lift that exposes base transitions, because a realization of the full twenty-edge path would repeat a state. The path itself suffices, since every unrestricted edge still resets the residue. The minimal exact model therefore adds 18 states above the unlifted graph. Testing fewer squares can increase, not decrease, the necessary observer memory.

## Sharp prices at (25,38)

Where a surviving square predicate forbids only residue 1:

| Chart of the veto | Sharp mark price | Dual walk (odd sites, halvings, marks) |
| --- | --- | --- |
| 1442 | 530+1/28 | (165,282,28) |
| 1892 | 530+1/28 | (165,282,28) |
| 1577 | 530+1/25 | (147,252,25) |

Thus if one square predicate is all that is kept, the best placement is 1577, giving `625k+950h≥13251m`. Changing the chosen forbidden residue at a fixed chart gives an isomorphic path: shift along the full 21-cycle by a multiple of three, which preserves chart names, and resets are still complete relations. The optima are only for the older wildcard resets; [newer named-reset bounds](https://github.com/eliottcassidy2000/abstract-structures/blob/c059c91fc6875f392790744d4eaab34a14836f31/abstract-concepts/collatz-square-mark-6893-named-low-reset-seam.md) solve a different relaxation.

## Replay

Use the [original graph builder](https://github.com/eliottcassidy2000/math/blob/80636e93b264c30580ac500044fea1e78d0cec06/research/collatz-square-mark-mod7-breaks-the-530-face.md) through the base check defining G and d. Append the following, which computes the uninterrupted-tape lengths, verifies the integer potential, and recovers an explicit negative-cycle witness immediately above each priced optimum. The compressed auxiliary reset nodes carry zero-cost edges back. Each displayed dual walk is in the relaxation, not a Collatz orbit.

```js
for(let veto=0;veto<3;veto++){
const pth=[1442,1892,1577], rem=[0,1,2].map(i=>Array.from({length:7},(_,r)=>{let n=0,x=r,j=i;while(j!==veto||x!==1){x=((j===1?4:3)*x+(j===1?6:2))%7;j=(j+1)%3;n++;if(n>20)throw Error('orbit');}return n;})), ds=rem.map(R=>[...new Set(R)].sort((a,b)=>a-b));
const N=G.N+18+2,A=N-2,B=N-1,cl=i=>{let j=pth.indexOf(i);return j<0?[i]:ds[j].map((k,l)=>l===0?i:G.N+(6*j)+l-1);};
const sq=new Set([0,1,2,4]),edges=[],cap=(i)=>{const a=i<10120?2+2*Math.floor(i/1265):18+2*(i-10120);const g=Math.max(4,(24-a)/2),h=Math.max(24-g,a+g-1);return [g,h];};
const idx=Array.from({length:G.N},(_,i)=>cl(i)),pot=new Int32Array(N);for(let i=0;i<G.N;i++)for(let a of idx[i])pot[a]=d[i];
for(let [i,j,w,g,word] of G.E){let cut=pth.indexOf(i);if(cut>=0&&j===pth[(cut+1)%3]&&d[j]-d[i]===25*g+38*(w-g)-530){for(let l=1;l<ds[cut].length;l++){let to=ds[(cut+1)%3].indexOf(ds[cut][l]-1);if(to<0)throw 0;edges.push([idx[i][l],idx[j][to],g,w-g,1]);}}else for(let a of idx[i])for(let b of idx[j])edges.push([a,b,g,w-g,1]);}
for(let i=0;i<G.N;i++)for(let j of idx[i]){edges.push([j,A,...cap(i),1],[A,j,0,0,0],[B,j,0,0,0]);if(i<1265)edges.push([j,B,8,31,2]);}
const run=(aa,bb,c,stop=250)=>{let d=new Int32Array(N),last=new Int32Array(N).fill(-1);let weights=Int32Array.from(edges,([i,j,g,h,m])=>aa*g+bb*h-c*m-(pot[j]-pot[i])*Math.floor(c/530));for(let t=1;t<=stop;t++){let ch=-1;for(let k=0;k<edges.length;k++){let [i,j]=edges[k],x=d[i]+weights[k];if(x<d[j]){d[j]=x;last[j]=k;ch=j;}}
if(ch<0)return [t,'yes',d];if(t%8===0){let u=ch,visited=new Set();while(u>=0&&!visited.has(u)&&last[u]>=0){visited.add(u);u=edges[last[u]][0];}if(visited.has(u)){let v=u,cy=[0,0,0,0],witness=[];do{let k=last[v], [i,j,g,h,m]=edges[k];witness.push(edges[k]);cy[0]+=g;cy[1]+=h;cy[2]+=m;cy[3]++;v=i;}while(u!==v);if(aa*cy[0]+bb*cy[1]<c*cy[2])return [t,'no',cy,witness];}}
}return [stop,'?'];};


const D=veto===2?25:28, price=530*D+1, lo=run(25*D,38*D,price), hi=run(25*(D-1),38*(D-1),530*(D-1)+1);
const expect=veto===2?[147,252,25]:[165,282,28];
if(lo[1]!=="yes"||hi[1]!=="no"||String(hi[2].slice(0,3))!==String(expect))throw Error([veto,lo[1],hi[1],hi[2]]);
if(25*expect[0]+38*expect[1]!==530*expect[2]+1)throw Error("dual price");
for(const [i,j,g,h,m] of edges)if(lo[2][j]-lo[2][i]>25*D*g+38*D*h-price*m-D*(pot[j]-pot[i]))throw Error("unpaid");
}
```
