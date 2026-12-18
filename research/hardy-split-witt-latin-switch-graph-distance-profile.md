# Degree and distance profile of the order-four Latin cube switch graph

Following the [minimum checkerboard move theorem](https://github.com/eliottcassidy2000/math/blob/ffbcf061e6677e53e9647d519121afc4152a58b2/research/riemann-witt-latin-contact-register-minimum-fault-neighbors.md) and the [locked/movable component census](https://github.com/eliottcassidy2000/math/blob/2b9f90cd1224519a0a95285e48cf3e7032b062/research/split-witt-latin-minimum-switch-components-and-locked-registers.md), classify the **ordinary switch-graph degree** of each labeled order-four ternary Latin table. The degrees are only 0, 8 and 24, with respectively **15,552; 38,880; 864** tables. The 39,744-vertex movable component is bipartite and has 165,888 edges. Among its 8-degree tables, 20,736 touch one 24-degree table and 18,144 touch none; no two 24-degree tables are adjacent.

The 864 high-degree tables form one symmetry orbit. Indeed the XOR table is high-degree, and its four independent label permutations (three inputs and output) form an isotopy orbit of size 24^4/(6·4^3)=864. Each permutation of the four labels is an affine bijection on F₂². To fix XOR, the three input and one output linear parts must be equal and the output shift is determined by the three input shifts. Thus the following distance profile, computed from one XOR table, applies to every high-degree vertex:
```
distance : (8-degree tables, 24-degree tables)
0: (0, 1)
1: (24, 0)
2: (84, 0)
3: (168, 0)
4: (168, 42)
5: (840, 0)
6: (2436, 0)
7: (4728, 0)
8: (4704, 635)
9: (10512, 0)
10: (10584, 0)
11: (4464, 0)
12: (168, 186)
```
The maximum distance from a high-degree table within its component is 12; no claim is made that this is the diameter. In the physical Q16 register, the two independent tables form a Cartesian product for minimum moves; the possible counts of distance-128 neighbors are 0,8,16,24,32,48 (not all intermediate integers).

## Complete replay

Enumerate ternary Latin tables with the first line fixed to 0123, then take all 24 output relabelings, which are distinct and exhaust all labeled boards. A graph edge instantly becomes the physical minimum move by the checkerboard theorem, so it suffices to test the 216 Cartesian boxes.
```js
const X=new Uint8Array(64), M=new Uint8Array(48), G=new Map, P=[], B=[];
function pm(a,b){if(!b.length){P.push(a);return;}b.forEach(v=>pm([...a,v],b.filter(y=>y!==v)));}
pm([],[0,1,2,3]);
for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)for(let a=0;a<4;a++)for(let b=a+1;b<4;b++)
for(let s=0;s<4;s++)for(let t=s+1;t<4;t++)
 B.push([16*i+4*a+s,16*i+4*a+t,16*i+4*b+s,16*i+4*b+t,
         16*j+4*a+s,16*j+4*a+t,16*j+4*b+s,16*j+4*b+t]);
function done(){const moves=[];
 for(const q of B){const a=X[q[0]],b=X[q[1]];
  if(a!==b&&q.every((k,i)=>X[k]===([0,3,5,6].includes(i)?a:b)))moves.push(q);}
 for(const p of P)G.set([...X].map(i=>p[i]).join(""),moves);
}
function fill(z){if(z===64){done();return;}
 const a=z>>4,b=z>>2&3,c=z&3,l=4*a+b,m=16+4*a+c,n=32+4*b+c;
 let mask=15&~(M[l]|M[m]|M[n]);if(a===0&&b===0)mask&=1<<c;
 for(let k=0;k<4;k++)if(mask>>k&1){const v=1<<k;M[l]^=v;M[m]^=v;M[n]^=v;
  X[z]=k;fill(z+1);M[l]^=v;M[m]^=v;M[n]^=v;}
}
fill(0);
const adj=new Map(),types={};
for(const [x,moves] of G){const out=moves.map(q=>{const y=x.split(""),a=x[q[0]],b=x[q[1]];
 for(const c of q)y[c]=x[c]===a?b:a;const key=y.join("");if(!G.has(key))throw Error("edge");return key;});
 adj.set(x,out);const k=moves.length+":"+out.filter(y=>G.get(y).length===24).length;
 types[k]=(types[k]??0)+1;
}
const root=Array.from({length:64},(_,i)=>(i>>4)^(i>>2&3)^(i&3)).join("");
const d=new Map([[root,0]]), Q=[root], sphere={};
for(let i=0;i<Q.length;i++){const x=Q[i],k=d.get(x),v=k+":"+adj.get(x).length;
 sphere[v]=(sphere[v]??0)+1;
 for(const y of adj.get(x)){if(!d.has(y)){d.set(y,k+1);Q.push(y);}
   else if(d.get(y)%2===k%2)throw Error("odd cycle");}
}
const expectTypes={"24:0":864,"8:1":20736,"8:0":18144,"0:0":15552}, expectSphere={"0:24":1,"1:8":24,"2:8":84,"3:8":168,"4:24":42,"4:8":168,"5:8":840,"6:8":2436,"7:8":4728,"8:24":635,"8:8":4704,"9:8":10512,"10:8":10584,"11:8":4464,"12:24":186,"12:8":168};
const eq=(a,b)=>Object.keys(a).length===Object.keys(b).length&&Object.keys(a).every(k=>a[k]===b[k]);
if(!eq(types,expectTypes)||!eq(sphere,expectSphere)||Q.length!==39744)throw Error("census");
```
This is a named move graph in one fixed affine-plane menu, not a graph on all saturated cube partners.
