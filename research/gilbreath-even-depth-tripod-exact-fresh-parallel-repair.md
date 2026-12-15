# The literal dyadic theta reaches the exact parallel benchmark at even binary depth

For (N=2^{2m}), (mge2), there is a panel of (N+1) literal dyadic reads and a fresh parallel repair of exactly (lceil(N+1)/6ceil) on its worst branch. Together with the [odd-binary-depth tripod](https://github.com/eliottcassidy2000/math/blob/00b12e3c2ca01bb2b5f0371d4762e725101ce582/research/gilbreath-balanced-literal-tripod-no-rereads.md), this achieves the unrestricted connected-bridgeless (N+1)-read first-panel benchmark at all powers of two (Nge16). This closes the extra read left in the [even-depth asymmetric approach](https://github.com/eliottcassidy2000/math/blob/139768a138445de13162a384cb1d0d02c3903826/research/gilbreath-even-depth-asymmetric-tripod-parallel-within-one.md). Literal means that the absolute difference of physical indices is a power of two; not every read belongs to the aligned cube.

## The two fibers

Write N=4h, h=3j+1≥16, and x=h+j. The two low-index fibers have width 2h and physical offsets 0 and 2h. Each is a tripod with center j. Both share the top-right arm B=(j,j+1,…,h−1). First fiber:
- A=(j,j−1,…,0,h,h+1,…,x−1).
- C=(j,x,x+1,tail), with tail the even offsets from x starting at 2 in increasing order, then the odd offsets at least 3 in decreasing order, each truncated below 2h.

Second fiber:
- A uses the same top descent and bottom segment h,…,x−4, then (x−2,x−3,x+1,x−1).
- C uses (j,x,tail), omitting x+1.

The three ports are x−1,h−1,x+3 in each fiber. The jump from x to x+2 costs stride 2; the zigzag tail changes parity once with stride 1. The altered A tail uses strides 2,1,4,2. Thus every edge is literal, all vertices are used, and matching ports adds three distinct stride-2h links. A and C swap one arm vertex, so the branch lengths after gluing are 4j+2,4j+1,4j+2, with sum N+1.

## Fresh parallel banks

Call a depth read at a shared low coordinate the comparison between the two fibers at that coordinate. Use depth reads at all common internal non-center, non-port coordinates of the named arm, with one exception on A. Within-fiber indices below are always local. After subtracting the original path parities, a read compares the two indicators of whether a changed vertex is on the suspect side of the fault. All side references in another arm have indicator 0. This normalization is legitimate because the cycle syndrome identifies the defective chain and the one available lie is spent.

- **B** is symmetric. As before, append a side read (h−1,2h−1) in each fiber. These two flags distinguish the central link and the two adjoining arms.
- **C** is ordered the same in both fibers except for the extra x+1 in the first. Append (x+1,x+3) in that fiber and (x+3,j+3) in the second. The latter is an exact flag on the short arm. On the long arm together with the link, the matched depth reads are nested. They leave just two adjacent boundaries unqueried (in the sense of adjacent candidates separated by each boundary): the physical vertices x+1 and x+3. They lie in different depth bins because a matched vertex x+2 falls strictly between them in the arm order. The chord between them splits both bins. The flag already distinguishes the short arm, on which the matched depths give distinct outputs.
- **A** omit the depth read at j−1. Append (j−1,x−1) in the first fiber and, in the second, (x+1,x+1+h/2) and (j−1,x−1), in this order. The first and last reads flag their side except on the first edge from the center; the middle read flags all of the second arm except the last edge at its port. These give the following signature check. All depth words in the first arm are distinct, except the first two edges by the center; similarly the first two edges of the second arm share a depth word. Those four edges have suffixes 000,100,010,011 respectively (first arm then second, inward to outward). The zero depth word comprises the link, the last edge of the first arm and the last two edges of the second arm; their suffixes are 000,100,011,001. For every other depth word both arms, when present, give opposite flags: 100 versus 011. Within the second arm outside the listed exceptions, a common-coordinate boundary is crossed at every step. Their last two common coordinates have reversed order, which can change which depths match between arms, but not create a repeat within the arm.

Counts: B uses 2j+1 comparisons; A uses (2j−2)+3; C uses (2j−1)+2. All are fresh and have dyadic spans. For example the second-fiber A reference x+1+h/2 lies in C, and none of the side chords is a panel edge. The connected bridgeless benchmark gives the lower bound since the largest class has 4j+2 candidates. This reconstruction is for a parity tape with one erroneous answer, not for the integer prime-gap wall.

## Small endpoint

At N=16 the three explicit branch paths and their three-read repair banks are:
```
{
  "T": [
    [
      0,
      1,
      9,
      5,
      3,
      2
    ],
    [
      0,
      4,
      12,
      13,
      14,
      6,
      2
    ],
    [
      0,
      8,
      7,
      15,
      11,
      10,
      2
    ]
  ],
  "Q": [
    [
      [
        1,
        3
      ],
      [
        1,
        5
      ],
      [
        7,
        9
      ]
    ],
    [
      [
        4,
        6
      ],
      [
        5,
        13
      ],
      [
        12,
        14
      ]
    ],
    [
      [
        7,
        11
      ],
      [
        8,
        10
      ],
      [
        13,
        15
      ]
    ]
  ]
}
```
For each branch, number its internal vertices by position from 0, assigning both hubs and all vertices off branch the zero indicator. The interval signatures of the three named reads separate every candidate. All 17 initial and 3 follow-up comparisons are distinct on each branch.

## Portable replay

```js
function replay(h,details=false){
 const j=(h-1)/3,n=2*h,x=h+j, seq=(a,b)=>Array.from({length:b-a+1},(_,i)=>a+i);
 const l=[...seq(x+2,n-1).filter(v=>!(v-x&1)),...seq(x+3,n-1).filter(v=>v-x&1).reverse()];
 const A=[...seq(0,j).reverse(),...seq(h,h+j-1)], B=seq(j,h-1), C=[j,x,x+1,...l];
 const Ar=[...seq(0,j).reverse(),...seq(h,h+j-4),h+j-2,h+j-3,h+j+1,h+j-1],Cr=[j,x,...l];
 const L=[A,B,C],R=[Ar,B,Cr];const paths=[L,R],panel=new Set();
 const key=(u,v)=>[Math.min(u,v),Math.max(u,v)].join(',');
 const pow=d=>d>0&&!(d&(d-1));
 function add(u,v){if(!pow(Math.abs(u-v))||panel.has(key(u,v)))throw Error([h,u,v]);panel.add(key(u,v));}
 for(let f=0;f<2;f++){if(new Set(paths[f].flat()).size!==n||paths[f].flat().length!==n+2)throw Error('fiber');for(const P of paths[f])for(let i=1;i<P.length;i++)add(P[i-1]+f*n,P[i]+f*n);}
 for(let b=0;b<3;b++){if(L[b].at(-1)!==R[b].at(-1))throw Error('port');add(L[b].at(-1),n+L[b].at(-1));}
 for(let b=0;b<3;b++){
  const left=L[b],right=R[b];
  const marks=left.filter((v,i)=>i>0&&i<left.length-1&&right.includes(v)&&!(b===0&&v===j-1));
  const Q=marks.map(v=>[v,n+v]);
  if(b===0) Q.push([j-1,h+j-1],[n+x+1,n+x+1+h/2],[n+j-1,n+h+j-1]);
  if(b===1) Q.push([h-1,n-1],[n+h-1,2*n-1]);
  if(b===2) Q.push([x+1,x+3],[n+x+3,n+j+3]);
  for(const [u,v] of Q)if(!pow(Math.abs(u-v))||panel.has(key(u,v)))throw Error(['new read',h,b,u,v]);
  if(new Set(Q.map(([u,v])=>key(u,v))).size!==Q.length)throw Error('repeat');
  const a=left.length-1,tlen=left.length+right.length-1;
  const bit=(u,t)=>{
    if(u<n){const d=left.indexOf(u);return +(d>0&&t<a&&t>=a-d);}
    const d=right.indexOf(u-n);return +(d>0&&t>a&&t<=a+d);
  };
  const signatures=Array.from({length:tlen},(_,t)=>Q.map(([u,v])=>bit(u,t)^bit(v,t)).join(''));
  if(new Set(signatures).size!==tlen||Q.length!==Math.ceil(tlen/2))throw Error(['bank',h,b]);
  if(details&&b===0){const z={};signatures.forEach((s,t)=>(z[s.slice(0,-3)]??=[]).push([t,s.slice(-3)]));text(Object.values(z).filter(p=>p.length>1));}
 }
}
for(let h=16;h<=1024;h*=4) replay(h);
```
