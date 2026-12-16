# A three-site Mondrian menu that copies one bit to two sites

Extend the [single two-site exclusion](https://github.com/eliottcassidy2000/math/blob/b7c050f7f19ef4f8a73d16680a48c8d811d7e446/research/mondrian-geometric-two-site-single-signature-conflict.md) to three distinct shared shapes on three independent geometric sites. The sites are three stacked 3×1 boxes in a rational 3×3 square. Each box has two specified layouts of 130 equal-area rectangles. Exactly two of the eight assemblies are perfect integer Mondrian dissections after one common scaling: **000 and 111**. Every mixed assembly has exactly one congruent pair. Thus choosing one binary layout forces both of the other two sites to copy it *within this menu*, without moving a boundary or using a one-way seam network.

This is not a forced menu among all possible tilings of the square and does not read out a physical height port. The obstruction to passive height fanout in the [reciprocity result](https://github.com/eliottcassidy2000/math/blob/363ff3877ffbe5bbd8fced3575965be0d8f77ec4/research/mondrian-multiterminal-reciprocity-and-passive-wire-obstruction.md) remains. Nor does it escape the [2-SAT boundary for independent binary choices](https://github.com/eliottcassidy2000/math/blob/cd5cdc658bcba60b6451dd23d4ef8188309642bd/research/mondrian-two-terminal-lcm-composition-barrier.md): the implemented constraint is a cycle of three binary implications, not a ternary clause.

## The exact cut trees

Use the [pinned 42-tile square prototype](https://github.com/skyho0526/perfect-mondrian-partition/blob/17e4caa35884f07043b6e4f767c47334f754e091/PerfectMondrian/Final.lean). O is an affine copy into the leaf rectangle, X is an affine copy of its transpose, S is one atomic tile. V cuts side by side and H cuts vertically into stacked boxes. Each cut divides area in proportion to the number of atomic tiles downstream. All three sites have the same exterior box and per-tile rational area 3/130.

In the records [signature,[T_i,U_i]], put T_i at site i for option 1, and U_i at site i+1 mod 3 for option 0. The displayed signature is an unordered pair of rational lengths, written as numerator/denominator strings:

```json
[
 [
  "1/1:3/130",
  [
   [
    "V",
    "S",
    [
     "H",
     "S",
     [
      "V",
      "S",
      [
       "H",
       "O",
       [
        "V",
        "S",
        [
         "V",
         "X",
         "O"
        ]
       ]
      ]
     ]
    ]
   ],
   [
    "V",
    "S",
    [
     "H",
     "O",
     [
      "V",
      "S",
      [
       "H",
       "S",
       [
        "V",
        "S",
        [
         "V",
         "X",
         "O"
        ]
       ]
      ]
     ]
    ]
   ]
  ]
 ],
 [
  "1/130:3/1",
  [
   [
    "H",
    "S",
    [
     "V",
     "S",
     [
      "H",
      "S",
      [
       "H",
       "O",
       [
        "V",
        "S",
        [
         "V",
         "X",
         "O"
        ]
       ]
      ]
     ]
    ]
   ],
   [
    "H",
    "S",
    [
     "H",
     "O",
     [
      "V",
      "S",
      [
       "H",
       "S",
       [
        "V",
        "S",
        [
         "V",
         "X",
         "O"
        ]
       ]
      ]
     ]
    ]
   ]
  ]
 ],
 [
  "3/86:43/65",
  [
   [
    "H",
    "X",
    [
     "V",
     "S",
     [
      "V",
      [
       "H",
       "O",
       "S"
      ],
      [
       "H",
       "S",
       [
        "V",
        "X",
        "S"
       ]
      ]
     ]
    ]
   ],
   [
    "H",
    [
     "V",
     "S",
     [
      "H",
      "X",
      "S"
     ]
    ],
    [
     "V",
     "S",
     [
      "H",
      "S",
      [
       "V",
       "X",
       "O"
      ]
     ]
    ]
   ]
  ]
 ]
]
```

There are 780 atomic rectangles across the six alternatives and 777 different unordered side pairs, exactly because each of the three named S signatures occurs twice. Each repetition connects site i's 1 to its successor's 0. Thus the forbidden cases are 1→0 on the directed three-cycle, and the only cyclic binary words with none are the two constant words. In any of the six nonconstant words there is exactly one 1→0 step. The geometrically private filler signatures make this implication exact rather than a sufficient condition.

All coordinates are integral at multiplier L=434198923774229053440000, so the square side is 1302596771322687160320000. The verifier checks all 8 assemblies, including every pairwise interior-overlap test, the square bounds, exact total area, and exact swapped-side congruence. Rational partition also follows directly from the recursive cuts and the certified leaf prototype.

## Replay

Supply R as the 42 quadruples from the pinned Lean table, as BigInts. Use the literal pairs array above.

```js
function verify(R,pairs){
 const N=1366041600n; if(R.length!==42)throw Error("seed");
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 const f=(a,b)=>{let g=gcd(a,b);return [a/g,b/g]};
 const m=([a,b],c,d)=>f(a*c,b*d), plus=([a,b],[c,d])=>f(a*d+c*b,b*d);
 const n=t=>t==="S"?1n:t==="O"||t==="X"?42n:n(t[1])+n(t[2]);
 function place(t,x,y,w,h,out){
  if(t==="S"){out.push([x,y,w,h,true]);return;}
  if(t==="O"||t==="X"){for(let r of R){let [a,b,c,d]=t==="O"?r:[r[1],r[0],r[3],r[2]];out.push([plus(x,m(w,a,N)),plus(y,m(h,b,N)),m(w,c-a,N),m(h,d-b,N),false]);}return;}
  let dx=x,dy=y;for(let z of t.slice(1)){
   let W=t[0]==="V"?m(w,n(z),n(t)):w,H=t[0]==="H"?m(h,n(z),n(t)):h;
   place(z,dx,dy,W,H,out);if(t[0]==="V")dx=plus(dx,W);else dy=plus(dy,H);
  }
 }
 const board=Array.from({length:3},()=>[[],[]]);let L=1n;const sig=new Map();
 for(let i=0;i<3;i++)for(let b=0;b<2;b++){
  const t=b?pairs[i][1][0]:pairs[(i+2)%3][1][1];
  const out=board[i][b];place(t,[0n,1n],[BigInt(i),1n],[3n,1n],[1n,1n],out);
  if(out.length!==130)throw Error("count");
  for(const [x,y,w,h,e] of out){
   if(w[0]*h[0]*130n!==3n*w[1]*h[1])throw Error("area");
   for(const [a,d] of [x,y,w,h])L=L/gcd(L,d)*d;
   const k=[w.join("/"),h.join("/")].sort().join(":");
   if(!sig.has(k))sig.set(k,[]);sig.get(k).push([i,b,e]);
  }
 }
 for(let i=0;i<3;i++){
  const a=sig.get(pairs[i][0]);if(a?.length!==2||!a.some(q=>q[0]===i&&q[1]===1&&q[2])||!a.some(q=>q[0]===(i+1)%3&&q[1]===0&&q[2]))throw Error("marker");
 }
 if(sig.size!==777)throw Error("collision inventory");
 const failures=[];
 for(let z=0;z<8;z++){
   const sq=board.flatMap((v,j)=>v[z>>j&1]).map(t=>t.slice(0,4).map(([a,d])=>a*(L/d))),seen=new Set();
   let area=0n,rep=0;
   for(let i=0;i<sq.length;i++){const [x,y,w,h]=sq[i];area+=w*h;
    if(x<0||y<0||w<=0||h<=0||x+w>3n*L||y+h>3n*L)throw Error("inside");
    const key=[w,h].sort().join(":");if(seen.has(key))rep++;seen.add(key);
    for(let j=0;j<i;j++){const [X,Y,W,H]=sq[j];if(x<X+W&&X<x+w&&y<Y+H&&Y<y+h)throw Error("overlap");}
   }
   if(area!==9n*L*L)throw Error("cover");
   failures.push(rep);
 }
 if(failures.join()!=="0,1,1,1,1,1,1,0")throw Error("logic");
 return [String(L),String(3n*L),failures];
}
console.log(verify(R,pairs));
```

The useful parallel with [named prime-wheel insertion constraints](https://github.com/eliottcassidy2000/math/blob/8da5db00461cb8e659e90172ec4717a3acf9ffdb/research/gilbreath-prime-insertion-complex-universality-and-next-prime-gap.md) is that equal aggregate counts do not define the relation; the shared labels must be assigned to specific endpoints. Programmable label routing across arbitrary boxes and exclusion of unlisted layouts both remain open.
