# A geometric three-color constraint in an integer Mondrian square

The [two-site exclusion and three-site binary copier](https://github.com/eliottcassidy2000/math/blob/bf32782d5465536e1c8311981d1add76f6c38c44/research/mondrian-three-site-geometric-equality-fanout.md) realize binary collisions with matched shapes. The earlier [three-choice box](https://github.com/eliottcassidy2000/math/blob/23e3019d5a723c3e7be3e06b36b55d5656b850bb/research/mondrian-three-choice-86-tile-signature-box-and-square.md) has private fillers but no shared colors. Here both hold together: three fixed sites have **three alternatives each** and the *only* shared shapes are the named three colors. Of the 27 assemblies, exactly the six color permutations are perfect. This supplies a literal geometric triangle 3-color relation **in the supplied menus**, not a reduction from arbitrary graph coloring or a forced menu theorem.

## The three named colors

Partition a rational 3×3 square into three stacked boxes of size 3×1. Each alternative uses 180 rectangles of common area 1/60. A color is an integer k in {86,87,89}. At the chosen site, first cut off a left column of width k/60. Put a marked tile of height 1/k at its bottom. This exposes the unordered shape {k/60,1/k}, identical for that color at every site. The upper left box must take k−1 tiles; the right box 180−k. Thus the color can be programmed by an exact count, leaving the outer box intact.

The two boxes are filled using the [one-strip square ladder for all counts ≥42](https://github.com/eliottcassidy2000/math/blob/e042c1827806382d2351197bd6b5375f1754418f/research/mondrian-integer-perfect-square-for-every-tile-count-at-least-42.md). A filler instruction L,m,r means directly stretch the m-square prototype, transposing it first if r=1. An instruction D,a,r,t cuts a box of m tiles in the proportions a:(m−a) in direction D (H stacks; V places side by side), then uses the a- and (m−a)-square prototypes with transpose bits r,t. All instructions use at least 42 tiles per prototype. The exact records below give the two filler instructions [left,right] at each of the three sites, in order. This makes the same color a shared exposed shape **without** reusing the tiling of either filler.

~~~json
[
  {
    "k": 86,
    "w": [
      [
        [
          "H",
          42,
          0,
          1
        ],
        [
          "H",
          42,
          0,
          0
        ]
      ],
      [
        [
          "V",
          42,
          0,
          0
        ],
        [
          "H",
          42,
          1,
          1
        ]
      ],
      [
        [
          "L",
          85,
          1
        ],
        [
          "V",
          43,
          0,
          0
        ]
      ]
    ]
  },
  {
    "k": 87,
    "w": [
      [
        [
          "H",
          42,
          0,
          1
        ],
        [
          "H",
          42,
          0,
          0
        ]
      ],
      [
        [
          "V",
          42,
          0,
          0
        ],
        [
          "H",
          42,
          1,
          1
        ]
      ],
      [
        [
          "V",
          42,
          1,
          1
        ],
        [
          "H",
          44,
          1,
          1
        ]
      ]
    ]
  },
  {
    "k": 89,
    "w": [
      [
        [
          "H",
          42,
          0,
          1
        ],
        [
          "H",
          42,
          0,
          0
        ]
      ],
      [
        [
          "V",
          42,
          0,
          0
        ],
        [
          "H",
          42,
          1,
          1
        ]
      ],
      [
        [
          "V",
          42,
          1,
          1
        ],
        [
          "H",
          44,
          1,
          1
        ]
      ]
    ]
  }
]
~~~

## Exact collision census

Across the nine alternatives there are 1620 tile occurrences and 1614 unordered shapes. Each of the three repeated shapes appears exactly three times: once in each site, only in the alternative with its own color. This leaves all 1611 filler shapes private. Consequently an assembly of three alternatives has 540 distinct shapes if and only if its colors are all different. The exact verifier below checks all 27 assignments and obtains precisely 012,021,102,120,201,210. There is no arithmetic congruence test left implicit here: swapping the sides is identified when hashing each shape.

A simultaneous integer grid is obtained by multiplying all lengths by the lcm of the 1620 pairs of side denominators. Once the tile widths and heights are integral, the seam coordinates are integral too: at a horizontal slice avoiding junctions every x edge is a partial sum of tile widths; use a vertical slice for y. The exact common multiplier is **4328999246722596162352415500989954708580107975528504360960000**, so the enclosing integer square has triple that side. No minimality is asserted.

This is a composition of two named ideas: the strip ladders give flexible private filling counts, and the mapped collision signatures carry combinatorial constraints, as in the [prime-wheel insertion hypergraph](https://github.com/eliottcassidy2000/math/blob/8da5db00461cb8e659e90172ec4717a3acf9ffdb/research/gilbreath-prime-insertion-complex-universality-and-next-prime-gap.md). If the same three markers were reused across arbitrary sites, they would force an all-different constraint globally, not one constraint per graph edge. Edge-specific color markers and exclusion of unlisted tilings are separate requirements that this construction does not meet. In particular it does not prove P=NP.

## Replay

Supply R as the numeric 42 quadruples x0,y0,x1,y1 from the [pinned Lean prototype](https://github.com/skyho0526/perfect-mondrian-partition/blob/17e4caa35884f07043b6e4f767c47334f754e091/PerfectMondrian/Final.lean). It verifies the prototype by positive areas and disjoint interiors in its square, and computes the later shape lists from the specified geometric ladder and cuts.

~~~js
function verify(R){
const spec=[{"k":86,"w":[[["H",42,0,1],["H",42,0,0]],[["V",42,0,0],["H",42,1,1]],[["L",85,1],["V",43,0,0]]]},{"k":87,"w":[[["H",42,0,1],["H",42,0,0]],[["V",42,0,0],["H",42,1,1]],[["V",42,1,1],["H",44,1,1]]]},{"k":89,"w":[[["H",42,0,1],["H",42,0,0]],[["V",42,0,0],["H",42,1,1]],[["V",42,1,1],["H",44,1,1]]]}];
const gcd=(a,b)=>b?gcd(b,a%b):a, f=(a,b)=>{let g=gcd(a,b);return[a/g,b/g]},s=([a,b],c,d)=>f(a*c,b*d), lcm=(a,b)=>a/gcd(a,b)*b;
const N=1366041600n,n=180;
if(R.length!==42)throw Error("seed");
for(let i=0;i<R.length;i++){const [x,y,a,b]=R[i];
if(!(0<=x&&x<a&&a<=Number(N)&&0<=y&&y<b&&b<=Number(N))||42n*BigInt(a-x)*BigInt(b-y)!==N*N)throw Error("seed area");
for(let j=0;j<i;j++){const [u,v,c,d]=R[j];if(!(a<=u||c<=x||b<=v||d<=y))throw Error("seed overlap");}}
const P={42:R.map(([x,y,a,b])=>[f(BigInt(a-x),N),f(BigInt(b-y),N)])};
for(let m=43;m<=94;m++)P[m]=[[[1n,1n],f(1n,BigInt(m))],...P[m-1].map(([w,h])=>[h,s(w,BigInt(m-1),BigInt(m))])];
const fs=(w,h)=>[w.join("/"),h.join("/")].sort().join(":");
function leaf(m,W,H,r){return P[m].map(([w,h])=>{if(r)[w,h]=[h,w];return [s(W,...w),s(H,...h)];});}
function fill(m,W,H,[d,a,r,t]){
 if(d==="L"){if(m!==a)throw Error("leaf");return leaf(m,W,H,r);}
 return [[a,r],[m-a,t]].flatMap(([b,flip])=>leaf(b,d==="V"?s(W,BigInt(b),BigInt(m)):W,d==="H"?s(H,BigInt(b),BigInt(m)):H,flip));
}
const bank=new Map(),square=Array.from({length:3},()=>[]);let L=1n;
for(let c=0;c<3;c++){const {k,w}=spec[c],W=f(3n*BigInt(k),BigInt(n)),H=f(1n,BigInt(k)),e=fs(W,H);
 for(let i=0;i<3;i++){const [a,b]=w[i];
 const B=[[W,H],...fill(k-1,W,f(BigInt(k-1),BigInt(k)),a),...fill(n-k,f(3n*BigInt(n-k),BigInt(n)),[1n,1n],b)];
 if(B.length!==180)throw Error("count");const sig=new Set();
 for(const [w,h] of B){if(w[0]*h[0]*60n!==w[1]*h[1])throw Error("area");
  L=lcm(lcm(L,w[1]),h[1]);const t=fs(w,h); if(sig.has(t))throw Error("tile collision");sig.add(t);
  if(!bank.has(t))bank.set(t,[]);bank.get(t).push([i,c,t===e]);
 }square[i][c]=sig;
 }}
if(bank.size!==1614)throw Error(bank.size);
const dup=[...bank].filter(([t,B])=>B.length>1);
if(dup.length!==3||dup.some(([t,B])=>B.length!==3||new Set(B.map(x=>x[0])).size!==3||new Set(B.map(x=>x[1])).size!==1||B.some(x=>!x[2])))throw Error("marker");
const pass=[];
for(let a=0;a<3;a++)for(let b=0;b<3;b++)for(let c=0;c<3;c++){
 const Y=new Set([...square[0][a],...square[1][b],...square[2][c]]);
 if(Y.size===540)pass.push(""+a+b+c);
}
if(pass.join()!=="012,021,102,120,201,210")throw Error("assembly");
return {L:String(L),side:String(3n*L),pass,markers:dup.map(([x])=>x)};
}
console.log(verify(R));
~~~
