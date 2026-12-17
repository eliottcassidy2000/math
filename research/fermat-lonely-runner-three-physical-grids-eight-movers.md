# Three physical dyadic grids for eight unanchored runners

Take sixteen total runners, with one stationary and fifteen moving with integer relative speeds. Separate the anchors divisible by 16, and assume none is divisible by 256. The critical distance is 1/16. In the [actual-time dyadic guard-drop model](https://github.com/eliottcassidy2000/math/blob/8c9ec13e210c02907e91684affc4d897dd8b6f41/research/lonely-runner-dyadic-actual-phase-two-guard-simultaneous-drop.md), make the anchor phase vary over all odd numerators, rather than requiring that any particular guard drop.

**Main clearance.** At most seven nonanchor speeds always give a witness on denominator 256. With eight nonanchors there are exactly 91 exceptional sign-reduced speed sets modulo 256 (13 orbits under common odd dilation). Every one clears on denominator 128 when no anchor has valuation seven. If a valuation-seven anchor is present and at least one of the eight movers has valuation zero or one, the denominator 512 always supplies a witness when 256 does not. Thus no mix containing both odd and even nonanchors can fail the 256 grid at the exact eight-mover budget.

## Exact covers, not a free-phase relaxation

For Q a power of two let G_Q be the odd residues modulo Q, identified under sign; let B_Q(v,r)=1 when 16 min(vr mod Q, -vr mod Q)<Q. For Q=256, a mover v=2^j u, j=0,1,2,3, has exactly eight bad sites in G_Q. Multiplication by u permutes the odd residues modulo Q/2^j, and the bad interval contains exactly (16/2^j)/2 positive odd representatives; each pulls back with multiplicity 2^j. Consequently eight movers block all 64 sites iff they form an exact cover, and seven cannot. Repeated sign-reduced speeds cannot appear in an exact cover. Enumerating by the least-flexible remaining site gives the following full table. Counts distinguish speed sets, not choices of representatives or order:

| Numbers at valuations 0,1,2,3 | Cover sets at 256 | Min safe sites for movers at 128 (mod sign) | Min distinct safe classes mod 32 at 512 (mod sign) |
|---|---:|---:|---:|
| 8,0,0,0 | 8 | 16 | 8 |
| 0,8,0,0 | 4 | 16 | 7 |
| 0,4,2,2 | 8 | 20 | 8 |
| 0,4,0,4 | 8 | 24 | 7 |
| 0,2,4,2 | 16 | 14 | 7 |
| 0,0,8,0 | 2 | 16 | 4 |
| 0,0,6,2 | 16 | 20 | 4 |
| 0,0,4,4 | 20 | 24 | 3 |
| 0,0,2,6 | 8 | 28 | 3 |
| 0,0,0,8 | 1 | 32 | 1 |

The 512 column includes every independent binary lift of each signed speed representative. A valuation-four anchor blocks exactly one sign class mod 32 on denominator 512; higher allowed valuation anchors never block there. If a valuation-seven anchor blocks denominator 128, at most six anchors can have valuation four. Thus seven distinct surviving classes suffice. More generally, the last column gives a sufficient strict lower bound comparison with the number of valuation-four anchors for each profile. On denominator 128 the first column of safe counts applies when all anchors have valuations 4–6.

## Arithmetic tensor and the fixed-point distinction

The incidence tensor is T_(Q,r,v)=B_Q(v,r); at Q=256 exact failure with eight movers is the *integer* contraction T m = 1, where m is the speed multiplicity vector. The two children of a marked speed at 512 share the same reduction v mod 256. An independent-phase marginal loses that diagonal identification: evaluate the tensor on one coherent lift and only then project its surviving times modulo 32. This is the arithmetic gluing step.

There is a literal recursive fixed-point operator on residual time sets: F(f)(empty)=1 and F(f)(S)=sum f(S minus B(v)) over masks B(v) contained in S and incident to a chosen site of S. It has a unique fixed point on this finite state space because every call deletes eight sites. In the spirit of Kleene's recursion theorem, one can represent the solver with its own program index. That supplies self-reference, **not** termination or descent across denominators; the eight-site rank supplies termination here. The latter distinction matters: the same speed tuple can block all three grids when the anchor conditions in the clearance fail.

For instance movers 8, 104, 88, 56, 280, 72, 40, 120 and anchors 128, 80, 32, 64, 96, 160, 192 block all three of these grids. The 128 anchor kills denominator 128, the movers tile denominator 256, and the only mover-safe sign class at 512 is ±13 mod 32, killed by the anchor 80. This is an obstruction to this grid family, not a counterexample to the conjecture.

## Reproduction (plain JavaScript, exact integer and BigInt)

```js
const grid=Q=>Array.from({length:Q/4},(_,i)=>2*i+1);
const safe=(v,r,Q)=>{const x=v*r%Q;return 16*Math.min(x,Q-x)>=Q;};
const G=grid(256), by=G.map(()=>[]), W=[];
const full=(1n<<64n)-1n;
for(let v=1;v<128;v++)if(v%16){
  let mask=0n;
  G.forEach((r,i)=>{if(!safe(v,r,256))mask|=1n<<BigInt(i);});
  G.forEach((_,i)=>{if(mask>>BigInt(i)&1n)by[i].push([v,mask]);});
}
function walk(S,V){
  if(!S){W.push(V);return;}
  let pick=null;
  for(let i=0;i<64;i++)if(S>>BigInt(i)&1n){
    const C=by[i].filter(([,m])=>(m&S)===m);
    if(!C.length)return;
    if(!pick||pick.length>C.length)pick=C;
  }
  for(const [v,m] of pick)walk(S^m,[...V,v]);
}
walk(full,[]);
const key=V=>V.slice().sort((a,b)=>a-b).join(',');
const canonical=v=>Math.min(v%256,256-v%256);
const reps=new Set(W.map(V=>G.map(r=>key(V.map(v=>canonical(v*r)))).sort()[0]));
const stats={};
for(const V of W){
  const k=[1,2,4,8].map(z=>V.filter(v=>(v&-v)===z).length).join(',');
  const x=stats[k]??(stats[k]=[0,32,8]); x[0]++;
  x[1]=Math.min(x[1],grid(128).filter(r=>V.every(v=>safe(v,r,128))).length);
  for(let a=0;a<256;a++){
    const U=V.map((v,i)=>v+256*(a>>i&1));
    const C=new Set(grid(512).filter(r=>U.every(v=>safe(v,r,512)))
                .map(r=>Math.min(r%32,32-r%32)));
    x[2]=Math.min(x[2],C.size);
  }
}
if(W.length!==91||reps.size!==13)throw Error('cover census');
console.log(stats);
const failure=[8,104,88,56,280,72,40,120,128,80,32,64,96,160,192];
if([128,256,512].some(Q=>grid(Q).some(r=>failure.every(v=>safe(v,r,Q)))))throw Error('example');
```

Archive transfers: the [Golay centroid chart](https://github.com/eliottcassidy2000/math/commit/c275ecc75826257b8c213ef6e4a1d746eff3e265) separates raw classes from stabilizer orbits; the [Gilbreath 30-board ladder](https://github.com/eliottcassidy2000/math/commit/6c9df49fa7f8f2220c27ec1d2f3bb10871cd03f9) shows that lifting a lower-wheel configuration can close residual moves; the [cyclic Smith tensor](https://github.com/eliottcassidy2000/absolute-shtuka/commit/70faa9aadfd917ee8f14d285f96653e44c2820fd) warns that independent local sorting need not preserve a marked joint ledger. For the conjecture and the stationary-runner formulation see [Giri–Kravitz](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/A51A991DE89B8C9C2E2FF13FBD4501DA/S2050509425101497a.pdf/structure_of_lonely_runner_spectra.pdf).
