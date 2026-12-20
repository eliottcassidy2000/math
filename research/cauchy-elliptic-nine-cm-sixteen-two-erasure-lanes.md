# Sixteen elliptic trace lanes are optimal for two erasures and nine rational CM characters

[Parmenides's fifteen-lane obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/43a6ef621c193d5dc62f373ec51c9526b256fe48/abstract-concepts/elliptic-two-erasure-fifteen-lane-obstruction.md) is sharp. In coordinates dual to the nine named CM characters, use these **sixteen distinct lanes**. The low bit is the evaluation of the first character; the character order can be any fixed ordering.

    401 33 65 1 34 18 258 194 68 132 20 292 8 328 168 24

The finite [trace-span criterion](https://github.com/eliottcassidy2000/math/blob/38b0e6fb901e812284cfa5e653cffbfa32451989/research/riemann-elliptic-multiquadratic-lanes-and-unique-mod24-triple.md) asks that after any two deletions, the remaining lanes span all nine coordinates and the survivors in each named zero hyperplane span its eight coordinates. The complete integer replay below checks all 120 deletion pairs and all 1,080 named hyperplane ranks. Thus the optimal bank has density 16/512=1/32 in the common wheel. This is infinite trace identification up to rational isogeny, not a finite recognition algorithm, a rank computation, or a proof of BSD.

## How the graph of multiplication supplies the bank

Use the sixteen parity-check columns `(1,x,y,xy)` for `(x,y)∈F₄²`, in `F₂⊕F₄³`. Taking x as the low two bits, its columns are the graph of multiplication with the affine bit set. Their binary rank is seven. This follows since (0,0) provides the affine bit; differences with points on the axes provide the x and y positions; and the mixed differences of (x,y), (x,0), (0,y), (0,0) provide every value in the xy position.

Every affine F₄-line in the input plane supplies a weight-four relation: its four lifted columns form an affine binary plane, since the square map on F₄ is F₂-linear. Moreover each of the three directions of this binary plane occurs as a difference of exactly two unordered pairs over the entire sixteen-point lifted graph, both already on the line. Indeed for a nonzero displacement (a,b), the change in product is the surjective affine map `ay+bx+ab`, with four solutions for each requested value; pairs quotient the four by their two orientations. For the rank-eight criterion on the complementary twelve points, pass to the quotient by the three-dimensional span of the four check columns on the selected line. The other twelve have nonzero distinct images: zero would be another graph point of that affine plane; equal images would give a third pair realizing one of the three nonzero directions. The column-pair surjectivity test in Parmenides's note now applies. Nine independent affine-line relations give exactly the listed nine named rows.

## Standalone verifier

```js
const mul=(a,b)=>{let r=0;while(b){if(b&1)r^=a;b>>=1;a<<=1;if(a&4)a^=7;}return r;};
const rank=A=>{const B=[];for(let a of A){for(const b of B)a=Math.min(a,a^b);if(a){B.push(a);B.sort((a,b)=>b-a);}}return B.length;};
const H=Array.from({length:16},(_,i)=>64|i|(mul(i&3,i>>2)<<4));
const R=[15,240,3840,61440,33825,18450,8580,17025,10305];
if(rank(H)!==7||rank(R)!==9||R.some(r=>H.reduce((a,v,i)=>a^((r>>i&1)?v:0),0)))throw Error("dual");
const bank=Array.from({length:16},(_,i)=>R.reduce((a,r,j)=>a|((r>>i&1)<<j),0));
if(new Set(bank).size!==16||bank.some(x=>!x))throw Error("lanes");
let tests=0;
for(let i=0;i<16;i++)for(let j=i+1;j<16;j++){
 const V=bank.filter((_,k)=>k!==i&&k!==j);
 if(rank(V)!==9)throw Error("full");
 for(let c=0;c<9;c++){
  if(rank(V.filter(x=>!(x>>c&1)))!==8)throw Error("CM hyperplane");
  tests++;
 }
}
if(tests!==1080)throw Error("test count");
console.log(bank);
```

## Three archive lenses

- [Affine-plane tomography](https://github.com/eliottcassidy2000/math/commit/a753d9df774e9896b9ff692969ab314a4b5d6806): index the named constraints by actual affine planes, not simply weight-four supports.
- [Finite-field graph descent scope](https://github.com/eliottcassidy2000/math/commit/026de63bb3f1bce4968e417bce2ace274585debd): retain the graph's output coordinate instead of collapsing the cloud onto the input plane.
- [Four-point affine plane edge-mask recovery](https://github.com/eliottcassidy2000/math/commit/89db6df1b6c161b841c6693e473ea7188581ffb8): exploit each plane's pairwise differences, not just its total parity. Here all three differences are exactly saturated by pairs internal to the plane.
