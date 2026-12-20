# Exact second tier for the eleven-name two-read panel

Starting from [Littlewood's exact all-p census](https://github.com/eliottcassidy2000/math/blob/a03ef0473f6bb32b1fc4adf764a943ba592cca79/research/gilbreath-two-name-exact-three-through-eleven.md), remove both known connected optimal shapes (including the one which only ties on part of the interval). Every remaining panel has scaled norm at least
```
F(p)+min(1+2p,2),    F(p)=106-20p+p²,    0<p<1.
```
This is attained by a unique rooted shape on either side of p=1/2, with both tied at p=1/2. Both are disconnected. The root lies on one bare corner of the first triangle:
- Below 1/2, attach 3 and 2 leaves to the other corners of that triangle. Its disjoint companion is a bare triangle.
- Above 1/2, attach 2 and 2 leaves to the other corners; its disjoint companion is a triangle with one leaf.

If instead “runner-up” means the *least strictly larger* norm, include Hadamard's [bridge penalty](https://github.com/eliottcassidy2000/math/blob/3020f5e81c492424c7a58fb33e76aee261ae3b84/research/hadamard-gilbreath-small-two-name-optima-all-probabilities.md). At p<=5-sqrt(19) the two connected shapes tie, and the first positive gap is the displayed min. For 5-sqrt(19)<p<5-sqrt(17), the connected losing shape is runner-up with gap -6+10p-p². At p=5-sqrt(17) it ties the second disconnected shape; above that the disconnected shape alone is runner-up.

## Exact replay

Use the pinned census's JS through its function run(n) (stop at the line declaring Q), then append the code below. Each certified signed quadratic is a lower bound for one inverse row. Testing the two rational endpoints and a possible interior minimum is exact; there is no sampling of p. The same test checks all rows for each claimed witness, and explicit endpoint checks establish the only interior junction ties. The census covers 13,525 rooted representations, including symmetric duplicates. At 11 names the two excluded shapes have one representation each in that census.

```js
const shape=g=>g.S.map(t=>t.join("|")).join(";")+":"+g.r;
const skip=new Set(["((()()()))|(()())|(()()):0","((()()()()))|(()())|(()):0"]);
const A="(()()())|(()())|();()|()|():2", B="(()())|(()())|();(())|()|():2";
const poly=(a,p)=>a[0]+p*(a[1]+p*a[2]);
function nonneg([a,b,c],lo,hi,strict=false){
 if(poly([a,b,c],lo)<0||poly([a,b,c],hi)<0)return false;
 if(c>0&&b+2*c*lo<0&&b+2*c*hi>0)return strict?4*a*c>b*b:4*a*c>=b*b;
 return !strict||Boolean(a||b||c);
}
const {banks}=run(11);
if(banks.length!==13525||banks.filter(g=>skip.has(shape(g))).length!==2)throw Error("census");
for(const [lo,hi,P,winner] of [[0,.5,[107,-18,1],A],[.5,1,[108,-20,1],B]]){
 const tied=[], half=[];
 for(const g of banks){
  const key=shape(g);if(skip.has(key))continue;
  let ok=0;
  for(const row of g.P){
   const m=row.length-3;
   for(let mask=0;mask<2**m;mask++){
    const v=row.slice(0,3).map((x,i)=>x-P[i]);
    for(let j=0;j<m;j++)for(let i=0;i<3;i++)v[i]+=(mask>>j&1?1:-1)*row[3+j][i];
    if(nonneg(v,lo,hi,true))ok=2;
    else if(!ok&&nonneg(v,lo,hi))ok=1;
    if(ok===2)break;
   }
   if(ok===2)break;
  }
  if(!ok)throw Error(key);
  if(ok===1){
   if(g.P.some(a=>a.length!==3||!nonneg(P.map((x,i)=>x-a[i]),lo,hi))||
      !g.P.some(a=>String(a)===String(P)))throw Error("attainment");
   tied.push(key);
  }
  const p=.5, value=Math.max(...g.P.map(a=>poly(a,p)+a.slice(3).reduce((t,x)=>t+Math.abs(poly(x,p)),0)));
  if(value===poly(P,p))half.push(key);
 }
 if(String(tied)!==winner||String(half.sort())!==String([A,B].sort()))throw Error("equality");
}
```

## Cross-topic transfer

- [Bott smoothing cuts](https://github.com/eliottcassidy2000/math/blob/6084f3b0f7c77b1e89286fcffa84c32f995aa89d/research/smoothing-cut-continuity-and-bott-adams-smith.md) distinguish a continuous observable from a discrete read decision: the norm curves remain continuous, but the selected rooted shape changes.
- [24-cell and permutohedron](https://github.com/eliottcassidy2000/math/blob/ac7581aa2e02219d8c75495fb3e3f6f91f8c0551/research/twenty-four-cell-no-regular-s4-action-hurwitz-comparison.md) separate matching counts from a compatible action. At the junction the two equal-norm panels are not relabelings: their component sizes are (8,3) and (7,4).
- [Wired moonshine cuts](https://github.com/eliottcassidy2000/math/blob/330c78fad82890eb3f2026e0e567236eaae27b73/research/moonshine-wired-open-leg-cycle-digit-dp-and-hexagon-obstruction.md) isolate force from cycle freedom by keeping the underlying graph. Here holding the two cycle cores fixed shows which component receives the spare leaf.

This is a deterministic panel comparison, not a bound for consecutive prime gaps or a proof of Gilbreath.
