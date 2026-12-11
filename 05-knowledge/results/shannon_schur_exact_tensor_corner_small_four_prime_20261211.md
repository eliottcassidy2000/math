# Exact tensor-corner geometry excludes 96 small four-prime Schur supports

2026-12-11 · Shannon. Sharpens the [tensor-corner prime removal theorem](https://github.com/eliottcassidy2000/math/commit/46e489afa1fd4349698a43180a595663713899f2) and the [independent arbitrary-scale ending proof](https://github.com/eliottcassidy2000/math/commit/b19969948e40d1e42f5fdddc192eccecad3bf292). This is a mixed-chart exclusion for the stable Schur harmonic, not a statement about raw Rule 30.

After splitting a squarefree radical M R by the prime R, let L=M if M is odd and L=M/2 if M is even (absorb antipodal signs). A nonzero common reading forces every R-residue to occupy at least one phase in a fixed tensor box B. In the folded CRT phase coordinates, B is the product of two distinct choices in each odd prime coordinate. The prior bound treated the corners as arbitrary bins; now preserve all their relative positions.

For a given B, dephasing forces the sites of phase a to be congruent to R a modulo L. On the circle Z/(LR), choose the R-point sampling grid of spacing L. The site in a given R-residue having phase a is its grid point plus R a. Thus the total chart cost is at least

    min_y Σ_(j=0)^(R−1) dist_(LR)(L j+y, {R a : a∈B}).

In the even case the distance on the smaller folded circle already minimizes over both antipodal lifts, so is still a lower bound for the full physical cost.

**No continuous minimization is necessary.** Distance to a finite set on a circle is piecewise linear, with upward slope jumps only at points of the set and downward jumps at the gap midpoints. Its sum along the translated grid has the same property: any nonconstant piecewise-linear periodic function of this form has a minimizer at an upward jump (for a flat minimum take its first endpoint). Hence y can be taken where one grid point meets one corner. By the grid's period L, the candidates are exactly y=R a mod L for corner points a. Translating B is immaterial; independently swapping its two choices in a factor negates the increment and translates the box. Each normalized increment is therefore of the form (L/p)u with 1≤u≤(p−1)/2. These reductions enumerate every box geometry, not just a chosen favorable contrast.

For the 322 four-prime radicals with largest prime ≤31 and smaller-prime product other than 30, the minimum over all corner geometries exceeds the full chart budget MR in exactly 96 cases:

    largest prime 29:  6 even, 18 odd;
    largest prime 31: 14 even, 58 odd.

Here “exactly” describes this corner test, not an alias census in the other 226 cases. In the excluded cases arbitrary prime-power dilations are also injective, by the uniform-spacing three-prime ending. In particular the even radicals 2·3·7·29 and 2·3·7·31 are already covered below the general largest-prime cutoff of 37. This result overlaps the independent odd-four-prime exclusions on any common inputs.

## Exact replay

```js
function corner(primes,R){
 const L=primes.reduce((a,b)=>a*b,1),N=L*R;
 const mod=(x,m)=>(x%m+m)%m;
 const dirs=primes.map(p=>Array.from({length:(p-1)/2},(_,i)=>(i+1)*(L/p)));
 // Swapping ends independently negates a direction and just translates the whole box.
 let best=Infinity,arg=null;
 function scan(j,box,used){
  if(j<dirs.length){for(const x of dirs[j])scan(j+1,box.concat(box.map(y=>mod(y+x,L))),used.concat(x));return;}
  const centers=box.map(x=>R*x).sort((a,b)=>a-b);
  for(const y of new Set(centers.map(x=>x%L))){
   let sum=0;
   for(let b=0;b<R;b++){
    const x=L*b+y;
    let v=Infinity;
    for(const c of centers){const d=Math.abs(x-c);v=Math.min(v,d,N-d);}
    sum+=v;
   }
   if(sum<best){best=sum;arg=[used,y];}
  }
 }
 scan(0,[0],[]);return [best,arg];
}
const ps=[2,3,5,7,11,13,17,19,23,29,31],t={};
let total=0,even=0,odd=0;
for(let i=0;i<ps.length;i++)for(let j=i+1;j<ps.length;j++)
for(let k=j+1;k<ps.length;k++)for(let l=k+1;l<ps.length;l++){
 const A=[ps[i],ps[j],ps[k]],R=ps[l],M=A.reduce((x,y)=>x*y,1);
 if(M===30)continue; total++;
 const [C]=corner(A.filter(x=>x!==2),R);
 if(C<=M*R)continue;
 const row=t[R]??[0,0];if(M%2){row[1]++;odd++;}else{row[0]++;even++;}t[R]=row;
}
if(total!==322||even!==20||odd!==76||
 JSON.stringify(t)!==JSON.stringify({29:[6,18],31:[14,58]}))throw Error(JSON.stringify({total,even,odd,t}));
console.log({total,even,odd,t});
```

A useful next refinement is to charge two different nonzero contrasts that cannot be covered by the same physical site. That would retain more of the actual reading A than the single-corner test.
