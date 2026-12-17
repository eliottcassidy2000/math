# The signed 5+1 theta: exact height at the second thirteen-adic digit

The [first-digit sign-preserving table](https://github.com/eliottcassidy2000/math/blob/dc85d8019a7934543d52611bb7179e678c1033d1/research/cyclic-thirteen-theta-zero-reversal-affine-height.md) and the [eventual affine height law](https://github.com/eliottcassidy2000/math/blob/5f1a50beae2bd05dfc0ca1f56168f54db3edec62/research/cyclic-thirteen-theta-exact-eventual-affine-height-law.md) leave the higher thirteen-adic digits as a phase-indexed computation. For precision 13², preserve all arrows and exact scores on the same named 5+1 support. In ternary depth a≥8 the optimum height is
```
H(a) = (u_(a mod 156) · 3^a + v_(a mod 156))/40.
```
The minimum leading numerator is 60 (phase 1 alone). The maximum is 19130 (phases 27 and 105), with intercept numerator −110 in both phases. There are 107 distinct leading numerators and the only intercept numerators are −140, −110, −65, −56. This is a named-support optimum, not an all-support bound.

## The finite cut calculation without height search

Retain the rational signed-flow numerator n over denominator 40 from the first-digit table. Use W=3^a and M=40·13^b for thirteen-adic depth b. Then corrections x satisfy 40x=n+Wy, with y an integer circulation and each edge through its fixed residue r_e=−W^(-1)n_e mod M. The period of W modulo M is 12·13^(b−1): modulo 40 it is 4, and 3³−1=26 has 13-adic valuation one, so the order modulo 13^b is 3·13^(b−1). At large W the constraint x≥0 is simply y≥0 with y=0 allowed only if n_e≥0. Let L_e be the first allowed y in its residue.

Write a proposed leading numerator h=Mk+z, with z a residue occurring on an edge. The allowable cap is U_e=Mk+r_e−M·[r_e>z]. Thus for each z the least possible k is the maximum of zero, all edge lower-cap thresholds, and the cut quotients
```
ceil((sum_in L_e − sum_out r_e + M·#{outgoing e:r_e>z}) /
       (M·#outgoing edges)).
```
Cuts with no outgoing edges require zero incoming lower mass. The exact circulation cut rule applies after removing residues and dividing by M, because the vertex imbalance of the residue vector is divisible by M. Minimize h over z. Then take the least intercept v among 40+n_e values for which the caps remain feasible after forbidding y=h on edges of larger 40+n_e. This works because a≥8 makes the main W-scale term strictly dominate all intercept differences. The method checks the local phase and named cut jointly; no assumption that independent edge representatives glue survives.

## Replay

```js
const E=[[4,0,-60],[0,8,-135],[0,9,-30],[10,0,-105],[1,4,-24],[6,1,-24],[8,2,-180],[2,10,-60],[2,11,-120],[6,4,-72],[4,12,-36],[12,6,-96],[12,8,-45],[11,9,-120],[9,12,-150],[12,10,-45]];
const vs=[...new Set(E.flatMap(x=>x.slice(0,2)))], V=new Map(vs.map((x,i)=>[x,i]));
const cuts=[];
for(let z=1;z<(1<<V.size)-1;z++){
 const I=[],O=[];
 E.forEach(([i,j],e)=>{let x=z>>V.get(i)&1,y=z>>V.get(j)&1;
  if(x&&!y)O.push(e); if(y&&!x)I.push(e);});
 cuts.push([I,O]);
}
const mod=(x,m)=>(x%m+m)%m;
function solve(b){
 const M=40*13**b,P=12*13**(b-1); let u=1;const ans=[];
 for(let a=0;a<P;a++){
  const r=E.map(x=>mod(-x[2]*u,M)), L=r.map((v,e)=>v+M*(v===0&&E[e][2]<0));
  const D=cuts.map(([I,O])=>I.reduce((s,e)=>s+L[e],0)-O.reduce((s,e)=>s+r[e],0));
  let h=Infinity;
  for(const z of new Set(r)){
   let k=0;
   for(let e=0;e<E.length;e++)k=Math.max(k,Math.ceil((L[e]-r[e])/M)+(r[e]>z));
   for(let i=0;i<cuts.length;i++){
    const O=cuts[i][1]; if(!O.length){if(D[i]>0)k=Infinity;continue;}
    k=Math.max(k,Math.ceil((D[i]+M*O.filter(e=>r[e]>z).length)/(M*O.length)));
   }
   h=Math.min(h,M*k+z);
  }
  const U=r.map(v=>v+M*Math.floor((h-v)/M));
  const v=[...new Set(E.map(e=>40+e[2]))].sort((x,y)=>x-y).find(v=>{
   const T=U.map((x,e)=>x-(x===h&&40+E[e][2]>v?M:0));
   return L.every((x,e)=>x<=T[e])&&cuts.every(([I,O])=>I.reduce((s,e)=>s+L[e],0)<=O.reduce((s,e)=>s+T[e],0));
  });
  if(v===undefined)throw Error("no intercept");
  ans.push([h,v]);u=mod(u*((2*M+1)/3),M);
 }
 return ans;
}
if(solve(1).map(x=>x[0]).join()!=="180,60,710,410,830,912,824,448,710,512,830,540")throw Error("first-digit mismatch");
const B=solve(2);
if(B.map(x=>x[0]).join()!=="180,60,9030,9770,12270,10850,8624,11888,12976,8832,16430,14490,9465,15130,16310,14450,7070,11370,10550,7208,6430,13410,11230,15010,10060,9930,16830,19130,15390,9675,15230,14090,8340,11330,7104,15530,14190,9395,10590,8555,10190,7672,9020,15650,8296,9250,10460,16050,11536,8900,11110,8500,11750,6170,11070,10450,10940,13930,15910,10420,10030,14610,11630,12890,7860,11312,15750,8768,5176,7460,10710,10330,14710,9940,12150,6648,8976,9752,5504,4088,9030,9770,12270,10850,9976,10970,12670,8730,16430,14490,9465,15130,16310,14450,10744,11370,10550,9912,10064,13410,13136,15010,11224,9930,16830,19130,15390,9675,15230,14090,8504,11330,6030,15530,14190,10328,10590,8555,10190,11728,9020,15650,7470,9250,10536,16050,6420,8900,11110,10392,11750,10168,11070,10450,12144,13930,15910,10420,10030,14610,11630,12890,12304,9380,15750,11472,10584,10288,10710,10330,14710,9940,12150,4860,1620,540")throw Error("second-digit table mismatch");
if(B[27].join()!=="19130,-110"||B[105].join()!=="19130,-110"||B[1].join()!=="60,-140")throw Error("extrema");
```

The calculation extends the [first-digit cut result](https://github.com/eliottcassidy2000/math/blob/dc85d8019a7934543d52611bb7179e678c1033d1/research/cyclic-thirteen-theta-zero-reversal-affine-height.md) and isolates a common-time issue also seen in [the quartic prime wheel](https://github.com/eliottcassidy2000/math/blob/c9e8eef19c0b69e294add998edb8cd97017ea031/research/gilbreath-quartic-intercept-fixed-fault-budget.md): knowing each local residue is possible does not pay all cut requirements on the same flow. No claim follows about actual prime occurrences.
