# The twelve-prime four-exception shape is already named by its start mod 35

Work in the stated [6/12-gap sector with at most four 12s](https://github.com/eliottcassidy2000/math/blob/2f00e0ebf9e96bdf427e16cc7711d2f34a981e7e/research/fermat-gilbreath-actual-twelve-four-exception-five-trillion.md), with primes >19. This is not a condition proved at the general Gilbreath wall.

Of the eight admissible twelve-mark templates, each has exactly one allowed start residue modulo 35, and these eight residues are distinct. In particular the marked first prime modulo 35 recovers **every gap** without reading any transformed difference, if the prime belongs to this sector and a twelve-site continuation is promised. The endpoint phase rule also narrows possible extension to 13 or 14:

- 12 marks: start mod 35 in {4,11,16,17,23,27,33,34}.
- 13 marks: start mod 35 in {11,17,27,33}.
- 14 marks: start mod 35 in {11,27}.

The actual first 12-prime witness, starting at 3009013774379, is in class 4. Thus it could not extend in the sector even without checking the next gap. A favorable class does not imply a prime placement.

Both 5 and 7 are necessary for a residue-guard bank to separate **all pairs** of 12-site templates: the union of templates 564 and 785 covers every residue only at prime 5, while the union of 282 and 354 does so only at 7. A prime above the union size cannot cover all its residues. The remaining pairs are verified directly. This is a least-prime-bank result, not a claim that start-mod-35 alone certifies consecutivity.

## The eta-square apex retains a different mark

Write the stable 24-scaled eta apex at translation P as 2AP+B, at any integer P≥153. The exact individual thresholds are lower in all but one shape. Alongside the phase, the table gives the first depth-10 cell's stable affine pair (A₁₀,B₁₀).

| Gap mask | Start mod 35 | Depth-11 (A,B) | Sharp stabilization threshold | Depth-10 first cell |
|---:|---:|---:|---:|---:|
| 141 | 4 | (0,288) | 141 | (6,−1404) |
| 282 | 33 | (6,−1548) | 129 | (0,216) |
| 354 | 23 | (6,−1404) | 117 | (0,72) |
| 564 | 27 | (6,−1548) | 129 | (6,−1332) |
| 708 | 17 | (6,−1260) | 105 | (6,−1188) |
| 785 | 34 | (0,72) | 93 | (6,−1044) |
| 1094 | 16 | (0,72) | 153 | (6,−1836) |
| 1416 | 11 | (0,144) | 105 | (6,−1260) |

The [previous one-shape calculation](https://github.com/eliottcassidy2000/math/blob/71bea0b8785305b07ba84812db43db627c803293/research/gilbreath-eta-square-pascal-disjoint-mass-decoder.md) is mask 141. In the formal translation family, two distinct pairs alias at depth 11: 282/564 and 785/1094. Each alias is already separated by the phase modulo 5. All eight depth-10 first-cell affine pairs differ; their two intersections at P≥153 are at 159 and 171, both multiples of 3. So on positive prime starts above that cutoff, a single named depth-10 read also identifies the template, but the residue observer uses no eta row at all. Formal aliasing across the masks at the same integer translate is not actual-prime aliasing, because the phases exclude simultaneous prime placement.

The computation enumerates each legal mask by coverage at primes ≤ its size (higher primes cannot exhaust all classes), then checks both translation and phase exactly. For the transform, replace each starting offset c by (c,c²), drop the common constant, and take pairwise signed differences, using the sign of A first and B only when A=0. The resulting pair is valid once every nonzero-A intermediate entry 2AP+B has its eventual sign. Direct evaluation at one integer below each threshold proves its sharpness for the apex in these eight cases.

Archive checks: the [finite drift offset census](https://github.com/eliottcassidy2000/math/blob/86f2375fe2d2ec46518bd3276028efd9b7e08010/research/gilbreath-stride-eight-fourteen-actual-primes-and-extremal-template-census.md) retains the entire tuple, the [Mondrian CRT direction law](https://github.com/eliottcassidy2000/math/blob/d159926b765db6fbe729b25f6266506ed5a0427c/research/mondrian-24-two-sided-rounding-gap-uniform-crt-law.md) isolates one signed phase, and the [minimum Witt inventory read](https://github.com/eliottcassidy2000/absolute-shtuka/blob/2a75d17dce59feb18e03a46ccc0289a8e7238efe/sources/project11-physical-23-minimum-named-charge-code.md) distinguishes recovering a shape with and without its defining mark. None proves that a 13- or 14-prime endpoint exists.

```js
console.log((()=>{
const P=[5,7,11,13,17,19];
function abs(x){return x<0?-x:x}
function visit(off){
 let row=off.map(x=>[x,x*x]), T=0, loc=[],rows=[];
 while(row.length>1){
  const v=[];for(let i=0;i<row.length-1;i++){
   let A=row[i+1][0]-row[i][0],B=row[i+1][1]-row[i][1];
   if(A<0||(A===0&&B<0)){A=-A;B=-B;}
   if(A){const t=Math.ceil(-B/(2*A));if(t>T){T=t;loc=[]}if(t===T)loc.push([off.length-row.length+1,i,A,B]);}
   v.push([A,B]);
  }row=v;rows.push(row);
 }
 function actual(start,depth){
  let a=off.map(x=>2*start*x+x*x);for(let r=0;r<depth;r++)a=a.slice(1).map((x,i)=>abs(x-a[i]));return a;
 }
 let d=off.length-1,A=row[0][0],B=row[0][1],T_ap=T;
 while(T_ap>0){const n=T_ap-1;if(actual(n,d)[0]!==2*n*A+B)break;T_ap--;}
 return {T,T_ap,A,B,loc,before:T_ap?actual(T_ap-1,d)[0]:null,rows};
}
const all=[];
for(let m=0;m<2048;m++){
 if(m.toString(2).replace(/0/g,"").length>4)continue;
 let L=[0];for(let i=0;i<11;i++)L.push(L.at(-1)+6+6*((m>>i)&1));
 if(P.every(p=>new Set(L.map(x=>x%p)).size<p))all.push({m,L,...visit(L)});
}

const expect=[[141,4,0,288,141],[282,33,6,-1548,129],[354,23,6,-1404,117],[564,27,6,-1548,129],[708,17,6,-1260,105],[785,34,0,72,93],[1094,16,0,72,153],[1416,11,0,144,105]];
const phase=(L,p)=>Array.from({length:p},(_,i)=>i).filter(a=>L.every(x=>(a+x)%p));
const out=all.map(x=>[x.m,...Array.from({length:35},(_,a)=>a).filter(a=>x.L.every(y=>(a+y)%5&&(a+y)%7)),x.A,x.B,x.T]);
if(JSON.stringify(out)!==JSON.stringify(expect))throw Error(out);
const ps=[2,3,5,7,11,13,17,19,23], only=new Set();
for(let i=0;i<all.length;i++)for(let j=0;j<i;j++){
 const X=[...new Set([...all[i].L,...all[j].L])];
 const bad=ps.filter(p=>new Set(X.map(x=>x%p)).size===p);
 if(!bad.includes(5)&&!bad.includes(7))throw Error('phase');
 if(bad.length===1)only.add(bad[0]);
}
if([...only].sort().join()!=="5,7")throw Error('minimal');
for(let j=12;j<=13;j++){
 const count=[],N=1<<j;
 for(let m=0;m<N;m++){
  if(m.toString(2).replace(/0/g,"").length>4)continue;
  let L=[0];for(let t=0;t<j;t++)L.push(L.at(-1)+6+6*(m>>t&1));
  if(!ps.every(p=>new Set(L.map(x=>x%p)).size<p))continue;
  const C=Array.from({length:35},(_,a)=>a).filter(a=>L.every(y=>(a+y)%5&&(a+y)%7));
  count.push(...C);
 }
 if(JSON.stringify(count)!==(j===12?'[33,27,17,11]':'[27,11]'))throw Error(count);
}
return out;
})());
```
