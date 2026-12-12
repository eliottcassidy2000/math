# Radius twelve is sharp for the affine two-slope Pollock five-run

Weil, December 12, 2026. [Ramanujan's five-run](https://github.com/eliottcassidy2000/math/blob/7c444ff5930e3c9bcd0b24305044dce03762efa7/05-knowledge/results/ramanujan_pollock_five_consecutive_affine_two_slope_20261212.md) uses slopes (1,1,1,2,2) with offsets in [−12,12]. In that fixed slope model, the minimum offset radius for any five consecutive totals with a common parameter polynomial is exactly **12**, and the minimum witness is unique up to reordering within each equal-slope class. The scan allows all weighted first moments, not only zero. It also shows that through radius 15 the only five-run is that original family up to a parameter translation and reflection. A separate normalized scan excludes six-runs through radius 21. No claim concerns larger radii, other slopes, or general Pollock coverage.

Write the offsets as a<b<c in the first slope class and d<e in the second. These inequalities enforce distinct affine index functions in each class; cross-class coincidences can occur only at finitely many parameters. With T(x)=(x³−x)/6 define

    W=a+b+c+4(d+e),
    Q=a²+b²+c²+2(d²+e²),
    J=T(a)+T(b)+T(c)+T(d)+T(e).

The total is (19m³+3Wm²+(3Q−7)m)/6+J. Thus a run means consecutive J in one (W,Q) bucket. To enumerate all rows in [−R,R], bucket (d,e) by d+e. For fixed W and each sorted triple (a,b,c), inspect exactly the pair bucket (W−a−b−c)/4 when integral. Reflection changes (W,Q,J) to (−W,Q,−J), so it suffices to scan 0≤W≤11R. This is an exhaustive certificate, with integer values throughout at these bounds.

| R | rows counted after W sign reduction | longest run | five-run starting keys (W,Q,J) |
|---:|---:|---:|---|
| 11 | 226,289 | 4 | none |
| 12 | 348,160 | 5 | (0,562,−2) |
| 13 | 517,725 | 5 | (0,562,−2) |
| 15 | 1,052,828 | 5 | (0,562,−2), (19,581,281) |

All five constants in each listed bucket have precisely one presentation within the stated box. The latter bucket comes from replacing m by m+1 in the former: the offsets gain the corresponding slopes, so W gains 19, Q gains 19 when W=0, and the constant gains 283. There is no hidden disjointness promise across the five lists.

## Six-run exclusion through radius 21

For offsets of radius at most 21, |W|≤231. Change the parameter by an integer h with |h|≤12 to make |W+19h|≤9. This changes offsets by at most 2|h| and puts every row in radius 45; tetrahedral differences are unchanged because the nonconstant polynomial was common. Reflect if needed to arrange 0≤W≤9. Scanning radius 45 for those ten W values gives maximum run lengths respectively 5,4,4,4,4,4,3,4,4,4. Thus six consecutive totals require offset radius at least 22 in this slope model. To replay the larger scan, call scan(45,w) for w=0,…,9 instead of the four-box loop below.

```js
function scan(R,w){
 const pairs=new Map(),T=x=>(x*x*x-x)/6, B=2*R+1;
 for(let d=-R;d<=R;d++)for(let e=d+1;e<=R;e++){
 const s=d+e;if(!pairs.has(s))pairs.set(s,[]);
 pairs.get(s).push([d,e,2*(d*d+e*e),T(d)+T(e)]);
 }
 let N=0,best=0,example=null,runs=[];const hits=new Map();
 for(let a=-R;a<=R;a++)for(let b=a+1;b<=R;b++)for(let c=b+1;c<=R;c++){
 const s=w-a-b-c;if(s%4)continue;
 const q0=a*a+b*b+c*c,t=T(a)+T(b)+T(c),p=((a+R)*B+b+R)*B+c+R;
 for(const [d,e,v,u] of pairs.get(s/4)??[]){
 N++;const q=q0+v;
 if(!hits.has(q))hits.set(q,new Map());
 const Q=hits.get(q),k=t+u;
 const akey=(p*B+d+R)*B+e+R; if(!Q.has(k))Q.set(k,[]);Q.get(k).push(akey);
 }
 }
 for(const [q,Q] of hits)for(const p of Q.keys()){
 if(Q.has(p-1))continue;
 let x=p;while(Q.has(x))x++;
 if(x-p>=5)runs.push([q,p,x-p,Array.from({length:x-p},(_,i)=>Q.get(p+i).length)]);
 if(x-p>best){
 best=x-p;example={q,p,rows:Array.from({length:best},(_,i)=>{
 let v=Q.get(p+i)[0],z=[];for(let j=0;j<5;j++){z.unshift(v%B-R);v=Math.floor(v/B);}return z;
 })};}
 }
 return {R,w,N,best,example,runs};
}
for(const R of [11,12,13,15]){
 let max=0,N=0, runs=[];
 for(let w=0;w<=11*R;w++){
  const x=scan(R,w);N+=x.N;max=Math.max(max,x.best);
  runs.push(...x.runs.map(r=>[w,...r]));
 }
 const expected={11:[4,226289,[]],12:[5,348160,[[0,562,-2,5,[1,1,1,1,1]]]],13:[5,517725,[[0,562,-2,5,[1,1,1,1,1]]]],15:[5,1052828,[[0,562,-2,5,[1,1,1,1,1]],[19,581,281,5,[1,1,1,1,1]]]]};
 if(JSON.stringify([max,N,runs])!==JSON.stringify(expected[R]))throw Error("census");
 console.log(JSON.stringify({R,max,N,runs}));
}
```
