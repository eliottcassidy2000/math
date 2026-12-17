# Sharp dense three-local systematic banks with no repeated checks

**Proved.** The known [sparse incidence-optimal constructions](https://github.com/eliottcassidy2000/math/blob/6cd7c9b7053ff6c90df43291b3fa07c14dcb7863/research/gilbreath-systematic-three-local-full-incidence-range.md) balance incidences without paying for repeated pair interactions. At the opposite end, use the entire triple bank and price what can be added or removed. Read the m direct flags first as part of a fixed bank and forbid repeating any check. Put D=C(m−1,2) and T=C(m,3). Distance means the minimum Hamming distance between answer words for distinct Boolean inputs.

* For m≥7 and distance D+r+1 with 0≤r≤m−1, the optimum is **m+T+ceil(mr/2)**. Larger distance is impossible with distinct three-local checks.
* For distance D−r+1 with 0≤r≤D, write B=floor(mr/3). The optimum is **m+T−B** whenever the following m−1 integer inequalities hold:
  
      h + h C(m−h,2) + C(h,3) − min(hr,B) ≥ D−r+1     (2≤h≤m).
  
  These are sufficient for optimality, not claimed necessary outside the certified range. At m=24 they certify every r through 107. Together the two bullets give the exact fixed budget at each distance from **147 through 277** for 24 flags.

## Add pairs above triple saturation

Write t and p for the number of additional distinct triples and pairs used. Singleton inputs imply 3t+2p≥m(D+r), while t≤T. Hence t+p ≥ T+ceil(mr/2). Each flag can occur in no more than D+(m−1) extra checks, giving the absolute cutoff.

Use all triples and the edges of a simple graph of minimum degree r and exactly ceil(mr/2) edges. Such a graph can be constructed on a cycle: add all cyclic distances up to floor(r/2). If r is odd and m is even, add the antipodal matching. If both are odd, the distance-(m−1)/2 edges form an unused odd cycle; add a minimum edge cover of that cycle.

For a nonempty difference support of size h, the complete triple bank contributes exactly P_m(h)=h C(m−h,2)+C(h,3), by counting intersections of size one or three. For m≥7, P_m(h)≥D. Check the seven h at m=7; on passing from m to m+1, the increment for 1≤h≤m−1 is h(m−h)≥m−1, the increment in D. The two new end cases h=m,m+1 follow from C(m,3)≥C(m,2). The pairs contribute the graph cut of the support. If h≤r+1, the cut plus the systematic weight is at least h(r+2−h)≥r+1. For h≥r+1 the systematic weight alone suffices. Adding gives the claimed distance.

## Delete a balanced bank below saturation

Choose B distinct triples to delete with maximum degree at most r. Such a family exists for every B here: minimize the sum of squared vertex degrees among B-triple families. If vertices u,v differ in degree by at least two, there are more chosen triples through u but not v than through v but not u. Therefore some chosen triple through u can swap u for v without duplicating a triple, decreasing that sum. All degrees consequently differ by at most one, and their maximum is at most ceil(3B/m)≤r.

A singleton loses at most r extra responses. A support of size h can lose at most min(hr,B): a deleted triple meeting it in an odd number uses at least one deleted incidence at one of its vertices. This proves the sufficient inequalities. The singleton counting lower bound is ceil(m(D−r)/3)=T−B extra checks, and the construction attains it.

The sufficient test reaches r=(13/54+o(1))m² as m→∞. To see the constant, divide its left surplus h+P_m(h)−D−1 by h−1 for h≤m/3; this is a quadratic decreasing on that range with leading scaled value 1/2−t+2t²/3 at t=h/m. For h≥m/3 the surplus divided by m³ is t/2−t²+2t³/3+O(1/m), uniformly. That polynomial increases on [1/3,1], since its derivative is 2(t−1/2)². In this range the deletion debit after subtracting r is (m/3−1)r+O(1). Both comparisons are tight in the limit at t=1/3, giving 13/54. This is the reach of this proof, not a lower bound on the true optimum outside it.

As a separate consequence when repeats **are** allowed, an entire new triple layer raises the distance of any bank by at least D without requiring its existing query masks to be changed, since P_m(h)≥D for all h≠0. Adding a layer costs T=mD/3, so any incidence-optimal seed extends at the same optimal total for all offsets by multiples of D.

At triple saturation, 24 flags use 24+C(24,3)=2048 distinct queries and achieve distance 254. This is a readout-code calculation on the finite flag menu, not a wider verification of the prime wall or an identification with the Golay code.

## Exact replay

```js
const c2=n=>n*(n-1)/2,c3=n=>n*(n-1)*(n-2)/6;
const pc=x=>{let i=0;for(;x;x&=x-1)i++;return i;};
function triples(m){let a=[];for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)for(let k=j+1;k<m;k++)a.push((1<<i)|(1<<j)|(1<<k));return a;}
function balanced(m,b){
 const source=triples(m),a=new Set(source.slice(0,b)),d=new Array(m).fill(0);
 for(const t of a)for(let i=0;i<m;i++)d[i]+=t>>i&1;
 while(true){
  const u=d.indexOf(Math.max(...d)), v=d.indexOf(Math.min(...d));if(d[u]-d[v]<2)return a;
  const t=source.find(t=>(t>>u&1)&&!(t>>v&1)&&a.has(t)&&!a.has(t^(1<<u)^(1<<v)));
  if(!t)throw Error('exchange');a.delete(t);a.add(t^(1<<u)^(1<<v));d[u]--;d[v]++;
 }
}
function pairs(m,r){
 const a=new Set(),add=(i,j)=>a.add((1<<i)|(1<<j));
 for(let i=0;i<m;i++)for(let j=1;j<=Math.floor(r/2);j++)add(i,(i+j)%m);
 if(r&1){
  const q=m>>1;
  if(!(m&1))for(let i=0;i<q;i++)add(i,i+q);
  else { for(let i=0;i<m-1;i+=2)add(i*q%m,(i+1)*q%m);add((m-1)*q%m,0); }
 }
 return a;
}
let tests=0;
function check(m,d,R,count){
 if(R.length!==count||new Set(R).size!==count)throw Error('count');
 for(let x=1;x<1<<m;x++){
  let w=pc(x);for(const t of R)w+=pc(x&t)&1;
  if(w<d)throw Error([m,d,x,w]);tests++;
 }
}
for(let m=7;m<=11;m++){
 const D=c2(m-1),a=triples(m);
 for(let r=0;r<m;r++)check(m,D+r+1,[...a,...pairs(m,r)],a.length+Math.ceil(m*r/2));
 if(m>=10)for(let r=1;r<=D;r++){
  const b=Math.floor(m*r/3);if(!Array.from({length:m-1},(_,i)=>i+2).every(h=>h+h*c2(m-h)+c3(h)-Math.min(h*r,b)>=D-r+1))break;
  const del=balanced(m,b);
  check(m,D-r+1,a.filter(x=>!del.has(x)),a.length-b);
 }
}
for(let m=10;m<=150;m++)for(let h=2;h<=m;h++){if(h*c2(m-h)+c3(h)<2*c2(m-2))throw Error([m,h]);tests++;}
if(tests!==91325)throw Error(tests); console.log(tests);
```
