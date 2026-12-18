# Gilbreath boundary probes outside the all-left comparison chamber

The [all-left observer](https://github.com/eliottcassidy2000/math/blob/d34e2903cd225d7d24894e961a879e6cc8abe693/research/weil-gilbreath-two-boundary-sharp-left-chamber-drive.md) gives an exact minimum **within** one comparison chamber. Allowing signs to change with the strip matters. Here is an exact mixed-sign rail at width three and an unrestricted finite census at width four. The probes are synthetic gap inputs, not prime gaps.

Use the [two-boundary setup](https://github.com/eliottcassidy2000/abstract-structures/blob/4711ecc2e86b7aea72175cb79994c236810ce8a4/abstract-concepts/gilbreath-arbitrary-strip-exact-two-boundary-observability.md): a state of width k is updated by adjacent absolute differences after prepending one positive integer. Read the last entry, including the known starting right endpoint. At horizon 2k−2 only the first k−1 probe values can reach that endpoint, so no search over the later inputs is needed. The observer must distinguish all distinct two-boundary records in the integer height box [0,H]^k, and no more.

## Width three: an exact nonmonotone rail

For H≥2, take the first two probes (x,H) with x≥2H+1. This drive fails exactly when
\[
  x\le 3H-8\quad\text{or}\quad x=3H-6.
\]
Thus the least x **on this rail** is 2H+1 for 2≤H≤6, 16 at H=7, and 3H−7 for H≥8. In particular blind probes can reappear after a successful probe: at H=8 the probes (17,8), (18,8), (19,8) respectively succeed, fail, succeed. This rules out treating observability as monotone in the first probe, even with the second fixed. It is not an optimum over all possible second probes.

**Derivation.** Write the initial strip as (a,b,c), and set A=a, B=|a−b|, D=|b−c|, C=|B−D|. The known output and the first two outputs are c,D,C. In the next two outputs, the first two touched cells along the x diagonal have positive signed values x−A and x−A−B. The third gives U=|x−A−B−C|. In the next wave the first cell has value x−A−H and the second |(x−A−H)−(x−A−B)|=H−B. Therefore the last output is |H−B−U|.

If the two possible values B=D±C differ and are both feasible, the pair gives the same final absolute value only if U=H−D. But on the lower-B branch, U=x−A−D≥H−D+1. So B is always determined.

Keeping B fixed, two different a-values can alias only by reflection: x=B+C+(a+a')/2. At fixed c,D,B the candidates are a=c±D±B, with intermediate b=c±D; all chosen entries must lie in [0,H]. If the same b is used, (a+a')/2=b≤H−B, so x≤2H. If the two different b's are used and both a's subtract B, x=c+C≤2H. If the signs of B differ, the midpoint is c, and feasibility gives c≤H−(B+D) or c≤H−|B−D|; again x≤2H.

The only remaining case uses b=c±D and adds B on both sides. It has
\[
 1\le D\le c,\qquad c+D+B\le H,\qquad x=c+2B+|B-D|.
\]
If B<D this implies x≤H. Otherwise x≤H+2B−2D≤3H−6D. For D≥2 this cannot create new holes outside the D=1 interval. Specifically at D=1 the attainable intervals are [3B,H+2B−2] for 1≤B≤H−2. For H≥4, the intervals with B≤H−3 cover [3,3H−8], and the last one adds only 3H−6. For H=2,3 no candidate reaches x≥2H+1. All the intervals are genuine pairs of states (c−D+B,c−D,c), (c+D+B,c+D,c), so no mere necessary condition has been counted as a collision.

## Width four: exact cap over all signs

The table gives the least maximum of the three useful positive probes for horizon six. The parity code is least-significant bit first; 1 means odd and 0 even. Every lower cap is excluded by full-strip collisions. The success side was checked on the whole height box, grouping candidates with the same initial right edge and exact output word.

| Required parities | Height 2: cap (one drive) | Height 3: cap (one drive) |
|---|---|---|
| Any | 7 (7,3,1) | 11 (8,3,11) |
| 000 | 10 (8,4,10) | 12 (10,12,4) |
| 100 | 11 (11,6,2) | 11 (11,6,2) |
| 010 | 10 (6,9,10) | 12 (12,3,2) |
| 110 | 11 (9,11,2) | 11 (11,3,2) |
| 001 | 10 (8,10,3) | 12 (10,12,5) |
| 101 | 9 (9,4,1) | 13 (9,4,13) |
| 011 | 9 (4,9,9) | 11 (8,3,11) |
| 111 | 7 (7,3,1) | 11 (11,3,11) |

In particular the alternating odd/even/odd cap falls from 139 in the all-left chamber at H=3 to the unrestricted optimum 13. This does not weaken the all-left proof: its point is a uniform sign certificate, which the smaller drive does not have. As with the [two-arc tournament selector](https://github.com/eliottcassidy2000/math/blob/85d1d3c9d759dd8044c7e1584ff7252b8d88a094/research/tournament-two-arc-selector-toothpick-contact-code.md), the test is to separate prescribed states, not to keep the witness on one signed face.

## Replay

The retained collision witnesses only speed up rejection. Any success still performs a full census. This tests 12,377 trial drives (including repeat trials at successive caps) and 345 instances of the width-three formula.
~~~js
const diff=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
function states(k,H){
 const a=[], b=[];
 for(let n=0;n<(H+1)**k;n++){
  let m=n,s=Array.from({length:k},()=>{let u=m%(H+1);m=Math.floor(m/(H+1));return u;}),q=s,L=[],R=[];
  while(q.length){L.push(q[0]);R.push(q.at(-1));q=diff(q);} a.push(s);b.push([R.join(","),L.join(",")]);
 }
 return [a,b];
}
function check(x,k,a,b,w){
 const seen=new Map();
 const run=s=>{
  let c=s.slice(),o="";
  for(let t=0;t<2*k-2;t++){
   for(let j=k-1;j>=1;j--)c[j]=Math.abs(c[j-1]-c[j]);
   c[0]=Math.abs((x[t]??1)-c[0]);
   if(t>=k-1)o+=","+c[k-1];
  }return o;
 };
 for(const [i,j] of w) if(run(a[i])===run(a[j]))return false;
 for(let i=0;i<a.length;i++){
  const q=b[i][0]+"/"+run(a[i]),j=seen.get(q);
  if(j!==undefined&&b[i][1]!==b[j][1]){w.push([i,j]);return false;}
  seen.set(q,i);
 }return true;
}
function find(k,H,C,p,w=[]){
 const [a,b]=states(k,H);let trials=0,hit;
 for(let cap=1;cap<=C;cap++){
  const go=(x)=>{if(x.length===k-1){trials++;if(check(x,k,a,b,w)){hit=x;return true;}return false;}
   for(let y=p>=0?((p>>x.length&1)?1:2):1;y<=cap;y+=p>=0?2:1)if(go(x.concat(y)))return true;
  };
  if(go([]))return {k,H,p,cap,hit,trials,witnesses:w.length};
 }
 return {k,H,p,cap:C,trials,witnesses:w.length};
}
const assert=(x)=>{if(!x)throw Error("mismatch");};
let trial=0;
const table=[[10,11,10,11,10,9,9,7],[12,11,12,11,12,13,11,11]];
for(let H=2;H<=3;H++)for(let p=-1;p<8;p++){
 const expected=p<0?(H===2?7:11):table[H-2][p];
 const r=find(4,H,expected,p);
 assert(r.hit&&r.cap===expected); trial+=r.trials;
}
let rails=0;
for(let H=2;H<=24;H++){
 const [a,b]=states(3,H);
 for(let x=2*H+1;x<=3*H+2;x++){
  const bad=x<=3*H-8||x===3*H-6;
  assert(check([x,H],3,a,b,[])===!bad); rails++;
 }
}
console.log({trial,rails});~~~
