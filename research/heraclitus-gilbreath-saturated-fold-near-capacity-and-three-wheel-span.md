# Near-capacity crease words and the sharp joint 3/5/7 span

[Euclid's five-wheel test](https://github.com/eliottcassidy2000/math/blob/9d906584f740ea1e1f0c646f0bb2adec1fc1cd37/research/gilbreath-saturated-fold-five-wheel-and-joint-3-5-span.md), [Fermat's capacity result](https://github.com/eliottcassidy2000/math/commit/3f80946fb10d4664edded78a8ab5c92395cd6ce7), and [Nemenyi's eventual fixed-wheel formula](https://github.com/eliottcassidy2000/math/blob/8993141b520d40837acdf7c1539652af85da5b1c/research/nemenyi-gilbreath-saturated-fold-wheel-compression.md) suggest retaining the whole crease word just below maximum arity. Here is its exact classification and the explicit three-prime price at d=3.

## One below capacity

For any prime p≥7 consider the packet {-d,0,d}+Σ{−a,a} in F_p, omitting zero creases from the word. Passing means that its translates can omit at least one residue. A signed pair with shift t=2a enlarges a nonempty proper live set by at least one. For a cyclic interval I of length l in units of its step, the gain is min(t,p−t,l,p−l), with t represented between 0 and p, by intersecting the shifted intervals. Thus when both lengths l and p−l are at least 2, gain one forces a shift of ±1 in these units.

* If d≠0 and there are **p−5** nonzero creases, passing holds exactly when all sign pairs have a=±d/2 except for at most one with a=±d. There is at most one unit of growth above the compulsory one per crease. Any exceptional crease can be put first by commutativity. Starting from the interval of length three, gain two then forces shift ±2d, and leaves the interval of length five in the same units. If a second exception existed it could be put next; that interval has complement of length at least two, so a shift other than ±d spends a second excess unit (or fills the field). Conversely one exceptional crease followed by normal ones grows to exactly p−1, and entirely normal words grow to p−2.
* If d=0 and there are **p−3** nonzero creases, passing holds exactly when all sign pairs have a=±b for some b≠0 except for at most one with a=±2b. Since p−3>(p−1)/2, some sign pair repeats. Put it first twice. Their sum is a length-three interval with step 2b, and the remaining p−5 creases fall under the preceding result. The same argument proves sufficiency.

For comparison, at capacity p−4 when d≠0 there is no excess unit and all shifts must be ±d. For d=0 at capacity p−2, the first crease gives a two-element interval and all remaining shifts must have its step. These restate the capacity case, not an assumption about which creases prime history can supply.

## Exact span for d=3 on the 3/5/7 wheel

For k folds (k−1 suffix creases), the shortest full packet has span 6,14,34,94 for k=1,2,3,4 respectively, and **210·2^(k−4)−152** for every k≥5. In particular five folds cost 268 instead of 214 on the 3/5 wheel. The 7-wheel counts three types of nonzero crease modulo 7: normal ±2, doubled ±3, and other ±1. One nonzero of any type passes; two pass iff both are normal or one is doubled and one normal; three pass iff all normal; four fail. This follows from the preceding classifications (the single case has at most six residues). The earlier exact 3- and 5-wheel conditions each also give a one-use counter.

Let R=105q+v be the current radius. In a given residue t the cheapest new crease strictly exceeding R is 105(q+[t≤v])+t. The successor radius has quotient 2q+[t≤v]+[v+t≥105] and residue (v+t) mod 105. Keep only the least q for each state (three type counts for 7, one counter each for 3 and 5, and v). The initial radius is 3. Radius minima after j=1,2,3,4,5,6,7 updates are 7,17,47,134,344,764,1604.

For an all-depth certificate, from j=5 onward each of the 162 reachable states has minimum quotient a_s·2^(j−5)+b_s. Derive a_s,b_s from the two exact scans at j=5,6. The code checks closure under every legal transition and, writing u=2^(j−5), checks that every candidate quotient minus the proposed next quotient has the form Au+B with A≥0 and A+B≥0. Each state has an incoming edge with A=B=0. These finite integer checks prove the formulas by induction, not extrapolation. The same coefficient check selects the globally smallest radius at state (1,1,3,0,0,29), with quotient 4u−1. Therefore for j≥5 the minimum radius is 420u−76. The directly checked j=4 minimum agrees with the same formula for the span. The resulting packet is admissible on this finite wheel only.

~~~js
const M=105;
function pass(s,t){
 const [x,y,n,d,o,v]=s;
 const a=t%3!==0,b=t%5!==0,w=t%7;
 if(b&&t%5!==1&&t%5!==4)return;
 const A=x+Number(a),B=y+Number(b),N=n+Number(w===2||w===5),D=d+Number(w===3||w===4),O=o+Number(w===1||w===6);
 if(A>1||B>1||O+N+D>3||(O&&O+N+D>1)||(D&&(D>1||N+D>2)))return;
 return [[A,B,N,D,O,(v+t)%M],Number(t<=v)+Number(t+v>=M)];
}
let S=new Map([["0,0,0,0,0,3",{s:[0,0,0,0,0,3],q:0,path:[]}]]);
let rows=[], hist=[S];
for(let j=1;j<=7;j++){
 const T=new Map();
 for(const {s,q,path} of S.values())for(let t=0;t<M;t++){
  const u=pass(s,t);if(!u)continue;
  const [st,d]=u,key=String(st),Q=2*q+d;
  if(!T.has(key)||T.get(key).q>Q)T.set(key,{s:st,q:Q,path:[...path,M*(q+Number(t<=s[5]))+t]});
 }
 let best=[...T.values()].sort((a,b)=>(a.q-b.q)*M+a.s[5]-b.s[5])[0];
 let bad=0;
 for(const {s,q} of T.values())for(let t=0;t<M;t++){const u=pass(s,t);if(!u)continue;
  const y=T.get(String(u[0]));if(!y||q<y.q||(q===y.q&&u[1]<1))bad++;
 }
 rows.push({j,n:T.size,min:best.q*M+best.s[5],path:best.path,bad});S=T;hist.push(T);
}
const slopes=new Map();
for(const [key,v] of hist[5]){
 const q5=hist[6].get(key).q,q6=hist[7].get(key).q;
 const a=q5-v.q,b=2*v.q-q5;
 if(q6!==4*a+b)throw Error("nonaffine "+key);
 slopes.set(key,{a,b,s:v.s});
}
const best=[...slopes.values()].sort((x,y)=>x.a-y.a||(x.b-y.b)*M+x.s[5]-y.s[5])[0];
let exact=new Set();
for(const [key,{a,b,s}] of slopes)for(let t=0;t<M;t++){
 const u=pass(s,t);if(!u)continue;
 const to=String(u[0]),r=slopes.get(to);
 if(!r)throw Error("missing "+to);
 const A=2*a-2*r.a,B=2*b+u[1]-r.b;
 if(A<0||A+B<0)throw Error("not a lower bound "+key+" "+to);
 if(A===0&&B===0)exact.add(to);
}
if(exact.size!==slopes.size)throw Error("missing equality");
for(const r of slopes.values()){
 const A=(r.a-best.a)*M,B=(r.b-best.b)*M+r.s[5]-best.s[5];
 if(A<0||A+B<0)throw Error("best changes");
}
console.log({states:slopes.size, rows:rows.map(r=>r.min), best});

if(slopes.size!==162||String(rows.map(r=>r.min))!=="7,17,47,134,344,764,1604"||
   best.a!==4||best.b!==-1||best.s[5]!==29)throw Error("unexpected certificate");
for(let m=0;m<=4;m++){
 function test(v){
  if(v.length<m){for(let a=1;a<=3;a++)test([...v,a]);return;}
  let S=new Set([0,3,4]);for(const a of v)S=new Set([...S].flatMap(x=>[(x+a)%7,(x+7-a)%7]));
  const n=v.filter(a=>a===2).length,d=v.filter(a=>a===3).length;
  const admissible=m<=1||(m===2&&(n===2||n===1&&d===1))||(m===3&&n===3);
  if((S.size<7)!==admissible)throw Error("7-wheel mismatch");
 }test([]);
}
~~~
