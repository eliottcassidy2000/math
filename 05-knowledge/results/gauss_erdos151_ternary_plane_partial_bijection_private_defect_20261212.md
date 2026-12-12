# The ternary relation plane transports a word, rather than selecting from a catalogue

**Exact finite result.** In the connected degree-16 ternary #151 board, each affine relation plane has two shared directions and one private diagonal. When all nine pure lines are tight, the local legal palettes are the graph of a **partial involution on three-letter ternary words**. A single private doubled line with its blue edge marked changes this very little: 14 ordinary transports survive and exactly one new boundary pair is added. The new pair consists of two constant words. This gives a local minimality cut for the unrestricted 220-red search. It does not change the currently known 220–225 interval, obtained by [Cauchy's exhaustive 219 exclusion](https://github.com/eliottcassidy2000/math/blob/a624c6c44792b824d021d85524b9e40fdab055c6/05-knowledge/results/cauchy_erdos151_connected_ternary_218_exclusion_plane_gluing_20261212.md) and independently by Parmenides.

## The clean transport

Use coordinates \((x,y)\) in \(\mathbf F_3^2\), with steps \((1,0),(0,1),(1,1)\). A horizontal pure line has exactly one red edge; record its positive starting \(x\)-coordinate as \(f(y)\). Likewise write \(g(x)\) for the positive starting \(y\)-coordinate of the red edge on the vertical pure line. A valid plane is one with one or two reds on every triangle. In a clean plane, every pure line is tight, and then every mixed triangle is tight too: in either mixed orientation, translating the triangle by all nine plane translations counts each red edge of each named direction once, so the average is one and every count is at least one.

The exact rule for \(g=\mathcal T(f)\) is:

* If \(f(y)=r-y\), then \(g(x)=r-x\).
* Otherwise \(f\) must take a repeated value \(r\), with one exception \(f(t)=r+\delta\), \(\delta\in\{1,-1\}\). If \(\delta=1\), \(g\) has repeat value \(t-1\) and takes \(t\) at \(r+1\). If \(\delta=-1\), \(g\) has repeat value \(t\) and takes \(t-1\) at \(r\).
* Constants and slope \(+1\) words have no clean completion.

There are three slope \(-1\) words and eighteen repeat/exception words. Each has a unique completion including the entire private diagonal. The formulas square to the identity. The finite proof in the replay enumerates the literal triangles and the three choices on each pure line; it tests the complete graph of this formula, not merely the count of 21. An affine plane with private diagonal \(v-u\) instead of \(u+v\) uses the same rule in positively oriented coordinates \((-u,v)\); the edge starts must be conjugated along with the change of basis.

## What one private defect can actually buy

Fix the positive start of the unique blue edge on the marked diagonal line at \((0,0)\), and let the other eight lines stay tight. The projected relation consists of the following ordinary inputs to \(\mathcal T\), together with the additional pair \((000,000)\):
\[
 001,002,010,011,020,021,022,100,101,102,121,122,200,202.
\]
Each of the fifteen inputs again has a unique full completion. Translating the blue start to \((a,b)\) transports the ordinary restriction and changes the exceptional pair to \(f\equiv a,\ g\equiv b\). In particular, a fixed single private defect is a partial bijection, not a new branch of possible opposite boundary words.

A private line occurs in no other plane. If a palette uses a single private defect in a plane with all six shared lines tight, and its shared pair is not both constant, replace that plane's private edges with the clean completion. All triangles outside the plane are unaffected and the global red count drops by one. Thus in a minimum palette **every such isolated private defect forces both shared triples to be constant**, and their two constants even recover the positive start of the blue edge. This rule applies to the search at 220, since a valid palette with 219 has been excluded; the rule alone does not exclude 220.

## Full local cost without shared defects

Allow any subset of the three private lines to be doubled while the six shared lines stay tight. Across the 729 named word pairs, the minimum private cost has the distribution

| privates doubled at minimum | 0 | 1 | 2 | 3 | infeasible |
|---|---:|---:|---:|---:|---:|
| boundary pairs | 21 | 9 | 216 | 126 | 357 |

The nine cost-one pairs are exactly the nine pairs of constants. This is an exact min-plus elimination of the private lines. In general, when shared lines may be doubled, the same principle applies after conditioning on the full named shared edge patterns: optimize the private completion before gluing, then sum its private cost plus the number of doubled shared lines counted once globally. In a minimum, a row whose private cost can be lowered at fixed shared edge patterns cannot appear. This is independent of any imposed periods or symmetry assumptions on global palettes.

## Exact replay

The loop tests all \(3^6 6^3=157464\) local assignments, retaining the actual marked blue starts, then checks the clean formula, every translated one-private-defect completion count, and the complete projected cost distribution.

~~~js
const R=n=>Array.from({length:n},(_,i)=>i), mod=x=>(x%3+3)%3;
const plus=(a,b)=>mod(a%3+b%3)+3*mod((a/3|0)+(b/3|0));
const step=[1,3,4], E=new Map(), L=[], add=(i,j)=>Math.min(i,j)*9+Math.max(i,j);
for(let s=0;s<3;s++){
 const seen=new Set();
 for(let x=0;x<9;x++){
  let y=plus(x,step[s]);E.set(add(x,y),s*9+x);
  if(!seen.has(x)){let l=[x,y,plus(y,step[s])];l.forEach(z=>seen.add(z));L.push(l);}
 }
}
const T=[];
for(let i=0;i<9;i++)for(let j=i+1;j<9;j++)for(let k=j+1;k<9;k++){
 const q=[E.get(add(i,j)),E.get(add(j,k)),E.get(add(i,k))];
 if(q.every(a=>a!==undefined))T.push(q.reduce((s,a)=>s|1<<a,0));
}
if(L.length!==9||T.length!==27)throw Error("plane geometry");
const B=L.map((l,i)=>l.map(z=>1<<((i/3|0)*9+z)));
const encode=w=>w.reduce((a,b,i)=>a+b*3**i,0);
const first=z=>z%3, second=z=>z/3|0;
const key=(f,g)=>f+27*g;
const min=new Int8Array(729).fill(4), clean=new Map(), one=R(9).map(()=>new Map());
for(let w=0;w<3**6;w++){
 const v=R(6).map(i=>Math.floor(w/3**i)%3), f=L.slice(0,3).map((l,i)=>first(l[v[i]])),
       g=L.slice(3,6).map((l,i)=>second(l[v[i+3]]));
 const k=key(encode(f),encode(g));
 const s=B.slice(0,6).reduce((m,l,i)=>m|l[v[i]],0);
 for(let w=0;w<216;w++){
  let mask=s,c=0,blue=-1;
  for(let i=0;i<3;i++){
   const j=Math.floor(w/6**i)%6,l=B[6+i];
   if(j<3)mask|=l[j];else{mask|=(l[0]|l[1]|l[2])^l[j-3];c++;blue=L[6+i][j-3];}
  }
  if(T.some(q=>(q&mask)===0||(q&mask)===q))continue;
  min[k]=Math.min(min[k],c);
  const M=c===0?clean:c===1?one[blue]:null;
  if(M)M.set(k,(M.get(k)??0)+1);
 }
}
function transport(f){
 let h=new Set(f);if(h.size===1)return null;
 if(h.size===3)return f.every((v,i)=>v===mod(f[0]-i))?f:null;
 let r=f.find(x=>f.filter(y=>y===x).length===2);
 let t=f.findIndex(x=>x!==r),d=mod(f[t]-r),u=mod(r+(d===1)),v=mod(t-(d===1));
 return R(3).map(i=>mod(v+(i===u?d:0)));
}
for(let i=0;i<27;i++){
 const f=R(3).map(j=>Math.floor(i/3**j)%3),g=transport(f);
 const seen=[...clean].filter(([k])=>k%27===i);
 if(g?(seen.length!==1||seen[0][0]!==key(i,encode(g))||seen[0][1]!==1):seen.length)
  throw Error("clean transport");
}
const ordinary=["001","002","010","011","020","021","022","100","101","102","121","122","200","202"];
if(ordinary.some(w=>{let f=[...w].map(Number);return one[0].get(key(encode(f),encode(transport(f))))!==1;}))
 throw Error("marked restriction");
for(let i=0;i<9;i++){
 const forced=key(13*first(i),13*second(i)),m=one[i];
 if(m.size!==15||m.get(forced)!==1||[...m].some(([k,c])=>c!==1||(k!==forced&&!clean.has(k))))
  throw Error("one marked start");
}
const hist=R(5).map(i=>min.filter(x=>x===i).length);
if(hist.join()!=="21,9,216,126,357")throw Error("private minimum");
console.log({triangles:T.length,hist,cleanWords:clean.size,oneMark:one.map(x=>x.size)});
~~~

## Pruning the general four-defect table

With doubled shared lines allowed, condition on the six named shared patterns, each one of six legal words. A table entry here is that full boundary pattern together with a proposed set of doubled private lines, not a particular private completion. For the at-most-four-defect search, exhaustive local enumeration gives **40,326** entries. Only **15,798** can occur in a global minimum, since the remaining **24,528** have a strictly cheaper private completion with exactly the same shared patterns. At budgets 0, 1, 2 and 3 the before/after counts are respectively 21/21, 363/300, 3198/2244 and 15486/8796. Thus local minimization removes about 61% of the four-budget table entries before propagation. This is not a claim about the percentage of affine marking cases rejected globally.

Append the following after the construction of `B` in the replay (or put it in a separate scope); it scans all \(6^9\) assignments, deduplicating the private doubled-line masks at each boundary.

~~~js

const H=R(7).map(()=>R(4).map(()=>[0,0,0])), pop=x=>x?1+pop(x&(x-1)):0;
for(let w=0;w<6**6;w++){
 let s=0,a=0;for(let i=0;i<6;i++){let k=Math.floor(w/6**i)%6,l=B[i];if(k<3)s|=l[k];else{s|=(l[0]|l[1]|l[2])^l[k-3];a++;}}
 const choices=R(4).map(()=>new Set());
 for(let m=0;m<216;m++){
  let mask=s,c=0,D=0;for(let i=0;i<3;i++){let k=Math.floor(m/6**i)%6,l=B[6+i];if(k<3)mask|=l[k];else{mask|=(l[0]|l[1]|l[2])^l[k-3];c++;D|=1<<i;}}
  if(T.some(q=>(q&mask)===0||(q&mask)===q))continue;choices[c].add(D);
 }
 let min=choices.findIndex(q=>q.size);
 choices.forEach((D,c)=>{H[a][c][0]+=D.size;if(c===min)H[a][c][1]+=D.size;if(D.size)H[a][c][2]++;});
}
const totals=R(5).map(k=>H.reduce((s,row,a)=>row.reduce((t,[raw,keep],c)=>a+c<=k?[t[0]+raw,t[1]+keep]:t,s),[0,0]));
if(JSON.stringify(totals)!=="[[21,21],[363,300],[3198,2244],[15486,8796],[40326,15798]]")throw Error("pruning census");
console.log(totals);
~~~
