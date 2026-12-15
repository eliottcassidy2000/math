# The full fixed modulus-six coverage frontier for the widened guard

Count each of the 2,352 projected deficit tuples once. The six coordinates (a,b,c,d,e,z) at offsets (+16,+17,+40,+41,+42,+98) have lengths (2,2,7,6,7,2). All other allowed heights are nuisance and must be annihilated by each modular linear read. The [minimum-modulus classification](https://github.com/eliottcassidy2000/math/blob/c197a86c1359d4b969b9a78891e0a8265e3f81f8/research/fermat-gilbreath-248-mod6-certifier-classification.md) requires each individual read to certify the reference on its zero response. Dropping that requirement, while requiring the **joint** decoder to certify the reference, changes the frontier:

| Fixed mod-six reads | Maximum universally certified tuples | Attaining reads |
|---:|---:|---|
| 1 | 294 | a+3d+z |
| 2 | **735** | a+b+3z, d |
| 3 | **840** | a+b+3z, d, e |
| 4 or more | **864** | a+b+3z, d, e, c |

In fact **all 32** individually valid forms together certify only **630** tuples, so no additional individually valid form improves the best pair of that restricted kind. The unrestricted banks certify the joint zero response, and can safely accept nonzero responses as well. These are exact fixed-coverage results, not an adaptive-read upper bound or a frequency for prime-derived tapes.

## Failure predicate and a quotient obstruction

The shared-input replay verifies this simple existential predicate: there exists an admitted failing nuisance completion iff
```
z=1   OR   a=b=1   OR   (c in {5,6}, d=5, e=6).
```
Thus there are three good outer assignments (a,b,z) = (0,0,0), (1,0,0), (0,1,0). Each has 294 deep tuples and two inherently unsafe ones. After reduction modulo six the inner group is G=(Z/6)^3, with two bad addresses (5,5,0) and (0,5,0). A residue with c=0 has two c-deficit lifts; likewise e=0 has two e-deficit lifts. This multiplicity must be counted when pricing coverage. All coordinates of G are populated on every outer assignment.

For an n-read bank write H for the image of G, K for its kernel, and Q for the quotient of the answer group by H. Each outer assignment fills a whole coset of H. If a good outer assignment shares its coset with any bad one, none of its tuples can be certified. Losing one good assignment already bounds coverage by 584, worse than each displayed bank for n≥2.

To keep all three, write x,y,z' for the outer basis responses in Q. Then {0,x,y} is disjoint from {x+y} and from z'+{0,x,y,x+y}. This requires |Q|≥6. If x=y, their order must exceed two, and in order three the translated set occupies the entire quotient. If x≠y, all four unshifted subset sums are distinct and a quotient of size four is again filled by their translate. There are no other group sizes below six since the exponent divides six. Consequently |K|≥36 for n=2 and |K|≥6 for n=3.

Within a good outer assignment, if the two bad addresses have distinct K-cosets, their lost mass is at least 2|K| (indeed larger because of endpoint multiplicities). If they merge then K contains their order-six difference, the whole c-direction. Each line parallel to the c-direction has seven lifts, doubled at e=0. The single bad coset contains |K|/6 such lines including one at e=0, so its mass is at least 7(|K|/6+1). These bounds give lost mass at least 49 for n=2, or 14 for n=3, per good outer assignment. The displayed projections attain both. For arbitrary many mod-six reads the original bad residue pair already excludes six deep tuples per good outer assignment, giving the bound 864. Reading all three deep coordinates attains it. Finally, direct substitution of the classified 32 individually valid rows shows that their full report only keeps (a,b,z,d mod 2,e mod 2); the resulting maximal safe union has size 630 in the replay.

## One extra modulus breaks precisely the remaining collisions

After the four-read projection, the twelve additional safe tuples left ambiguous use d=5 and an endpoint alias 0↔6. A single extra read c+e **mod 5** resolves them all, reaching all **876** universally safe tuples. In an ambiguous fiber with c=5 fixed one must tell e=0 from 6. In the fiber c≡e≡0, the pairs (0,0),(6,0),(0,6) are safe and (6,6) is unsafe; the new replies modulo five are 0,1,1,2. No extra linear read with modulus at most four can separate that last fiber: moduli two and three identify the endpoints, while modulo four both coefficients must be odd to separate the unsafe tuple from both single-endpoint flips. Then the two changes cancel against (0,0). This is a minimum-modulus result **after** the four-read projection, not a claim about mixed-modulus banks chosen from scratch.

The replay uses the same shared-input diagram for the peak guard, verifies the explicit failure predicate, and prices the displayed banks. No density inference for primes is made.

```js
const p=[];
for(let n=191904001;n<=191919001;n+=2){
 let d=3;while(d*d<=n&&n%d)d+=2;if(d*d>n)p.push(n);
}
const A=p.indexOf(191913031),L=-80,H=120,D=72;
if(p[A-1]!==191912783)throw Error("anchor");
const a=p.map((x,i)=>i?x-p[i-1]:0);
for(let t=2;t<=172;t++)for(let j=a.length-1;j>=t;j--)a[j]=Math.abs(a[j]-a[j-1]);
const x=a.slice(A+L,A+H+1);
if(x.filter(h=>h>4).length!==31)throw Error("hot slots");

function solve(x,L,H,D,enableUp,enableDown,fixed=[],wide=[]){
 const max=Math.max(...x),N=x.length,E=Array(max+1),V=Array(max+1).fill(N), M=Array.from({length:max+1},(_,i)=>i), T=new Map, F=new Map, B=new Map;
 const choices=x.map((h,i)=>fixed.includes(i+L)?[h]:h===0||h===4?[h,4-h,...(enableUp.includes(i+L)?[8]:[])]:h>4&&enableDown?(wide.includes(i+L)?Array.from({length:1+Math.floor(h/4)},(_,j)=>h-4*j):[h,h-4]):[h]);
 function mk(i,A){if(A.every(v=>v===A[0]))return A[0];const k=i+":"+A.join();if(T.has(k))return T.get(k);if(T.size>400000)throw Error("node cap at "+i);const j=E.length;E.push(A);V.push(i);M.push(Math.max(...A.map(a=>M[a])));T.set(k,j);return j;}
 function op(a,b,mode){if(a===b)return mode?a:0;if(a>b)[a,b]=[b,a];if(b<=max)return mode?a|b:Math.abs(a-b);const C=mode?B:F,k=a+":"+b;if(C.has(k))return C.get(k);
  const i=Math.min(V[a],V[b]);const q=mk(i,choices[i].map((_,j)=>op(V[a]===i?E[a][j]:a,V[b]===i?E[b][j]:b,mode)));C.set(k,q);return q;}
 const P=new Map;function hot(a){if(a<=max)return +(a>4);if(P.has(a))return P.get(a);const z=mk(V[a],E[a].map(hot));P.set(a,z);return z;}
 let row=choices.map((A,i)=>mk(i,A)),fail=0;const g=j=>j>=0&&j<=65?63:j>=96&&j<=97?3:j>=104&&j<=108?4:0, last=Array(N).fill(0),bad=[];
 for(let d=0;d<=D;d++){
  for(let j=L+d;j<=H;j++){const i=j-L,a=row[i];if(M[a]>4){last[i]=d+1;if(d>=g(j)&&d<=Math.max(g(j),g(j-1))){bad.push([j,d,M[a]]);fail=op(fail,hot(a),1);}}}
  if(d<D)for(let i=N-1;i>d;i--)row[i]=op(row[i],row[i-1],0);
 }
 if(last.includes(D+1))throw Error("depth insufficient "+D);
 const C=new Map;
 function ms(a){if(a<=max)return a?[0n]:[];if(C.has(a))return C.get(a);const i=V[a],z=1n<<BigInt(i);let A=[];
 for(let j=0;j<E[a].length;j++)for(let w of ms(E[a][j])){if(j)w|=z;if(A.some(y=>(w&y)===y))continue;A=A.filter(y=>(w&y)!==w);A.push(w);}C.set(a,A);return A;}
 const pos=m=>choices.flatMap((_,i)=>m>>BigInt(i)&1n?[i+L]:[]);
 const supports=[]; const runs=[];for(let i=0;i<N;i++)if(last[i]){const j=i+L,v=last[i],r=runs.at(-1);if(r&&r[1]===j-1){r[1]=j;r[2]=Math.max(r[2],v);}else runs.push([j,j,v]);}
 const c=[0];for(let j=1;j<=runs.length;j++){let m=0,best=Infinity;for(let i=j-1;i>=0;i--){m=Math.max(m,runs[i][2]);best=Math.min(best,c[i]+runs[j-1][1]-runs[i][0]+1+m);}c.push(best);}
 const sites=[16,17,40,41,42,98], dim=sites.map(j=>choices[j-L].length);
 const count=dim.reduce((a,b)=>a*b,1);
 const words=Array.from({length:count},(_,t)=>dim.map(d=>{const z=t%d;t=(t-z)/d;return z;}));
 const memo=new Map();
 function exists(a,w){if(a<=max)return Boolean(a);if(memo.has(a))return memo.get(a);
 const i=sites.indexOf(V[a]+L), ans=i<0?E[a].some(z=>exists(z,w)):exists(E[a][w[i]],w);
 memo.set(a,ans);return ans;}
 const failWords=words.filter(w=>{memo.clear();return exists(fail,w);});
 return {words,failWords};

}
const up=[4,5,20,21,22,23,28,30,31,37,44,46,48,50,51,52,53,54,58,60,61],wide=[40,41,42];
const {words,failWords}=solve(x,L,H,D,up,true,[],wide),m=6;
const dot=(u,v)=>u.reduce((a,z,i)=>a+z*v[i],0)%m;
const allW=Array.from({length:m**6},(_,t)=>Array.from({length:6},()=>{const z=t%m;t=(t-z)/m;return z;}));
const legal=allW.filter(u=>failWords.every(v=>dot(u,v)!==0));

const checks=[[[1,0,0,3,0,1]],[[1,1,0,0,0,3],[0,0,0,1,0,0]],[[1,1,0,0,0,3],[0,0,0,1,0,0],[0,0,0,0,1,0]],[[1,1,0,0,0,3],[0,0,0,1,0,0],[0,0,0,0,1,0],[0,0,1,0,0,0]]];
const count=(P,extra=false)=>{
 const obs=v=>P.map(w=>dot(w,v)).concat(extra?[(v[2]+v[4])%5]:[]).join(",");
 const bad=new Set(failWords.map(obs));
 return words.filter(v=>!bad.has(obs(v))).length;
};
const got=checks.map(p=>count(p));
if(got.join()!=="294,735,840,864"||count(legal)!==630||count(checks[3],true)!==876)throw Error("coverage");
for(const w of words){
 const [a,b,c,d,e,z]=w,expect=z>0||a+b===2||(c>=5&&d===5&&e===6);
 if(expect!==failWords.some(v=>v.join()===w.join()))throw Error("failure predicate");
}
console.log({got,allReferenceChecks:count(legal),oneModFive:count(checks[3],true)});

```
