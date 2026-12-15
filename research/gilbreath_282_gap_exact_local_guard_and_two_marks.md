# A 30-cell local guard at the actual 282 gap

The [consecutive-prime window defeating depth 235](https://github.com/eliottcassidy2000/math/blob/8a65541154fee05f1513e45b0fab8deecec05b8a/research/nemenyi_gilbreath_282_gap_expires_depth_235_and_exact_endpoint_cut.md) still allows a local return to depth 235. Re-sieve around \(k\), the rank of the prime **436273291** immediately after the gap 282, and check ending offsets from \(-175\) through \(+50{,}000\), ending at prime **437268323**. The six cap-four violations at depth 235 are exactly
\[
 (220,6),(222,8),(226,6),(228,6),(232,12),(234,14).
\]
The exact optimal [stepped guard template](https://github.com/eliottcassidy2000/math/blob/da58da3083c887ec1db6e246787c15f4b3e8a617/research/gilbreath_two_sided_cap_guard_exact_plateau_budget_20261215.md) on this band costs **30 positive-depth cells**, with four plateaus:

| Ending offsets from \(k\) | Relative cutoff above 235 | Cells |
|---|---:|---:|
| 220 | 1 | 2 |
| 222–223 | 2 | 4 |
| 226–228 | 2 | 5 |
| 232–240 | 10 | 19 |

All hot descendants end by +240; the final one is at physical depth 244 and the local row is capped at 245. The optimum is the same if the checked band ends at +244 or at +50,000. This is not a finding about the *first* global cap failure, or a proof that all future primes have a cap at 235 or 245.

## Does the small geometry survive less exact input?

On the verified depth-235 row at offsets 213–246, allow each 0/4 site to toggle, each height above four to drop by four, and keep each height 2 at its actual value. The 30-cell guard can now fail at just two tested sites: physical depth 237, ending at +222 or +226. Its exact minimal failure supports are the two singleton flips **+220** and **+224**, from 6 to 2 and from 4 to 0. A three-term cone explains each witness, and the decision-diagram check proves no combination of the other alterations causes a failure when those two marks are pinned. Thus the two exact named reads are sufficient and necessary for that fixed template under this local alphabet.

Alternatively, use **31 cells and no exact reads of those two marks**. In the enlarged fiber, the nonzero maximal required relative cutoffs are
\[
\begin{array}{c|rrrrrrrrrrrrrrr}
j&220&222&223&226&227&228&232&233&234&235&236&237&238&239&240\\\hline
B_j&1&4&4&3&4&5&5&6&6&2&6&6&6&6&10
\end{array}
\]
on the supplied triangle. Group these into a depth-one singleton at +220 and a depth-ten plateau over +222…+240. The plateau dynamic program gives 31 as the optimum common template. This replaces two exact marks with just one additional guard cell by merging several old plateaus. Verification that the whole cold baseline or the magnitude envelope holds is a distinct task.

The [old return guard](https://github.com/eliottcassidy2000/math/blob/9c188103015e576515b1d922b81a2aed2ea80b02/research/gilbreath_248_guard_exact_early_two_to_six_relaxation.md) suggested comparing the exact mark cost with the cost of moving a descent. The [fixed-endpoint atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/c99df1a512543115f98d61c957557eac5aa013f4/abstract-concepts/fixed-endpoint-collars-and-marked-exception-addresses.md) explains the shared-input convention; the [same-source reset counterexample](https://github.com/eliottcassidy2000/math/blob/25f6c71f958c24d6e45e27c217822dac848838b0/research/gilbreath_31_cold_cells_shared_source_reset_counterexample.md) cautions against identifying a straight cone with an entire collar. Neither changed rows nor altered prime runs are inferred from this local envelope.

## Replay

~~~js
const P=436273291,lo=P-30000,hi=P+1400000,z=new Uint8Array(hi-lo+1);
for(let d=2;d*d<=hi;d++){let prime=true;for(let k=2;k*k<=d;k++)if(d%k===0){prime=false;break;}if(prime)for(let k=Math.max(d*d,Math.ceil(lo/d)*d);k<=hi;k+=d)z[k-lo]=1;}
const ps=[]; for(let i=lo;i<=hi;i++)if(!z[i-lo])ps.push(i);
const k=ps.indexOf(P),start=k-175-235,finish=k+50000;
const p=ps.slice(start,finish+1);let a=p.slice(1).map((v,i)=>v-p[i]);
const fold=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));for(let d=1;d<235;d++)a=fold(a);
let left=-175,first=a.slice(),hot=[],B=new Int16Array(a.length);let depth=0;
while(true){let h=[];a.forEach((v,i)=>{if(v>4){h.push([left+i,v]);B[depth+i]=depth+1;}});if(!h.length)break;hot.push(h);a=fold(a);left++;depth++;if(depth>120)break;}
const grid=B.flatMap?[]:[];const R=[];for(let i=0;i<B.length;i++)if(B[i]){let r=R.at(-1);if(r&&r[1]===i-176){r[1]=i-175;r[2]=Math.max(r[2],B[i]);}else R.push([i-175,i-175,B[i]]);}
const dp=[0],plans=[[]];for(let j=1;j<=R.length;j++){let mx=0,best=Infinity,ans;for(let i=j-1;i>=0;i--){mx=Math.max(mx,R[i][2]);let c=dp[i]+R[j-1][1]-R[i][0]+1+mx;if(c<best){best=c;ans=[...plans[i],[R[i][0],R[j-1][1],mx]];}}dp.push(best);plans.push(ans);}

if(String(hot[0])!=="220,6,222,8,226,6,228,6,232,12,234,14"||
   dp.at(-1)!==30||depth!==10||ps[finish]!==437268323)throw Error("actual step");
console.log({plans:plans.at(-1),first:hot[0],last:hot.at(-1)});
{
const lo=213,hi=246;
const raw=first.slice(lo+175,hi+176),max=Math.max(...raw),U=Array(max+1).fill(Infinity),L=[],R=[],unique=new Map, memo=new Map(),bool=new Map();
function mk(i,l,r){if(l===r)return l;const k=i+','+l+','+r;let a=unique.get(k);if(a!==undefined)return a;const x=U.length;if(x>1200000)throw Error('size limit');U.push(i);L[x]=l;R[x]=r;unique.set(k,x);return x;}
function op(a,b,mode){if(a>b)[a,b]=[b,a];if(a===b)return mode?a:0;if(b<=max)return mode?a|b:Math.abs(b-a);const m=mode?bool:memo,k=a+','+b;let q=m.get(k);if(q!==undefined)return q;const u=Math.min(U[a],U[b]);q=mk(u,op(U[a]===u?L[a]:a,U[b]===u?L[b]:b,mode),op(U[a]===u?R[a]:a,U[b]===u?R[b]:b,mode));m.set(k,q);return q;}
const mt=new Map();
function hot(a){if(a<=max)return +(a>4);if(mt.has(a))return mt.get(a);const q=mk(U[a],hot(L[a]),hot(R[a]));mt.set(a,q);return q;}
const cells=[];let row=raw.map((x,i)=>([0,4].includes(x)?mk(lo+i,x,4-x):x>4?mk(lo+i,x,x-4):x)), F=0,trace=[];
const G=j=>j===220?1:j>=222&&j<=223?2:j>=226&&j<=228?2:j>=232&&j<=240?10:0;
for(let d=0;d<=25;d++){
 for(let j=lo+d+1;j<=hi;j++)if(d>=G(j)&&d<=Math.max(G(j),G(j-1))){
   cells.push([j,d]);const q=hot(row[j-lo]);if(q){F=op(F,q,true);trace.push([j,d,q]);}
 }
 for(let i=row.length-1;i>d;i--)row[i]=op(row[i-1],row[i],false);
}
const vars=new Set,seen=new Set();function visit(a){if(a<=max||seen.has(a))return;seen.add(a);vars.add(U[a]);visit(L[a]);visit(R[a]);}visit(F);
const V=[...vars].sort((a,b)=>a-b);
function assignment(bits){let a=F;while(a>max){const i=V.indexOf(U[a]);a=(bits>>BigInt(i)&1n)?R[a]:L[a];}return a;}
const singles=V.filter((_,i)=>assignment(1n<<BigInt(i)));
const witness=[];
if(V.length<=22){for(let i=1;i<2**V.length;i++){if(witness.some(x=>(x&i)===x))continue;if(assignment(BigInt(i)))witness.push(i);}}



if(String(singles)!=="220,224"||witness.length!==2||witness.some(w=>w!==1&&w!==4))throw Error("marks");
console.log({marks:singles,trace:trace.map(v=>v.slice(0,2))});
}
{
const lo=213,hi=246;
const raw=first.slice(lo+175,hi+176),max=Math.max(...raw),U=Array(max+1).fill(Infinity),L=[],R=[],unique=new Map, memo=new Map(),bool=new Map();
function mk(i,l,r){if(l===r)return l;const k=i+','+l+','+r;let a=unique.get(k);if(a!==undefined)return a;const x=U.length;if(x>1200000)throw Error('size limit');U.push(i);L[x]=l;R[x]=r;unique.set(k,x);return x;}
function op(a,b,mode){if(a>b)[a,b]=[b,a];if(a===b)return mode?a:0;if(b<=max)return mode?a|b:Math.abs(b-a);const m=mode?bool:memo,k=a+','+b;let q=m.get(k);if(q!==undefined)return q;const u=Math.min(U[a],U[b]);q=mk(u,op(U[a]===u?L[a]:a,U[b]===u?L[b]:b,mode),op(U[a]===u?R[a]:a,U[b]===u?R[b]:b,mode));m.set(k,q);return q;}
const mt=new Map();
function hot(a){if(a<=max)return +(a>4);if(mt.has(a))return mt.get(a);const q=mk(U[a],hot(L[a]),hot(R[a]));mt.set(a,q);return q;}
const last={};const cells=[];let row=raw.map((x,i)=>([0,4].includes(x)?mk(lo+i,x,4-x):x>4?mk(lo+i,x,x-4):x)), F=0,trace=[];
const G=j=>j===220?1:j>=222&&j<=240?10:0;
for(let d=0;d<=25;d++){
 for(let j=lo+d;j<=hi;j++)if(hot(row[j-lo]))last[j]=d+1;for(let j=lo+d+1;j<=hi;j++)if(d>=G(j)&&d<=Math.max(G(j),G(j-1))){
   cells.push([j,d]);const q=hot(row[j-lo]);if(q){F=op(F,q,true);trace.push([j,d,q]);}
 }
 for(let i=row.length-1;i>d;i--)row[i]=op(row[i-1],row[i],false);
}
const vars=new Set,seen=new Set();function visit(a){if(a<=max||seen.has(a))return;seen.add(a);vars.add(U[a]);visit(L[a]);visit(R[a]);}visit(F);
const V=[...vars].sort((a,b)=>a-b);
function assignment(bits){let a=F;while(a>max){const i=V.indexOf(U[a]);a=(bits>>BigInt(i)&1n)?R[a]:L[a];}return a;}
const singles=V.filter((_,i)=>assignment(1n<<BigInt(i)));
const witness=[];
if(V.length<=22){for(let i=1;i<2**V.length;i++){if(witness.some(x=>(x&i)===x))continue;if(assignment(BigInt(i)))witness.push(i);}}



if(F)throw Error("robust step");
if(JSON.stringify(last)!=='{"220":1,"222":4,"223":4,"226":3,"227":4,"228":5,"232":5,"233":6,"234":6,"235":2,"236":6,"237":6,"238":6,"239":6,"240":10}')throw Error("profile");
console.log({last});
}
~~~
