# Exact polynomial degree for near-extremal Rule 30 gap words

Extend [Euler's near-extremal mask count](https://github.com/eliottcassidy2000/math/blob/62aa428a2331667d3b57be2127fd7d1f5307cbbc/research/rule30-width21-near-extremal-mask-count.md) in the 21-site alternating-center strip. Start at the standard first-mark subset. For first-potential slack budget B≥0, let N_B(m) count the admissible length-m gap words whose cumulative slack is at most B. Use d₀=2 for the gap-share weight and d₀=7 for the elapsed-time weight.

**Fixed budget:** N_B(m) is eventually a quasipolynomial of period dividing 4, of exact degree r=floor(B/d₀) on each residue class.  
**Growing budget:** if B→∞ and B=o(m), then

    log N_B(m) ~ (B/d₀) log(m/B).

The second formula survives replacing slack budget by the raw deficit budget, because they differ by a uniformly bounded potential correction. The fixed-budget claims are stated for slack, not raw deficit.

## Encode excursions, not positions of all off-cycle edges

The [unique critical cycle](https://github.com/eliottcassidy2000/math/blob/3ed67e7061588ca614ea38d7667d3a83b530a129/research/rule30-width21-unique-gap-three-extremizer-and-stability.md) is 3411. A complete excursion leaves its four vertices on a noncritical edge and ends at the first later return to one of them. The exact [off-cycle cost](https://github.com/eliottcassidy2000/math/blob/989f19f73520fc9f2b771c42437d66678943439e/research/rule30-width21-optimal-excursion-cost-and-aperiodic-extremizer.md) charges at least d₀ slack per such excursion. There is just one excursion at that minimum, the eleven-edge word 13414134113 from vertex 2813 to 1548. The first-mark state can reach vertex 2813 with zero slack for both weights via `333333141134113411`.

Delete complete four-edge laps from each maximal critical-cycle segment (allow zero-length critical segments between two excursions). The remaining skeleton retains the finite prefix, excursions, suffix, and the partial critical phases of each segment. It is uniquely recoverable from a path. All off-cycle portions together use O(B+1) edges by the second potential, and there are at most r+1 critical segments, each retaining only 0–3 edges. The number of skeletons is therefore exp(O(B+1)). For a skeleton of length ℓ with j excursions, the count comes from filling the j+1 critical segments with nonnegative numbers of laps summing to (m−ℓ)/4. If this quotient is a nonnegative integer, its contribution is binomial((m−ℓ)/4+j,j). Paths avoiding the critical set altogether have length O(B+1). The graph is deterministic given the initial state and labels, so this counts words and not multiple realizations of one word. These facts yield the upper degree and asymptotic bound.

For the matching lower bound, append r copies of the length-14 return detour `13414134113411` at vertex 2813, distributing the ordinary 3411 laps among r+1 slots. For any sufficiently large m, append a final partial critical lap of length 0–3 to meet m exactly. The ordinary lap and detour begin with different labels, so all choices are distinct words. The count is binomial(floor((m−18−14r)/4)+r,r), since the displayed entry prefix has length 18. This proves the matching lower degree and, for r=o(m), the stated leading logarithmic coefficient. Arbitrary-start counts have the same orders, since the lower bound starts at the first-mark state and the upper argument permits a finite choice of initial state.

## The leading term at integral multiples of the excursion cost

When B=r d₀, a path contributing the degree-r term has exactly r complete excursions. Its prefix and suffix off the cycle spend zero slack and all r excursions are the unique minimum one. Replace each minimum excursion by the single critical edge of label 3 with the same endpoints. This removes **10** edges per replacement and gives a zero-slack base word of length m−10r. Conversely choose r of that base path's critical label-3 edges and replace them. For long zero-slack words, the single critical segment uses all but a bounded number of edges, so it offers m/4+O(1) choices. The zero-slack counts by residue 0,1,2,3 modulo four stabilize at

    (161,146,144,149)   for the gap-share slack
    (133,116,120,127)   for the elapsed-time slack.

Thus for r≥1 the leading term on the residue of m is

    C[(m−10r) mod 4] · m^r / (4^r r!).

For r=0 the displayed constants themselves are eventually exact. The proof of the zero-slack census breaks a tight path into the off-cycle pieces and a critical run. Capping that run at three consecutive critical edges produces an acyclic check; its maximum length is 44 or 46 respectively. Beyond that, inserting one complete critical lap is a bijection to the paths four edges longer. The stand-alone computation checks the stabilized counts and uniqueness of the minimum excursion; zero-cost cycles outside the critical set are rejected explicitly.

This is a finite free-boundary strip enumeration, not a statement about the actual singleton's deficit. The [moving-edge logarithmic lower deficit](https://github.com/eliottcassidy2000/math/blob/663a300bb2abb89d863416b7d6bad22cffb30ea3/research/rule30-alternating-center-logarithmic-deficit-and-critical-lift.md) does not supply a matching upper deficit.

Archive lenses: [the Rule 150 weighted birth chart](https://github.com/eliottcassidy2000/math/blob/663ad941b6a6e4c77231fd216c3d86a4fe50c3b7/research/rule150-birth-time-moments-near-dyadic-widths.md) suggests replacing one optimized cost with a graded count; [minimum Gilbreath threshold bank exchange](https://github.com/eliottcassidy2000/math/blob/83f9c9a5bc3ba03dcfccd835d8ee681c230407d1/research/gilbreath-all-minimum-threshold-banks-partition-matroid.md) distinguishes a generating structure from a mere union bound; [the phase-cut 204 routes](https://github.com/eliottcassidy2000/math/blob/f659b8ae0609c88e195e24fe032ce8bb986cd54e/research/gauss-gilbreath-cut204-three-suffix-routes.md) suggest certifying return-compatible skeletons before multiplying choices.

## Node replay

~~~js

function fullGapGraph(w){
 const N=1<<w,M=N-1,F=(s,c,e)=>(((s<<1)|c)^(s|((s>>1)|(e<<(w-1)))))&M;
 const marks=new Int32Array(N),buf=new Uint32Array(N);let stamp=0;
 function step(S,b){
  stamp++;let n=0;
  for(let i=0;i<S.length;i++){
   const s=S[i];if((s&1)!==b)continue;const x=F(s,0,0),y=F(s,0,1);
   for(const z of [F(x,1,0),F(x,1,1),F(y,1,0),F(y,1,1)])if(marks[z]!==stamp){marks[z]=stamp;buf[n++]=z;}
  }
  return buf.slice(0,n).sort();
 }
 
const least=step(Uint32Array.from({length:N},(_,i)=>i),1);
function key(S){let a=0,b=0;for(let i=0;i<S.length;i++){a=(a+Math.imul(S[i]+1,2654435761^(i<<4)))|0;b=Math.imul(31,b)^S[i];}return S.length+":"+a+":"+b;}
const Q=[least],seen=new Map([[key(least),[0]]]),E=[];
for(let i=0;i<Q.length;i++){
 let S=Q[i];E[i]=[];
 for(let gap=1;gap<=4;gap++){
  S=step(S,0);const R=step(S,1);if(!R.length){E[i].push(-1);continue;}
  const k=key(R),a=seen.get(k)??[];let z=a.find(u=>R.every((v,j)=>v===Q[u][j]));
  if(z===undefined){z=Q.length;Q.push(R);a.push(z);seen.set(k,a);}
  E[i].push(z);
 }
}
return E;
}

function gapPot(E,W){
 const P=new Int32Array(E.length);
 for(let i=0;i<E.length;i++){let hit=false;
  for(let u=0;u<E.length;u++)for(let g=0;g<4;g++){const v=E[u][g];if(v>=0&&P[v]<P[u]+W[g]){P[v]=P[u]+W[g];hit=true;}}
  if(!hit)return P;
 }
 throw Error("positive cycle");
}
function critical(E){
 const C=[2813,1548,2109,2620],pred=new Map(C.map((x,i)=>[x,[3,4,1,1][i]]));
 const is=(a,g)=>pred.get(a)===g;
 return {C,pred,is};
}
function excursion(E,W){
 const {C,is}=critical(E), F=new Set(C),P=gapPot(E,W),base=E.length+1;
 const ans=[];
 for(const root of C){
  const M=E.length,D=new Int32Array(M).fill(1<<28),Par=Array(M),seen=new Uint8Array(M);let best=1<<28,R=null;
  const relax=(a,g,D0)=>{
   const b=E[a][g-1];if(b<0)return;
   const d=D0+base*(P[b]-P[a]-W[g-1])+1;
   if(F.has(b)){if(d<best){best=d;R=[a,b,g];}return;}
   if(d<D[b]){D[b]=d;Par[b]=[a,g];}
  };
  for(let g=1;g<=4;g++)if(!is(root,g))relax(root,g,0);
  for(;;){
   let a=-1,d=best;for(let i=0;i<M;i++)if(!seen[i]&&D[i]<d){d=D[i];a=i;}
   if(a<0)break;
   seen[a]=1;
   for(let g=1;g<=4;g++)relax(a,g,d);
  }
  if(R){let [a,b,g]=R,word=[g];while(a!==root){let [i,j]=Par[a];word.push(j);a=i;}ans.push({root,end:b,slack:Math.floor(best/base),word:word.reverse().join("")});}
 }
 return ans;
}

function allMin(E,W,d0){
 const P=gapPot(E,W),{C,is}=critical(E),Z=new Set(C),M=new Map(),busy=new Set();
 function run(a,d){
  const k=a+":"+d;if(M.has(k))return M.get(k);if(busy.has(k))throw Error("tight loop outside cycle");busy.add(k);
  const R=[];
  for(let g=1;g<=4;g++){const b=E[a][g-1];if(b<0||(Z.has(a)&&is(a,g)))continue;
   const x=P[b]-P[a]-W[g-1];if(x>d)continue;
   if(Z.has(b)){if(x===d)R.push([String(g),b]);}else for(const [w,z] of run(b,d-x))R.push([g+w,z]);
  }
  busy.delete(k);M.set(k,R);return R;
 }
 return C.map(v=>[v,run(v,d0)]);
}
function zeroSlackCounts(E,W){
 const P=gapPot(E,W),{is}=critical(E),D=new Int32Array(E.length*4).fill(-1),live=new Uint8Array(D.length);
 const tight=(a,i,b)=>b>=0&&P[b]===P[a]+W[i];
 function deep(a,k){
  const q=4*a+k;if(D[q]>=0)return D[q];if(live[q])throw Error("tight noncritical cycle");live[q]=1;
  let x=0;for(let i=0;i<4;i++){const b=E[a][i];if(!tight(a,i,b))continue;
   if(is(a,i+1)){if(k<3)x=Math.max(x,1+deep(b,k+1));}else x=Math.max(x,1+deep(b,0));
  }
  live[q]=0;return D[q]=x;
 }
 const b=deep(0,0),C=Array(4).fill(0n);
 let P0=new Map([[0,1n]]);
 for(let n=0;n<=b+8;n++){
  if(n>b&&n<=b+4)for(const v of P0.values())C[n%4]+=v;
  if(n>b+4){let u=0n;for(const v of P0.values())u+=v;if(u!==C[n%4])throw Error("period-four count");}
  let Q=new Map();for(const [a,v] of P0)for(let i=0;i<4;i++){let z=E[a][i];if(tight(a,i,z))Q.set(z,(Q.get(z)??0n)+v);}P0=Q;
 }
 return {b,C:C.map(String)};
}

const E=fullGapGraph(21);
const W=[[-1,-1,3,-1],[-2,-3,9,-5]],d0=[2,7],q="333333141134113411";
const R=W.map((w,i)=>{
 const P=gapPot(E,w),X=allMin(E,w,d0[i]),Z=zeroSlackCounts(E,w);
 let a=0;for(const g of q){const j=Number(g)-1,b=E[a][j];if(b<0||P[b]!==P[a]+w[j])throw Error("zero-cost entry");a=b;}
 if(a!==2813||JSON.stringify(X)!=="[[2813,[[\"13414134113\",1548]]],[1548,[]],[2109,[]],[2620,[]]]"))throw Error("minimum excursions");
 return Z;
});
if(JSON.stringify(R)!=="[{\"b\":44,\"C\":[\"161\",\"146\",\"144\",\"149\"]},{\"b\":46,\"C\":[\"133\",\"116\",\"120\",\"127\"]}]")throw Error("zero-score counts");
console.log(JSON.stringify(R));
~~~
