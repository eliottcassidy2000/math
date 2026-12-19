# Leading Rule 30 near-extremal gap counts at every budget remainder

The [degree and leading term at integral budgets](https://github.com/eliottcassidy2000/math/blob/1f7034a3f168b50e7ab84359af5488509958263e/research/rule30-near-extremal-gap-count-exact-polynomial-degree.md) and [Euler's exact first remainder tables](https://github.com/eliottcassidy2000/math/blob/27b4f01cc282bbb22b37f672021cc6af6e9d37bd/research/rule30-near-extremal-exact-counts-first-remainder-budgets.md) extend to an explicit **leading coefficient for every budget**, with no interpolation at a large budget. This is the width-21 free right strip, starting at the standard first-mark subset. Write B=d₀r+b, 0≤b<d₀, with d₀=2 or 7 according to the slack weight. Let C_b be the eventual four-entry count vector at the subcritical budget b (table below). At length m, subscripts on C are interpreted modulo four.

For the gap-share weight the leading term is

    m^r/(4^r r!) · C_b[m−10r].

For the elapsed-share weight it is

    m^r/(4^r r!) · (C_b[m−10r] + 1{b≥4}·r·C_(b−4)[m−10r−6]).

When r=0 these give the exact stable counts. For r≥1 the error in either expression is O_B(m^(r−1)), constant on the choice of the four residue classes. Counts here are by first-potential slack; a budget in the raw deficit has a different boundary adjustment.

| Weight | Remainder b | C_b on length residues 0,1,2,3 |
|---|---:|---|
| gap share | 0 | 161,146,144,149 |
| gap share | 1 | 242,241,220,229 |
| elapsed share | 0 | 133,116,120,127 |
| elapsed share | 1 | 143,122,127,136 |
| elapsed share | 2 | 187,168,160,172 |
| elapsed share | 3 | 212,194,183,194 |
| elapsed share | 4 | 223,214,201,203 |
| elapsed share | 5 | 260,258,236,233 |
| elapsed share | 6 | 276,283,260,248 |

## Census of the few excursions that can contribute to the leading term

Any word of degree r has r first-return excursions from the critical cycle. Hence each one costs at most d₀+b, and the joint excess beyond their separate minima is at most b. Exact outside-cycle reachability gives only the following:

- For either weight, the unique minimum excursion is `13414134113` from 2813 to 1548, of length 11. It replaces the single critical 3-edge, adding ten positions.
- For the gap-share slack there is no cost-3 excursion.
- For elapsed-share slack there are none at costs 8,9,10,12,13. At cost 11 there is exactly one: `1341411134113411`, from 2813 back to 2813, of length 16. Since its excess is four, a remainder b≤6 can pay for it at most once.

The census is finite: the state is (outside vertex, slack remaining), and no zero-slack loop exists outside the critical cycle. The subcritical C_b table is certified by capping runs of tight critical edges at three, then computing the longest skeleton and enumerating after it; the fixed counts follow by inserting a complete four-lap.

## Substitution gives the coefficient

When all excursions are minimal, collapse each to the critical 3-edge. The base word has length m−10r and slack at most b. For large m a subcritical base word which contributes must spend all but O_B(1) of its positions inside the cycle; the two ends off the critical cycle are bounded. It has m/4+O_B(1) visits to the anchor 2813 with a critical exit. Choose r distinct visits to replace. Since the gap graph is deterministic, the replacement is invertible by locating the first-return excursions. This yields the first term.

If one cost-11 excursion is bought, collapse it to **zero** positions, since it returns to its starting anchor. Collapse the remaining r−1 excursions as before. The base length is m−16−10(r−1)=m−10r−6 and the slack left is b−4. Mark one of the r anchor choices as the cost-11 return, giving factor r. Coincident anchor placements or placements at a critical-run endpoint not followed by an ordinary 3-edge add only O_B(m^(r−1)); they do not alter the leading term. Words with fewer than r excursions also have lower degree by the previous skeleton theorem. This proves both formulas. As checks, at elapsed budgets 8 and 13 the coefficients per four additional positions are respectively (127,136,143,122) and (447,416,436,455), reproducing the independent interpolation.

Archive lenses: [the second potential and sparse extremizer](https://github.com/eliottcassidy2000/math/blob/989f19f73520fc9f2b771c42437d66678943439e/research/rule30-width21-optimal-excursion-cost-and-aperiodic-extremizer.md) suggest grading return costs before counting placements; [the exact Rule 150 birth CDF](https://github.com/eliottcassidy2000/math/blob/893d581cf2b63a4898011987cffc76912ec6d5bb/research/rule150-exact-dyadic-cdf-of-common-birth-limit.md) shows how choosing a compatible cut removes a boundary correction; [the fixed-count threshold bank partition law](https://github.com/eliottcassidy2000/math/blob/83f9c9a5bc3ba03dcfccd835d8ee681c230407d1/research/gilbreath-all-minimum-threshold-banks-partition-matroid.md) distinguishes a constrained extremal selection from an unconstrained union bound. The new shift of six positions is from a closed 16-edge return rather than a substitution for a 3-edge. This remains a conditional strip enumeration, not a statement about the true center's alternation.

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
function baseCounts(E,W,B){
 const P=gapPot(E,W),{is}=critical(E),memo=new Map(),live=new Set();
 function dep(a,d,c){
  const k=(a*(B+1)+d)*4+c;if(memo.has(k))return memo.get(k);if(live.has(k))throw Error("skeleton cycle");
  live.add(k);let r=0;
  E[a].forEach((b,i)=>{if(b<0)return;let s=P[b]-P[a]-W[i],n=is(a,i+1)?c+1:0;if(s<=d&&n<4)r=Math.max(r,1+dep(b,d-s,n));});
  live.delete(k);memo.set(k,r);return r;
 }
 const H=dep(0,B,0),M=4*Math.ceil((H+1)/4);
 let Q=new Map([[0,1n]]),out=[];
 for(let m=0;m<M+8;m++){
  if(m>=M)out.push([...Q.values()].reduce((a,b)=>a+b,0n).toString());
  let S=new Map();for(const [key,t] of Q){
   const a=Math.floor(key/(B+1)),d=key%(B+1);
   E[a].forEach((b,i)=>{if(b<0)return;const c=d+P[b]-P[a]-W[i];if(c>B)return;
    const j=b*(B+1)+c;S.set(j,(S.get(j)??0n)+t);});
  }
  Q=S;
 }
 if(out.slice(0,4).join()!==out.slice(4).join())throw Error("base tables");
 return [H,out.slice(0,4)];
}
const E=fullGapGraph(21), R=[];
for(const [W,D] of [[[-1,-1,3,-1],2],[[-2,-3,9,-5],7]]){
 const X=[];
 for(let b=0;b<D;b++){
  X.push({b,base:baseCounts(E,W,b),returns:allMin(E,W,D+b).flatMap(([i,L])=>L.map(([w,j])=>[i,j,w]))});
 }
 R.push(X);
}
const K=R.map(X=>X.map(x=>x.base[1].map(Number))),F=R.map(X=>X.map(x=>x.returns));
if(JSON.stringify(K)!=="[[[161,146,144,149],[242,241,220,229]],[[133,116,120,127],[143,122,127,136],[187,168,160,172],[212,194,183,194],[223,214,201,203],[260,258,236,233],[276,283,260,248]]]"||
   JSON.stringify(F)!=="[[[[2813,1548,\"13414134113\"]],[]],[[[2813,1548,\"13414134113\"]],[],[],[],[[2813,2813,\"1341411134113411\"]],[],[]]]")
 throw Error(JSON.stringify(R));
console.log(JSON.stringify(R));
~~~
