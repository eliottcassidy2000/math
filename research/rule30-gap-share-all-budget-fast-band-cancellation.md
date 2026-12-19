# An all-budget signed cancellation in the Rule 30 gap-share numerator

The elapsed-share onset is [solved at every budget](https://github.com/eliottcassidy2000/math/blob/35e80a46444f13a48a7175e3c1643725ecb99559/research/rule30-elapsed-share-all-budget-exact-onset-via-signed-atoms.md). For gap share, using just the highest atom term misses a smaller surviving degree. Carry a band of Laurent coefficients instead. For the exact-cost series F_b(z), **every coefficient of degree at least 5b+9 vanishes when b≥15**. This holds for every budget, not just the [finite onset table](https://github.com/eliottcassidy2000/math/blob/3745a4f807bfd7901434f02cb23442be339b5d8d/research/rule30-extended-onset-census-elapsed-four-row-law.md).

In particular the cumulative onset is at most **5B+9** for B≥15. This improves the general capped-skeleton upper bound, but does not reach the empirical 40+6 floor(B/2). The calculation deliberately leaves the lower Laurent degrees unresolved.

## Why a finite band certifies infinitely many costs

Use the signed atom fractions z R M_s and terminal fraction R·1 from the linked elapsed-share proof, with gap-share weights. Each denominator divides 1−z⁴. Compute the exact numerator by subtracting the zero-walk counts shifted by four. Expand at infinity using 1/(1−z⁴)=−Σ_(j≥1)z^(−4j). This carries cancellations *between* different Laurent orders that the highest-term transfer cannot see.

Normalize degree by subtracting 5b at cost b. A continuation potential C(a) bounds every possible normalized terminal degree from a. The finite relaxation gives C(0)=39. Therefore discard any arrival at a with normalized degree less than 9−C(a); it can never reach the band being tested. Only 31 degrees per vertex are needed, since every retained term has degree plus C(a) at most 39 before cancellation. Each atom need be expanded only through 30 degrees below its own highest term: lower terms necessarily fall outside the band when composed with a retained arrival.

The largest positive atom cost is 17. Exact comparison of the **whole retained coefficient vector** gives V_(b+2)=−V_b for b=15,…,31. These 17 comparisons propagate by the bounded cost dependencies and linearity. Both terminal outputs at b=15,16 are zero throughout the band, hence all subsequent ones are zero. In particular the sign clock does not imply a nonzero terminal leading term. Exact costs b≤14 have maximal ordinary degree at most 81 (the degree at cost 14), so they cannot push a cumulative budget B≥15 past degree 5B+8.

## Replay

Use the previously published 4531-state `fullGapGraph` constructor. The following defines the Laurent-band replay after that constructor. It checks the 17 vector equalities and the entire terminal band.
~~~js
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

function atomTable(E,W){
 const P=gapPot(E,W),C=critical(E);
 const Z=E.map((r,a)=>r.flatMap((v,g)=>v>=0&&P[v]===P[a]+W[g]?[[v,g+1]]:[]));
 const A=E.map((r,a)=>r.flatMap((v,g)=>v>=0&&P[v]>P[a]+W[g]?[[v,P[v]-P[a]-W[g]]]:[]));
 const I=1+Math.max(...A.flatMap(row=>row.map(x=>x[1]))),D=new Int32Array(E.length*4).fill(-1),V=new Uint8Array(D.length);
 function deep(a,k){const p=a*4+k;if(D[p]>=0)return D[p];if(V[p])throw Error("cycle");
  V[p]=1;let m=0;for(const [v,g] of Z[a]){const l=C.is(a,g)?k+1:0;if(l<4)m=Math.max(m,1+deep(v,l));}
  V[p]=0;return D[p]=m;
 }
 const H=Math.max(...E.map((_,a)=>deep(a,0)));
 const T=[],F=[];
 for(let a=0;a<E.length;a++){
  let X=new Map([[a,1n]]),recent=[],S=new Map(),G=[],F0=[];
  for(let j=0;j<=H+4;j++){
   const M=new Map();let n=0n;
   for(const [v,b] of X){n+=b;for(const [i,s] of A[v]){const k=i*I+s;M.set(k,(M.get(k)??0n)+b);}}
   G.push(n-(j>=4?F0[j-4]:0n));F0.push(n);
   let prev=recent[j%4]??new Map();recent[j%4]=M;
   for(const [k,v] of M){let d=v-(prev.get(k)??0n);if(d){if(!S.has(k))S.set(k,[]);S.get(k).push([j+1-4,d]);}}
   for(const [k,v] of prev)if(!M.has(k)&&v){if(!S.has(k))S.set(k,[]);S.get(k).push([j+1-4,-v]);}
   const Y=new Map();for(const [v,b] of X)for(const [i] of Z[v])Y.set(i,(Y.get(i)??0n)+b);X=Y;
  }
  let k=G.findLastIndex(v=>v!==0n);
  F.push(G.flatMap((v,i)=>v!==0n?[[i-4,v]]:[]));
  T.push([...S].map(([k,v])=>[Math.floor(k/I),k%I,v]));
 }
 return {H,T,F};
}


const E=fullGapGraph(21);
const result=(()=>{

const A=atomTable(E,[-1,-1,3,-1]), V=E.length,B=41,K=30;
const C=Int32Array.from(A.F,r=>r.at(-1)[0]);for(let j=0;j<V;j++){let hit=false;for(let a=0;a<V;a++)for(const [v,s,r] of A.T[a]){const z=C[v]+r.at(-1)[0]-5*s;if(z>C[a]){C[a]=z;hit=true}}if(!hit)break;if(j===V-1)throw Error("cycle");}
const top=C[0],lo=top-K;
function expand(r){const M=new Map;for(let [d,c] of r)if(d>=r.at(-1)[0]-K)for(let j=0;d-4*j>=r.at(-1)[0]-K;j++){let k=d-4*j;M.set(k,(M.get(k)??0n)-c)}return [...M].filter(x=>x[1]);}
const F=A.F.map(expand),T=A.T.map(r=>r.map(([v,s,r])=>[v,s,expand(r)]));
const L=Array.from({length:B+1},()=>new Map);L[0].set(0,1n);const out=[];
for(let b=0;b<=B;b++){
 const U=new Map;
 for(const [k,c] of L[b]){if(!c)continue;const a=Math.floor(k/(K+1)), d=top-C[a]-k%(K+1);
  for(const [e,h] of F[a])if(d+e>=lo)U.set(d+e,(U.get(d+e)??0n)+c*h);
  for(const [v,s,R] of T[a])if(b+s<=B)for(const [e,h] of R){const n=d+e-5*s;if(n+C[v]<lo)continue;const j=v*(K+1)+top-C[v]-n;L[b+s].set(j,(L[b+s].get(j)??0n)+c*h);}
 }
 for(const [k,c] of L[b])if(!c)L[b].delete(k);
 out.push([...U].filter(x=>x[1]).sort((a,b)=>b[0]-a[0]).map(([d,c])=>[d,String(c)]));
}
const same=(a,b)=>L[a].size===L[b].size&&[...L[a]].every(([k,v])=>v===-L[b].get(k));
if(top!==39||lo!==9||out.slice(15).some(x=>x.length))throw Error('band');for(let b=15;b<=31;b++)if(!same(b,b+2))throw Error('recurrence');return {largestCost:Math.max(...A.T.flatMap(r=>r.map(x=>x[1]))),first:out.slice(0,15).map(r=>r[0]??null)};
})();
if(result.largestCost!==17||
   JSON.stringify(result.first)!=='[[39,"1"],[32,"-2"],[35,"1"],[27,"-1"],[31,"1"],[24,"6"],[27,"1"],[20,"-8"],[23,"1"],[16,"14"],[19,"1"],[12,"-16"],[15,"1"],null,[11,"1"]]')
 throw Error("Laurent proof");
~~~

This remains an enumeration of the finite right strip under an alternating center, not an exclusion of alternation in the actual Rule 30 impulse.