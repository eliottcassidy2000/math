# Sharp cost of leaving the Rule 30 width-21 extremal cycle

The [periodic-output rigidity theorem for 3411](https://github.com/eliottcassidy2000/math/blob/3ed67e7061588ca614ea38d7667d3a83b530a129/research/rule30-width21-unique-gap-three-extremizer-and-stability.md) says sublinear many off-cycle edges are necessary for optimal limiting rates. The exact quantitative version is the following. In the 21-site free-boundary strip let O count edges not among the four designated critical edges. Let S₁,S₂ be cumulative nonnegative slacks above respectively the gap-share and elapsed-time weights, using the integer potentials initialized at zero as before. Then every finite path satisfies

    2O − 11S₁ ≤ 82,         7O − 11S₂ ≤ 301.

Both slopes and both additive constants are sharp. There is also an explicit **aperiodic** strip mask attaining both optimal limiting rates. Nothing here asserts that this strip trajectory extends to the actual singleton orbit.

## One shortest cheap excursion

At vertex 2813, the usual gap-3 edge goes to vertex 1548. Instead the gap word `13414134113` reaches the same vertex in eleven edges, all outside the critical cycle. Its slack is exactly 2 under the gap weighting and 7 under the time weighting. The suffix `411` closes the detour back at 2813 over three critical edges. Thus the 14-gap word

    D = 13414134113411

is a bona fide return walk, with eleven off-cycle edges and slack pair (2,7). In particular one cannot improve either slope even with arbitrarily large additive slack allowances, since D may be repeated. A shortest-path calculation weighted first by slack and then by length also gives the same first-return word for either weight. The other possible departure from a recurrent critical vertex is at 2109 and costs at least 4 and 18 respectively before returning; the departure from 2620 cannot return to the critical set, while 1548 has only its critical outgoing edge.

## Second potentials certify the exact stability prefactors

For each original slack s(a,g), put the new edge weight equal to 2·off−11s or 7·off−11s, where off is 1 exactly for an off-critical edge. Longest-path relaxation from zero on all vertices gives a finite integer potential after 13 sweeps in both cases. The replay rechecks all inequalities and finds respective maxima 82 and 301. Subtracting the nonnegative initial potential from the final one proves the upper bounds. The replay also exhibits a word **from the original first-mark state** attaining each finite bound, so the constants cannot be decreased even for paths starting there. At limiting density, the sharp coefficients are O≤(11/2)S₁+O(1) or O≤(11/7)S₂+O(1), not just an unspecified constant times accumulated loss.

## Realize, rather than merely allow, an aperiodic optimizer

Reach vertex 2813 by the prefix `11134113411` as in the [frequency certificate](https://github.com/eliottcassidy2000/math/blob/94b1e121e31c64be30898672a1bf4557d8753cce/research/rule30-width21-sharp-gap-three-frequency-and-time-share.md). For j=1,2,… append 2^j repetitions of the critical loop 3411 followed by one D. Each block begins and ends at 2813, so finite branching realizes the full gap sequence in a single infinite strip history. The detours occur infinitely often on a set of density zero. An eventually periodic gap sequence would drive the finite deterministic subset graph into an eventually periodic edge sequence (take the product with its time phase); infinitely many off-cycle edges would then have positive lower density. Thus this particular output is aperiodic. Repeatedly using k critical loops and one D instead gives exact gap-share `(k+3)/(4k+14)` and tick-share `4(k+3)/(13k+46)`, quantifying a family of periodic masks approaching both optima.

Archive connections: [the three routes after the Gilbreath 204 anchor](https://github.com/eliottcassidy2000/math/blob/f659b8ae0609c88e195e24fe032ce8bb986cd54e/research/gauss-gilbreath-cut204-three-suffix-routes.md) distinguish true returning detours from marginally plausible observations; [Rule 150's quiet terminal cohorts](https://github.com/eliottcassidy2000/math/blob/3528df5f644b1ceed03474a050a5dec6dd3776c4/research/gauss-rule150-penultimate-birth-and-terminal-gaps.md) separate rare events from zero eventual activity; [the compensated high-degree fault bank](https://github.com/eliottcassidy2000/math/blob/61b47a9dbc8e240cc1f8e50014b5cd0c25398303/research/gilbreath-row73-all-noisy-report-distances.md) suggests a secondary cost once the main certificate has been fixed. Here return words and integer slack, not a shared numeral, make the stability coefficient exact.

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

function deviation(E,W){
 const C=critical(E),P=gapPot(E,W);
 const S=E.map((row,a)=>row.map((b,i)=>b>=0?P[b]-P[a]-W[i]:-1));
 const off=(a,i)=>!C.is(a,i+1)?1:0;
 function potential(n,d){
  const A=new Float64Array(E.length);
  for(let k=0;k<E.length;k++){
   let changed=false;
   for(let a=0;a<E.length;a++)for(let i=0;i<4;i++){
    const b=E[a][i];if(b<0)continue;let z=A[a]+d*off(a,i)-n*S[a][i];
    if(z>A[b]){A[b]=z;changed=true;}
   }
   if(!changed)return {A,steps:k};
  }
  return null;
 }
 function edges(n,d,A){
  return E.map((row,a)=>row.map((b,i)=>b>=0&&A[b]===A[a]+d*off(a,i)-n*S[a][i]?b:-1));
 }
 return {S,potential,edges};
}

const E=fullGapGraph(21),C=critical(E);
function walk(a,w){let R=[];for(const ch of w){const g=+ch,b=E[a][g-1];if(b<0)throw Error("walk");R.push([a,g,b]);a=b;}return R;}
const dword="13414134113411", R=walk(2813,dword);
if(R.at(-1)[2]!==2813||R.filter(([a,g])=>!C.is(a,g)).length!==11)throw Error("detour");
const bounds=[];
for(const [W,n,d,M,word] of [[[-1,-1,3,-1],11,2,82,"33333314113411341113414111341111111111134141"],[[-2,-3,9,-5],11,7,301,"3333331411341111113411113411111111111111111"]]){
 const z=deviation(E,W),Q=z.potential(n,d);
 if(!Q||Math.max(...Q.A)!==M)throw Error("deviation certificate");
 for(let a=0;a<E.length;a++)for(let i=0;i<4;i++)if(E[a][i]>=0&&Q.A[E[a][i]]<Q.A[a]+d*Number(!C.is(a,i+1))-n*z.S[a][i])throw Error("invalid inequality");
 const W0=walk(0,word), loss=A=>A.reduce((s,[a,g])=>s+z.S[a][g-1],0),excess=A=>d*A.filter(([a,g])=>!C.is(a,g)).length-n*loss(A);
 if(excess(W0)!==M||loss(R)!==d)throw Error("sharpness");
 bounds.push({n,d,M,excursions:excursion(E,W)});
}
console.log(JSON.stringify({bounds,detour:dword}));
~~~
