# All-budget onset of the Rule 30 elapsed-share gap counts

For the width-21 alternating-center strip and **elapsed-share first-potential slack** budget B≥0, the earliest length from which every count follows its eventual residue polynomial is exactly

    onset(B)=6 floor(B/4) + (44,45,45,46)_(B mod 4).

Thus adding **four** slack always shifts the onset by **six**. This proves and simplifies the [finite four-row pattern through budget 110](https://github.com/eliottcassidy2000/math/blob/3745a4f807bfd7901434f02cb23442be339b5d8d/research/rule30-extended-onset-census-elapsed-four-row-law.md). It is not derived by extrapolating the [all-budget longest skeleton](https://github.com/eliottcassidy2000/math/blob/7a107fe8cd1b7618391458fa1a32ba900fa8c759/research/rule30-near-extremal-all-budget-skeleton-lengths-and-onset-tables.md). The gap-share all-budget cancellation question is separate.

## Eliminate zero-slack walks exactly before taking leading degrees

Let E be the published deterministic subset graph and P the first-potential vector for elapsed share. Split its edge matrix into M₀ for zero-slack transitions and M_s for positive slack s. The exact zero-slack transfer is R=(I−zM₀)^−1. Its only cyclic component is the four-edge critical cycle, so every entry has denominator dividing 1−z⁴. The reason is visible by normalizing zero-slack paths: paths avoiding the cycle are acyclic; one that visits it stays for an initial segment of it and arbitrarily many complete laps, and cannot return after leaving.

Use the terminal series R·1 and the **signed atoms** z R M_s. The exact-cost generating series at cost b is obtained by taking any sequence of positive-cost atoms of total cost b and then the terminal series. Their coefficients are calculated by taking an ordinary zero-walk count and subtracting its shift by four **before** retaining any degree. This captures cancellations that the maximum skeleton length cannot see. A longest capped zero path from any start has length 46; propagating to that length plus four gives every numerator coefficient. The extra z in the atom is counted separately. The replay uses big integers for signs and counts.

For a rational function define degree at infinity as numerator degree minus denominator degree. The signed leading pair of a nonzero atom is (degree at infinity, leading coefficient). Path degrees add and leading coefficients multiply; on a tied degree add the signed coefficients. Keep a tropical upper degree even when the signed sum vanishes: a canceled top degree is still a valid upper bound and lower terms cannot exceed it.

## A finite vector identity proves every tail budget

For accumulated slack b normalize a path degree d by 2d−3b. Compute an infinite-continuation upper potential by relaxation starting at twice each terminal degree. An atom of cost s and degree e changes normalized grade by 2e−3s. The verified potential stabilizes and bounds every future terminal grade. Drop a state grade if adding its potential gives less than **74**. No path or lower-degree term dropped this way can contribute at normalized grade 74 or above. For each retained state and b keep the highest normalized grade and its signed coefficient.

The largest atom cost is **45**. The replay checks the **entire vector** of grades and coefficients, not just terminal values: for each b from 19 through 63 inclusive, the vector at b+4 has identical grades and negated coefficients. This propagates forever by induction, because all dependencies have cost in [1,45], the grade update and pruning are unchanged by the shift, and signed addition and multiplication commute with the common sign. The four terminal leading pairs at b=19,20,21,22 are respectively

    (81,−1), (86,1), (85,−1), (74,0).

Thus at every larger exact cost the normalized grade is 86,85,at most 74,81 in residues 0,1,2,3 modulo four. In residues 0,1,3 the top sign never vanishes. In residue 2, the preceding exact-cost series strictly dominates the upper bound for the current cost, so its nonzero sign survives in the cumulative budget series. In the other three residues, the current exact cost dominates all earlier ones once B≥23 (the low costs are checked separately). This identifies the degree at infinity of every cumulative series. The finite check covers budgets through 22 using the original numerator certificate.

Finally, if a rational count series has denominator dividing (1−z⁴)^j, with polynomial numerator of degree D after multiplication by that denominator, the onset is D−4j+1, i.e. **one plus its degree at infinity**. For the last missing term, all r=j−1 nearby extrapolated binomials vanish and the next one at distance 4j does not; hence this is the first global onset, not merely a safe interpolation date. The proof determines the model's entire budget range and has no implication that the true Rule 30 center alternates.

Archive connections: [threshold-versus-exact equality](https://github.com/eliottcassidy2000/math/blob/e6f122479a4ea251b2d8b60fd5b4f6c6e3b0fa70/research/gilbreath-exact-endpoints-same-optimal-threshold-banks.md) suggests keeping signed cancellation before passing to an upper summary; [the unique endpoint pivot](https://github.com/eliottcassidy2000/math/blob/74a8ec77288be633dcfe2f570503c8278637f462/research/gilbreath-unique-endpoint-pivot-and-arbitrary-suffix-banks.md) suggests checking equality of the full carried state, not a few visible samples; [the Rule 150 dyadic CDF](https://github.com/eliottcassidy2000/math/blob/893d581cf2b63a4898011987cffc76912ec6d5bb/research/rule150-exact-dyadic-cdf-of-common-birth-limit.md) likewise uses a residue cut to remove a misleading rounding contribution.

## Node replay

The checked recurrence window justifies the infinite transfer; it is not a fit to a finite list of onsets.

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
   for(const [k,v] of M){let d=v-(prev.get(k)??0n);if(d)S.set(k,[j+1-4,d]);}
   for(const [k,v] of prev)if(!M.has(k)&&v)S.set(k,[j+1-4,-v]);
   const Y=new Map();for(const [v,b] of X)for(const [i] of Z[v])Y.set(i,(Y.get(i)??0n)+b);X=Y;
  }
  let k=G.findLastIndex(v=>v!==0n);
  F.push([k-4,G[k]]);
  T.push([...S].map(([k,[v,d]])=>[Math.floor(k/I),k%I,v,d]));
 }
 return {H,T,F};
}

function atomCopot(S,num,den){
 const T=S.T,C=Int32Array.from(S.F,x=>den*x[0]);
 for(let k=0;k<T.length;k++){let q=false;
  for(let v=0;v<T.length;v++)for(const [u,s,d] of T[v]){
   const x=C[u]+den*d-num*s;if(x>C[v]){C[v]=x;q=true;}
  }if(!q)return {C,k};
 }
 throw Error("positive atom cycle");
}
function pruned(S,B,num,den,min){
 const n=S.T.length,{C:co,k}=atomCopot(S,num,den);
 const R=Array.from({length:B+1},()=>new Int16Array(n).fill(-30000)),L=Array.from({length:B+1},()=>Array(n).fill(0n));
 R[0][0]=0;L[0][0]=1n;let out=[];
 for(let b=0;b<=B;b++){
  let m=-30000,c=0n;
  for(let a=0;a<n;a++)if(R[b][a]>-30000){
   const t=R[b][a],l=L[b][a],[x,j]=S.F[a],q=t+den*x;
   if(q>m){m=q;c=0n;}if(q===m)c+=l*BigInt(j);
   for(const [u,s,y,p] of S.T[a]){
    if(s+b>B)continue;
    const z=t+den*y-num*s;if(z+co[u]<min)continue;
    const T=R[b+s],D=L[b+s],h=l*BigInt(p);
    if(z>T[u]){T[u]=z;D[u]=h;}else if(z===T[u])D[u]+=h;
   }
  }
  out.push([m,String(c)]);
 }
 return {R,L,out,co0:co[0],steps:k,maxstep:Math.max(...S.T.flatMap(r=>r.map(x=>x[1])))};
}

function numeratorStudy(E,W,d0,cap){
 const P=gapPot(E,W),{is}=critical(E);let D=new Map(),Live=new Set();
 function dep(a,b,k){
  const key=(a*(cap+1)+b)*4+k;
  if(D.has(key))return D.get(key);if(Live.has(key))throw Error("cycle");
  Live.add(key);let v=0;
  E[a].forEach((j,i)=>{if(j<0)return;const s=P[j]-P[a]-W[i];if(s>b)return;const u=is(a,i+1)?k+1:0;if(u<4)v=Math.max(v,1+dep(j,b-s,u));});
  Live.delete(key);D.set(key,v);return v;
 }
 const H=Array.from({length:cap+1},(_,b)=>dep(0,b,0)),stop=Math.max(...H.map((x,i)=>x+4*(Math.floor(i/d0)+1)));
 const C=Array.from({length:cap+1},()=>[]);
 let L=new Map([[0,1n]]);
 for(let m=0;m<=stop;m++){
  const v=Array(cap+1).fill(0n);for(const [k,s] of L)v[k%(cap+1)]+=s;
  for(let b=0;b<=cap;b++){if(b)v[b]+=v[b-1]; C[b].push(v[b]);}
  let U=new Map();for(const [k,s] of L){let a=Math.floor(k/(cap+1)),b=k%(cap+1);
   E[a].forEach((j,i)=>{if(j<0)return;const q=b+P[j]-P[a]-W[i];if(q>cap)return;
    const to=j*(cap+1)+q;U.set(to,(U.get(to)??0n)+s);});
  }L=U;
 }
 const out=[];
 for(let b=0;b<=cap;b++){
  let y=C[b],j0=Math.floor(b/d0)+1;
  for(let r=0;r<j0;r++)y=y.map((v,i)=>v-(y[i-4]??0n));
  const d=y.findLastIndex(x=>x!==0n);if(d>H[b]+4*j0)throw Error("degree bound");
  out.push([b,H[b],d,d-4*j0+1,y[d].toString()]);
 }
 return out;
}

const E=fullGapGraph(21),W=[-2,-3,9,-5],S=atomTable(E,W),X=pruned(S,67,3,2,74);
if(X.maxstep!==45||X.steps!==2||JSON.stringify(X.out.slice(19,23))!=="[[81,\"-1\"],[86,\"1\"],[85,\"-1\"],[74,\"0\"]]")throw Error("base atom vectors");
for(let b=19;b<=63;b++)for(let j=0;j<E.length;j++)
 if(X.R[b][j]!==X.R[b+4][j]||X.L[b][j]!==-X.L[b+4][j])throw Error("vector recurrence");
const small=numeratorStudy(E,W,22);
for(const [b,H,d,o] of small)
 if(o!==6*Math.floor(b/4)+[44,45,45,46][b%4])throw Error("small budgets");
console.log(JSON.stringify({checkedFullVectors:[19,63],maxSlack:X.maxstep,normalizedLeads:X.out.slice(19,23),small}));
~~~
