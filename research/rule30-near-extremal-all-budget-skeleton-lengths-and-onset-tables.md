# Exact capped-skeleton length at every budget, and 102 certified onsets

Extend [Euler's exact numerator-onset certificate](https://github.com/eliottcassidy2000/math/blob/e92ac9796bafebc5873edaaa365ca305e910e52b/research/rule30-near-extremal-generating-numerators-and-exact-onsets.md) in the width-21 finite free-boundary strip. There are two thresholds to distinguish:

- The longest normalized **capped skeleton** length H(B) has a simple formula for **every** slack budget, proved below.
- The first length from which all four quasipolynomial residue laws hold can be much earlier, because multiplying by the common denominator cancels high-degree terms. It has been determined exactly for gap-share budgets 0–42 and elapsed-share budgets 0–58, **102 budgets** in all.

## All-budget H

Take the critical cycle 3411 and delete complete laps from every maximal consecutive run of its designated edges. For the gap-share weight, write B=2r+b, b=0,1. Then

    H(B)=14r+44+b.

For the elapsed-share weight, write B=7r+b, 0≤b≤6. At r=0 the seven values are (46,46,47,47,49,50,50). For every r≥1,

    H(B)=14r + (46,46,47,47,48,48,49)_b.

These bounds are attained by specific paths, not just asymptotic maximum cycle means.

### Finite potential proof

Augment each graph vertex by the length (0–3) of the present critical run, and reject a fourth consecutive critical edge. On a length-one transition with original slack s use the grade q−14s, with q=2 or 7. Add cost residue modulo q to the state. Longest-path potentials from the true first-mark state give the following per-residue maxima:

| graph restricted as stated | q | maxima in cost residues 0,…,q−1 |
|---|---:|---|
| gap share, all capped paths | 2 | 88,76 |
| elapsed share, paths visiting the pump site | 7 | 322,266,301,259,280,259,259 |

For the elapsed-share paths avoiding the pump site, the stronger grade 7−13s instead gives maxima (301,295,275,276,291,285,265). These inequalities are verified by the replay on all reachable augmented edges. If a path spends slack s≤B in residue t, compare s to the largest integer ≤B in residue t and apply the corresponding grade bound. This yields the stated upper bound on H in the gap-share case, and the pump-site bound in the elapsed-share case. In the latter case the no-pump bound is 13r+(43,44,44,45,49,50,50)_b, already no larger when r≥2. The r=0,1 budgets are checked directly by capped-path recursion.

The pump site is state 2813 **with a critical suffix of length three**. The [length-14 detour](https://github.com/eliottcassidy2000/math/blob/989f19f73520fc9f2b771c42437d66678943439e/research/rule30-width21-optimal-excursion-cost-and-aperiodic-extremizer.md) begins with a noncritical edge and returns with exactly that suffix, consuming slack q. It can therefore be inserted arbitrarily often **in the capped graph**; an ordinary critical lap cannot. The recursion finds pump-visiting base paths of every stated residual length (use the pump-site formula also at r=0). This proves all lower bounds, and proves the two small-budget exceptional formulas using direct recursion.

## Exact global onsets in the tested ranges

If r=floor(B/q), let D be the degree of N_B(z)(1−z⁴)^(r+1), using the count series N_B(z). The exact first length from which every residue uses its eventual polynomial is **D−4(r+1)+1** in the ranges here. Indeed, binomial extrapolation from any numerator monomial vanishes at the first r missing positions in its own residue. At length D−4(r+1) the top nonzero monomial is the only missing nonzero one, and its extrapolated contribution is nonzero. The certified bound D≤H+4(r+1) makes a finite difference replay conclusive, with no assumption that a run of agreement will continue.

For every tested gap-share B=2r+b≤42, **D=43+10r and onset=40+6r**, independent of b. In contrast H rises by 14 per two slack units. For elapsed share, the exact onset table below is indexed by r down the rows and remainder b across each row:

- r=0: 44, 45, 45, 46, 50, 51, 51
- r=1: 52, 56, 57, 57, 58, 62, 63
- r=2: 63, 64, 68, 69, 69, 70, 74
- r=3: 75, 75, 76, 80, 81, 81, 82
- r=4: 86, 87, 87, 88, 92, 93, 93
- r=5: 94, 98, 99, 99, 100, 104, 105
- r=6: 105, 106, 110, 111, 111, 112, 116
- r=7: 117, 117, 118, 122, 123, 123, 124
- r=8: 128, 129, 129 (only b=0–2 tested)

No extrapolation of the numerator-degree formulas to untested budgets is used. The all-budget H theorem gives a rigorous uniform interpolation deadline even outside the tables.

Archive connections: the [sharp strip excursion](https://github.com/eliottcassidy2000/math/blob/989f19f73520fc9f2b771c42437d66678943439e/research/rule30-width21-optimal-excursion-cost-and-aperiodic-extremizer.md) gives a positive-slack pump that survives cancellation of ordinary laps; the [Rule 150 exact dyadic CDF](https://github.com/eliottcassidy2000/math/blob/893d581cf2b63a4898011987cffc76912ec6d5bb/research/rule150-exact-dyadic-cdf-of-common-birth-limit.md) suggests aligning the residue before applying a length correction; [the four-address threshold palette](https://github.com/eliottcassidy2000/math/blob/83f9c9a5bc3ba03dcfccd835d8ee681c230407d1/research/gilbreath-all-minimum-threshold-banks-partition-matroid.md) illustrates why candidate counts and actual signed cancellation need separate certificates. All results concern a finite strip, not the actual stationary Rule 30 center.

## Node replay

The interval tables use finite differences in exact integers. The full-budget length formula uses only checked inequalities and pumpable base witnesses.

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

function capped(E,W){
 const C=critical(E),P=gapPot(E,W),Q=[[0,0]],seen=new Map([[0,0]]),T=[];
 for(let i=0;i<Q.length;i++){
  const [a,k]=Q[i];T[i]=[];
  for(let g=0;g<4;g++){const b=E[a][g];if(b<0)continue;
   const h=C.is(a,g+1)?k+1:0;if(h===4)continue;
   const key=4*b+h;let z=seen.get(key);if(z===undefined){z=Q.length;seen.set(key,z);Q.push([b,h]);}
   T[i].push([z,P[b]-P[a]-W[g],g+1]);
  }
 }
 return {Q,T,pump:seen.get(4*2813+3)};
}
function grades(H,q){
 const {Q,T}=H,N=Q.length*q,P=new Int32Array(N).fill(-1000000);P[0]=0;
 let steps=-1;
 for(let i=0;i<N;i++){
  let ch=0;
  for(let a=0;a<Q.length;a++)for(let r=0;r<q;r++)if(P[a*q+r]>-1000000)
    for(const [b,s] of T[a]){
     const z=b*q+(r+s)%q, w=P[a*q+r]+q-14*s;
     if(w>P[z]){P[z]=w;ch=1;}
    }
  if(!ch){steps=i;break;}
 }
 if(steps<0)throw Error("positive cycle");
 const C=Array(q).fill(-1000000);
 for(let i=0;i<P.length;i++)C[i%q]=Math.max(C[i%q],P[i]);
 const H0=C.map((c,b)=>Math.max(...C.map((x,r)=>Math.floor((x+14*(b-(b+q-r)%q))/q))));
 return {P,C,steps,H0};
}
function bestSkeleton(G,B,pumpOnly=false){
 const M=new Map(),vis=new Set(),{T,pump}=G;
 function d(a,b,p){
  p=p||a===pump;const k=[a,b,+p].join(":");
  if(M.has(k))return M.get(k);if(vis.has(k))throw Error("cycle");
  vis.add(k);let w=(p||!pumpOnly)?0:-1e6;
  for(let [z,s,g] of T[a])if(s<=b)w=Math.max(w,1+d(z,b-s,p));
  vis.delete(k);M.set(k,w);return w;
 }
 return d(0,B,false);
}

function pumpGrades(H,q,pumpMode,den,num){
  const {Q,T,pump}=H, factor=pumpMode===1?2:1,N=Q.length*q*factor,P=new Int32Array(N).fill(-1000000);P[0]=0;
  for(let k=0;k<100;k++){
   let ch=0;
   for(let a=0;a<Q.length;a++)for(let f=0;f<factor;f++)for(let r=0;r<q;r++){
    const x=(a*factor+f)*q+r;if(P[x]<-999000)continue;
    for(let [b,s] of T[a]){
     if(pumpMode===0&&b===pump)continue;
     const t=pumpMode===1&&(f||b===pump)?1:0,y=(b*factor+t)*q+(r+s)%q, v=P[x]+den-num*s;
     if(v>P[y]){P[y]=v;ch=1;}
    }
   }
   if(!ch){
    const C=Array(q).fill(-1000000);
    for(let a=0;a<Q.length;a++)for(let r=0;r<q;r++)C[r]=Math.max(C[r],P[(a*factor+factor-1)*q+r]);
    const H0=C.map((_,b)=>Math.max(...C.map((x,r)=>Math.floor((x+num*(b-(b+q-r)%q))/den))));
    return {k,C,H0};
   }
  }
  return null;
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

const E=fullGapGraph(21),Wa=[-1,-1,3,-1],Wb=[-2,-3,9,-5],A=capped(E,Wa),B=capped(E,Wb);
const pA=grades(A,2), pB=pumpGrades(B,7,1,7,14), qB=pumpGrades(B,7,0,7,13);
if(pA.H0.join()!=="44,45"||pB.H0.join()!=="46,46,47,47,48,48,49"||
   qB.H0.join()!=="43,44,44,45,49,50,50")throw Error("potential envelope");
for(const [H,l] of [[A,[44,45]],[B,[46,46,47,47,48,48,49]]])
 l.forEach((v,b)=>{if(bestSkeleton(H,b,true)!==v)throw Error("pumpable base");});
for(let b=0;b<14;b++){
 const v=b<7?[46,46,47,47,49,50,50][b]:14+pB.H0[b-7];
 if(bestSkeleton(B,b)!==v)throw Error("small exceptions");
}
const X=numeratorStudy(E,Wa,42),Y=numeratorStudy(E,Wb,58);
if(X.some(([b,H,d])=>H!==14*(b>>1)+44+b%2||d!==10*(b>>1)+43))throw Error("gap-share table");
const table=[
 [47,48,48,49,53,54,54],
 [59,63,64,64,65,69,70],
 [74,75,79,80,80,81,85],
 [90,90,91,95,96,96,97],
 [105,106,106,107,111,112,112],
 [116,121,122,122,123,127,128],
 [132,133,137,138,138,139,143],
 [148,148,149,153,154,154,155],
 [163,164,164]
];
for(const [b,H,d] of Y){
 const r=Math.floor(b/7),i=b%7;
 if(d!==table[r][i]||H!==(r?14*r+pB.H0[i]:[46,46,47,47,49,50,50][i]))throw Error("elapsed table");
}
console.log(JSON.stringify({gap:X,elapsed:Y}));
~~~
