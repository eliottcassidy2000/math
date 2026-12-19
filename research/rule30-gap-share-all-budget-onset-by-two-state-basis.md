# Exact all-budget gap-share onset: a two-state cancellation

For the width-21 alternating-center strip, the first length after which every residue-class count follows its eventual quasipolynomial, at **gap-share first-potential slack budget B**, is exactly

    onset(B) = 40 + 6 floor(B/2),    B≥0.

This closes the gap-share case left by [the signed fast-band cancellation](https://github.com/eliottcassidy2000/math/blob/33bddadc5368abe1606be06a6d5355db7c8e9e3e/research/rule30-gap-share-all-budget-fast-band-cancellation.md), and proves the [observed formula through budget 86](https://github.com/eliottcassidy2000/math/blob/3745a4f807bfd7901434f02cb23442be339b5d8d/research/rule30-extended-onset-census-elapsed-four-row-law.md) for every budget. Both weights now have all-budget onset laws: the [elapsed-share onset](https://github.com/eliottcassidy2000/math/blob/35e80a46444f13a48a7175e3c1643725ecb99559/research/rule30-elapsed-share-all-budget-exact-onset-via-signed-atoms.md) is 6 floor(B/4)+(44,45,45,46)_(B mod 4).

## The hidden rank-one pair

As in the elapsed proof, let R=(I−zM₀)^−1 be the exact zero-slack transfer and use atoms z R M_s for positive costs s, with terminal series R·1. Each atom is written as a Laurent numerator times the shared factor −1/(1−z^(−4)). This is the common denominator 1−z⁴ with the four powers of z moved into the numerator. At cost 2 the two fast states x=1548 and y=3104 have exact numerator block, in this convention,

    [[z^10,        z^11],
     [z^5−z^9,    z^6−z^10]].

These are not merely their highest monomials. Each row has second entry z times its first. Replace the row basis vector e_x by **e_x+z e_y**, leaving e_y and all other rows unchanged. The combined row in this block is exactly (z⁶,z⁷), so the new atom sends this direction to itself with numerator z⁶ and no remaining y component. The two terms of degree ten cancel **inside the state transfer**. This changes the usable scaling from five orders per slack to three. Implement the same conjugacy on every atom: add z times row y to row x, then subtract z times column x from column y. Add z times the old terminal y entry to the x entry. The initial vector is unaltered because the first-mark state is neither x nor y.

## Exact propagation in four surviving orders

Normalize degree by subtracting 3b at exact slack b. A continuation potential for the transformed atoms, computed from the transformed terminal degrees, stabilizes after three relaxation sweeps with root value **39**. Thus no term can finish at a normalized degree above 39. Discard any arrival whose normalized degree plus its continuation upper bound is below **36**. Only four Laurent orders per state and at most four orders below each atom's top term are required; any lower term cannot contribute to that band.

After transforming and expanding the shared factor, the **entire retained coefficient vector** has period four in exact slack. The replay checks equality at b and b+4 for every b=5,…,21. These are 17 consecutive comparisons, sufficient to propagate indefinitely because the greatest atom cost is 17 and the filtered recurrence is unchanged on translating b. In this band the exact terminal output is empty for odd b; for every even b it has leading normalized degree 39 and coefficient 1. The sign is that of the actual Laurent series, with the common factor expanded at infinity. No leading-term-only inference is used.

Consequently at cumulative budget B the degree at infinity is 39+6 floor(B/2). At odd B the preceding even budget gives that term and the added odd exact cost is strictly below it. Every earlier exact-cost contribution is lower. A denominator (1−z⁴)^j gives global onset one more than the degree at infinity: the first r=j−1 missing binomial terms on each residue vanish, but the top monomial contributes a nonzero omitted term one full additional lap earlier. Therefore the first global onset is precisely 40+6 floor(B/2).

Archive connections: [the actual 1985 endpoint carry](https://github.com/eliottcassidy2000/math/blob/0bb2f0091695831cfa0d47d55f438e17812bfc09/research/gilbreath-exact-endpoint-beats-threshold-outside-eligible-palette.md) illustrated that a coarse equality can hide two compatible lifts; [the marked lattice comparison](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) suggests choosing the basis before the leading read; [Rule 150's joint endpoints](https://github.com/eliottcassidy2000/math/blob/b3d8972d9b2887c05c6df679d95487e16a8d3b2d/research/rule150-whole-language-periods-and-exact-lag-densities.md) illustrate why an exact paired state can be more economical than independent bounds. The conjugacy here is on a finite alternating-center strip. Neither onset law decides whether the actual Rule 30 center eventually alternates.

## Exact Node replay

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


function pairBasis(A,x,y){
 const {T,F}=A;
 function plus(X,Y,shift=0n,c=1n){
   const Q=new Map(X??[]);
   for(const [d,k] of Y??[]){const e=d+Number(shift);Q.set(e,(Q.get(e)??0n)+c*k);}
   return [...Q].filter(([d,k])=>k).sort((a,b)=>a[0]-b[0]);
 }
 const K=T.map(R=>new Map(R.map(([v,s,P])=>[v+":"+s,P])));
 for(const [k,P] of K[y])K[x].set(k,plus(K[x].get(k),P,1n));
 for(const M of K)for(const [k,P] of M)if(k.startsWith(x+":")){
  const q=y+k.slice(k.indexOf(":"));M.set(q,plus(M.get(q),P,1n,-1n));
 }
 return {T:K.map(M=>[...M].filter(([,P])=>P.length).map(([k,P])=>[...k.split(":").map(Number),P])),F:F.map((P,i)=>i===x?plus(P,F[y],1n):P)};
}
function lead(A){return {T:A.T.map(R=>R.map(([v,s,P])=>[v,s,...P.at(-1)])),F:A.F.map(P=>P.at(-1)??[-1000000,0n])};}
function coBound(A,L,num){
 let T=A.T,F=A.F,C=Int32Array.from(F,e=>e[0]);let pass;
 for(let j=0;j<L;j++){
  let q=false;
  for(let i=0;i<T.length;i++)for(const [v,s,d] of T[i])if(C[i]<C[v]+d-num*s){C[i]=C[v]+d-num*s;q=true;}
  if(!q){pass=j;break;}
 }
 return {C,pass};
}

function band(A,B,num,lo){
 const H=lead(A), p=coBound(H,500,num), C=p.C,top=C[0],K=top-lo,V=C.length;
 if(p.pass===undefined)throw Error("no potential");
 function expand(r){
   if(!r.length)return [];const Q=new Map(),m=r.at(-1)[0]-K;
   for(const [d,c] of r)if(d>=m)for(let j=d;j>=m;j-=4)Q.set(j,(Q.get(j)??0n)-c);
   return [...Q].filter(z=>z[1]);
 }
 const T=A.T.map(R=>R.map(([v,s,Q])=>[v,s,expand(Q)])),F=A.F.map(expand);
 const L=Array.from({length:B+1},()=>new Map);L[0].set(0,1n);const out=[];
 for(let b=0;b<=B;b++){
  const X=L[b],U=new Map();
  for(const [k,v] of X)if(v){
   const a=Math.floor(k/(K+1)),d=top-C[a]-k%(K+1);
   for(const [e,y] of F[a])if(d+e>=lo)U.set(d+e,(U.get(d+e)??0n)+v*y);
   for(const [j,s,R] of T[a])if(b+s<=B)for(const [e,y] of R){const h=d+e-num*s;if(h+C[j]<lo)continue;const t=j*(K+1)+top-C[j]-h;L[b+s].set(t,(L[b+s].get(t)??0n)+v*y);}
  }
  for(const [k,v] of X)if(!v)X.delete(k);
  out.push([...U].filter(x=>x[1]).sort((x,y)=>y[0]-x[0]).map(([u,y])=>[u,String(y)]));
 }
 return {L,out,top,K,pass:p.pass,maxslack:Math.max(...A.T.flatMap(r=>r.map(x=>x[1])))};
}
function delta(L){
 return L.slice(2).map((Z,i)=>{let Y=new Map(L[i]);for(const [k,v] of Z)Y.set(k,(Y.get(k)??0n)+v);for(const [k,v] of Y)if(!v)Y.delete(k);return Y;});
}

const E=fullGapGraph(21),A=atomTable(E,[-1,-1,3,-1]);
const B=pairBasis(A,1548,3104),X=band(B,25,3,36);
const same=(U,V)=>U.size===V.size&&[...U].every(([a,c])=>V.get(a)===c);
if(X.top!==39||X.K!==3||X.pass!==3||X.maxslack!==17)throw Error("band certificate");
const p2=B.T[1548].filter(([v,s])=>s===2&&(v===1548||v===3104));
if(p2.length!==1||p2[0][0]!==1548||p2[0][2].length!==1||p2[0][2][0][0]!==6||p2[0][2][0][1]!==1n)
 throw Error("two-state atom");
for(let b=5;b<=21;b++)if(!same(X.L[b],X.L[b+4]))throw Error("full-vector recurrence");
for(let b=0;b<=25;b++)if(b%2?X.out[b].length!==0:X.out[b][0]?.join()!=="39,1")throw Error("leading band at "+b);
console.log(JSON.stringify({potential:X.top,band:X.K+1,recurrence:[5,21],period:4,first:X.out.slice(0,8)}));
~~~
