# An exact finite automaton for sparse Gilbreath raw reads

Combine the [archived marked all-width inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/37d2053dff357de76e1c29bc5491c8eb5ec07354/abstract-concepts/gilbreath-four-vertex-all-width-contact-inverse.md), [Mersenne omission ladder](https://github.com/eliottcassidy2000/math/commit/cda7252d46a13be7d439b4fecae47aa6da42eb02), and [earlier bounded-run cycle-mean construction](https://github.com/eliottcassidy2000/math/commit/e1829b2aa870fa187ae2434d356561aad6490a32).

Let X=(1+z)^r Y mod z^n, Y the aligned wall word and X an allowed contact word of weight at most k. Optimal adaptive detection equals the minimum size of a fixed read mask hitting every nonzero Y: follow the all-zero transcript for the lower bound. Fixed localization uses the same test with 2k, by splitting a difference of tapes into its two sparse supports. This prices the cap-two observation model, not actual prime sparsity.

Sweep time, deciding read or omit. For each r-bit trailing state, keep the smallest contact weight among nonzero Y histories consistent with the reads (all zero), capped at k+1. Keep the identically zero history separately: it may activate at an omission by appending 1 with immediate cost one. Nonzero histories append 0 at a read or either bit at an omission, add the newly computed inverse coefficient, and shift. Histories with the same state have the same future cost, so the least cost dominates. If any cheap nonzero history reaches trailing state zero, discard the transition entirely: that witness can keep appending zero. At the final boundary require no cheap nonzero histories whatsoever, not just no cleared registers.

This is a finite weighted graph, with initial/accepting state the empty table, read edges costing 1 and omit edges costing 0. The optimum for each n is the minimum length-n return cost. No terminal guard is assumed. For asymptotic density use the minimum cycle mean in the component of the empty table. Every closed walk decomposes into cycles; conversely route to a cheapest cycle, repeat, and route back. Residual lengths are padded by read self-loops at the empty table. This gives an exact rational density, bounded additive error, and a repeated schedule with finite entry and exit guards, for every fixed width and contact budget. This is not claimed efficient in r.

Replay: 220 exact small cases against exhaustive enumeration. The cycle calculation gives width 5 density 1/4 at k=2,3; width 6 density 1/2 at k=2,3; width 7 densities 1/2,1/2,2/3 at k=2,3,4.

```js
function sub(r){let a=[];for(let s=r;;s=(s-1)&r){a.push(s);if(!s)return a;}}
function automaton(r,k){
 const S=1<<r,full=S-1,tail=sub(r).reduce((u,s)=>u+2**s,0)>>>1;
 const pars=Array.from({length:S},(_,x)=>x.toString(2).replace(/0/g,'').length&1);
 const start=Array(S).fill(k+1), names=[start], I=new Map([[start.join(),0]]), E=[];
 for(let v=0;v<names.length;v++){
  const a=names[v],row=[];
  for(let read=0;read<2;read++){
   const b=Array(S).fill(k+1);
   for(let st=1;st<S;st++)if(a[st]<=k)
    for(let y=0;y<=1-read;y++){const x=pars[st&tail]^y,d=((st<<1)|y)&full;b[d]=Math.min(b[d],a[st]+x);}
   if(!read)b[1]=Math.min(b[1],1);
   if(b[0]<=k)continue;
   const key=b.join();if(!I.has(key)){I.set(key,names.length);names.push(b);}
   row.push([I.get(key),read]);
  }
  E.push(row);
  if(names.length>100000)throw Error('too many');
 }
 return E;
}
function bounds(E,n){let d=Array(E.length).fill(Infinity);d[0]=0;let L=[0];for(let i=0;i<n;i++){let c=Array(E.length).fill(Infinity);for(let v=0;v<d.length;v++)if(isFinite(d[v]))for(const [j,w] of E[v])c[j]=Math.min(c[j],d[v]+w);d=c;L.push(d[0]);}return L;}
function slow(r,k,n){let ans=n;const m=sub(r).reduce((u,s)=>u|(1<<s),0),mask=(1<<n)-1;
 for(let O=0;O<=mask;O++){const b=n-O.toString(2).replace(/0/g,'').length;if(b>=ans)continue;let fine=true;
  for(let Y=O;Y;Y=(Y-1)&O){let X=0;for(let i=0;i<n;i++)if(Y>>i&1)X^=m<<i;if((X&mask).toString(2).replace(/0/g,'').length<=k){fine=false;break;}}
  if(fine)ans=b;
 }return ans;
}
function slope(E){
const R=E.map(()=>[]);E.forEach((es,i)=>es.forEach(([j])=>R[j].push(i)));
const keep=[0],mark=new Set(keep);for(let i=0;i<keep.length;i++)for(const j of R[keep[i]])if(!mark.has(j)){mark.add(j);keep.push(j);}
const ID=new Map(keep.map((v,i)=>[v,i])),G=keep.map(v=>E[v].filter(([j])=>mark.has(j)).map(([j,w])=>[ID.get(j),w]));
const C=G.length, T=[Array(C).fill(Infinity)];T[0][0]=0;
for(let i=1;i<=C;i++){const a=Array(C).fill(Infinity);for(let v=0;v<C;v++)for(const [j,w] of G[v])a[j]=Math.min(a[j],T[i-1][v]+w);T.push(a);}
let best=[1,1];for(let v=0;v<C;v++)if(isFinite(T[C][v])){let worst=[-1,1];for(let i=0;i<C;i++)if(isFinite(T[i][v])){const a=T[C][v]-T[i][v],b=C-i;if(a*worst[1]>b*worst[0])worst=[a,b];}if(worst[0]*best[1]<best[0]*worst[1])best=worst;}
const gcd=(a,b)=>b?gcd(b,a%b):a,g=gcd(...best);return [C,best.map(x=>x/g).join('/')];}
let tests=0,demo=[];
for(let r=1;r<=7;r++)for(let k=1;k<=Math.min(4,sub(r).length);k++){
 const E=automaton(r,k),L=bounds(E,130);
 for(let n=1;n<=10;n++){if(L[n]!==slow(r,k,n))throw Error([r,k,n,L[n],slow(r,k,n)]);tests++;}
 demo.push([r,k,...slope(E),L[30],L[60],L[120]]);
}
console.log({tests,demo});
```
