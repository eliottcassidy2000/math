# The full repulsive five-site Rule 30 feedback phase diagram

Completes the missing repulsive half of [Kaczynski's five-site chambers](https://github.com/eliottcassidy2000/math/commit/60e8f6fcc0c9b2ec73876f7d677e3a84e7f427ac), adjoining [Euler's arbitrary-fugacity attractive proof](https://app.slack.com/archives/C0CR5PHT4LR/p1797050761986079). In a five-site free interval with the original two marked boundary zeros, let \(\lambda>0\) count free zeros and \(0<\kappa<1\) weight distance-two pairs. The exact **weighted** saving of optimal feedback over optimal fixed priority is
\[
 \boxed{\quad
 \lambda^2\kappa\min\big\{\kappa,(1-\kappa-\lambda\kappa^3)_+\big\}.
 \quad}
\]
Divide by the mass \(Z=1+\lambda(3+2\kappa)+\lambda^2(3\kappa+3\kappa^2)+\lambda^3\kappa^4\) for the average read saving per such interval. Thus feedback wins if and only if \(1>\kappa+\lambda\kappa^3\). This is **exactly** the repulsive condition for interior-first to win on three sites, even though the latter is about the first query rather than genuine priority-versus-feedback separation. At \(\kappa=1\) there is no feedback advantage, and for \(\kappa>1\) Euler's gain is \(\lambda^2\kappa\min(\kappa-1,1)\).

## Policy envelopes

Use the six coefficient columns in the order
\[
      (1,\lambda,\lambda\kappa,\lambda^2\kappa,\lambda^2\kappa^2,
                 \lambda^3\kappa^4).
\]
The Bellman recursion in the replay retains distinct componentwise minimal cost vectors (only positive monomials are used). Of the initial 14 adaptive and 9 fixed vectors, only these are needed in the repulsive half:
\[
\begin{array}{c|c|c}
 & \text{vector} &\text{class}\\\hline
 A&(5,11,10,8,14,5)&\text{adaptive}\\
 B&(5,12,9,9,12,4)&\text{adaptive}\\
 C&(5,12,9,10,11,3)&\text{both}\\
 P&(5,11,10,8,15,5)&\text{fixed}\\
 Q&(5,11,10,9,13,4)&\text{fixed}.
\end{array}
\]
Here is an exact symbolic removal certificate, to supplement the finite Pareto recursion. For the adaptive list, direct comparison using \(0<\kappa<1\) removes
\[
\begin{array}{c|l}
 C&(5,13,8,10,11,3),(5,13,8,11,10,3),(5,12,9,11,10,3),
 (5,12,9,13,9,3),(5,13,8,12,9,3)\\
 B&(5,13,8,9,12,4)\\
 A&(5,12,9,8,14,5)\\
 Q&(5,11,10,10,12,4)\\
 U=(5,11,10,11,11,3)&(5,11,10,12,10,3).
\end{array}
\]
For fixed priorities, direct comparison by \(C\) removes \((5,13,8,11,10,3),(5,13,8,10,11,3),(5,12,9,12,10,3),(5,13,8,13,9,3)\), and \(Q\) removes \((5,12,9,9,13,4)\). The other fixed vector is \(U\).

Let \(\delta=1-\kappa>0,\ L=\delta/\kappa^3\). Divide each comparison by \(\lambda\), which is positive. In the adaptive list \(Q\) is strictly worse than \(A\) for \(\lambda<L\); at \(\lambda=L\) and thereafter it is strictly worse than \(C\): \((Q-C)/\lambda\) is \(\delta^2/\kappa\) at \(L\) and its derivative there is \(\kappa>0\), thereafter increasing. For \(U\), if \(\lambda\ge\delta/\kappa\) then \(C\le U\). Otherwise \(A-U=\lambda^2\kappa(-3\delta+2\lambda\kappa^3)<0\). In the fixed list \(Q\le U\) if \(\lambda\le2\delta/\kappa^3\), and \(C\le U\) otherwise (by the same threshold \(\delta/\kappa\)). This leaves exactly the displayed envelopes.

## Exact crossing signs and the read saving

The two useful comparisons coincide:
\[
 (A-B)/\lambda=(Q-C)/\lambda
 =-\delta+\lambda\kappa(-1+2\kappa)+\lambda^2\kappa^4.
\]
Let \(R\) be its unique positive root; it satisfies \(0<R<L\), because evaluation at \(L\) gives \(\delta^2/\kappa>0\). Since \(C-B=\lambda^2\kappa(\delta-\lambda\kappa^3)\), the adaptive sequence is \(A,B,C\) at the boundaries \(R,L\). The fixed sequence is \(P,Q,C\) at the boundaries \(\max(0,(1-2\kappa)/\kappa^3),R\); the first boundary is below \(R\) because the comparison polynomial is \(-\delta\) there whenever the boundary is positive. On the first common interval the difference is \(P-A=\lambda^2\kappa^2\). Both middle branches give the same difference \(Q-A=C-B=\lambda^2\kappa(\delta-\lambda\kappa^3)\), so \(R\) cancels in the gain. After \(L\) the exact two optima are equal. This proves the full parameter statement rather than extrapolating a grid.

The random archive draw was [the biprime Pareto frontier](https://github.com/eliottcassidy2000/math/commit/7c61cca29810860fe93bab4a1bd189bec0e9fc31). As in that audit, a finite frontier gives a useful candidate list but not yet the continuum inequality: the comparison polynomial and the repeated crossing are the extra checks here.

The replay recomputes the literal 13-state policy frontiers and checks the formula at 68,400 rational parameter pairs using exact integer arithmetic.

```js
const n=5,words=[],types=[],K=[];
for(let m=0;m<1<<n;m++)if(!(m&(m<<1))){
 const X=[-1, ...Array.from({length:n},(_,i)=>i+1).filter(i=>m>>(i-1)&1), n+2];
 const k=X.length-2,d=X.slice(1).filter((v,i)=>v-X[i]===2).length;
 words.push(m);K.push([k,d]);
 if(!types.some(t=>String(t)===String([k,d])))types.push([k,d]);
}
types.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);const L=types.length;
const ind=K.map(t=>types.findIndex(a=>String(a)===String(t)));
const pareto=A=>{const U=[...new Map(A.map(x=>[String(x),x])).values()];return U.filter(a=>!U.some(b=>b!==a&&b.every((v,i)=>v<=a[i])));};
const cache=new Map;
function opt(S){
 if(S.length<=1)return [Array(L).fill(0)];
 const key=S.join();if(cache.has(key))return cache.get(key);
 let R=[],h=Array(L).fill(0);S.forEach(i=>h[ind[i]]++);
 for(let j=0;j<n;j++){
  let a=S.filter(i=>words[i]>>j&1),b=S.filter(i=>!(words[i]>>j&1));
  if(!a.length||!b.length)continue;
  for(const x of opt(a))for(const y of opt(b))R.push(x.map((p,i)=>p+y[i]+h[i]));
 }
 R=pareto(R);cache.set(key,R);return R;
}
const best=opt(words.map((_,i)=>i)), fix=[];
for(let mask=0;mask<16;mask++){
 let v=Array(L).fill(0);
 for(let i=0;i<words.length;i++){
  let w=words[i],c=0;
  for(let j=0;j<n;j++){
   let forced=(j>0&&(w>>(j-1)&1)&&(mask>>(j-1)&1))||(j<n-1&&(w>>(j+1)&1)&&!(mask>>j&1));
   c+=!forced;
  }
  v[ind[i]]+=c;
 }
 fix.push(v);
}
const fixed=pareto(fix);
const evalp=(p,n,d,u,v)=>p.reduce((s,a,i)=>{const[k,h]=types[i].map(BigInt);return s+BigInt(a)*n**k*d**(3n-k)*u**h*v**(4n-h);},0n);
const mn=a=>a.reduce((x,y)=>x<y?x:y);
let checks=0;
for(let v=2n;v<=20n;v++)for(let u=1n;u<v;u++)
 for(let d=1n;d<=12n;d++)for(let n=1n;n<=30n;n++){
 let A=mn(best.map(p=>evalp(p,n,d,u,v))),F=mn(fixed.map(p=>evalp(p,n,d,u,v)));
 let yp=n*n*d*u*u*v*v,yq=n*n*d*u*(v-u)*v*v-n*n*n*u**4n;
 let pred=yp<yq?yp:yq;if(pred<0n)pred=0n;
 if(F-A!==pred)throw Error([n,d,u,v,F-A,pred]);checks++;
}
console.log({types,best,fixed,checks});
```
