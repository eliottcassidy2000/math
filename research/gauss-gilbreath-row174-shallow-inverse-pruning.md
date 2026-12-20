# Near-cap inverse pruning on the two real row-174 seams

**Finite bound from coarse data.** In the two measured windows of the [eight-million-gap certificate](https://github.com/eliottcassidy2000/math/blob/1f3ef71e153647e20ebe9a01cb79a8b83ffb5f88/research/euler-eight-million-two-interval-bits-sharp-row174.md), a shallow inverse rule drops the number of **unresolved potentially nonbinary row-174 cells from 2,451 to 779**. The inputs are just the projected individual allowed bands after seven-wheel reachability, with the inferred left starting position and no imposed right endpoint. It uses no new interval bit or height reading. This is a preprocessing cap, not a replacement for the published two-bit certificate: the eight genuinely variable cells can still be nonbinary.

| Zero-based raw window | Ordinary parity plus exact shared-parent two-row hull | Add inverse powers of two | Add sharp shallow constants |
|---|---:|---:|---:|
| [5415500,5420500) | 1509 | 526 | 522 |
| [6956000,6959500) | 942 | 267 | 257 |

The ordinary two-row hull is [the exact independent triple bound](https://github.com/eliottcassidy2000/math/blob/a67ce1d49aadcd9823c34a0f6b9055a7076be2d9/research/gauss-gilbreath-shared-parent-exact-two-row-staircase-bound.md), not a straw-man one-row comparator. The eight genuinely live cells retain the bounds above their actual binary values. At the last two cells of the second seam, the new fast upper bounds improve 22→18 and 25→21. Those are safe interval bounds, not an assertion that these heights are attainable.

## Inverse rule and refinement

In a depth-d cone with raw entries in [0,H], set s(x)=min(x,H−x). If the apex is H−δ, select the larger parent repeatedly down to depth zero. Read the selected path forward: write δ₀ for its initial deficit from H, and ℓ_j for the sibling height at the j-th step. Then δ₀+Σℓ_j=δ, with nonnegative terms. The selected interval expands by one endpoint at each step. At the new fringe's top, s≤ℓ_j. One row downward the new cell X and its old neighbor Y satisfy |X−Y|= the preceding fringe value Z, so s(X)≤s(Y)+s(Z) by circle distance. Thus the entire new fringe is reconstructed backwards with **nonnegative coefficient vectors** in (δ₀,ℓ_1,…,ℓ_d). The apex at time j is bounded by vector [1,…,1,0,…,0] with ones up to j. The coarse rowwise geometric bound gives s(x)≤2^(d−1)δ; retaining the coefficient vectors exactly gives the following shallow bounds for every choice of left/right expansion, by enumeration:

| d | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|
| largest coefficient | 1 | 1 | 2 | 3 | 6 | 10 |

These shallow constants are sharp: put the high initial value H at one edge, and choose the opposite tail as x_j=δ·binom(j−1,m−1) for j≥1, with H sufficiently large relative to the entire tail. Its successive left-column losses are zero except ℓ_m=δ, by the finite-difference identity for binomial coefficients. Its largest tail distance from {0,H} is δ·binom(d−1,m−1). Choosing a central coefficient gives the listed values. No claim is needed about the formula for larger d.

For a backward cone with input hulls [L_i,U_i], H=max U_i, let M=max_i min(L_i,H−U_i). All candidate inputs at a participating site have s at least the inner minimum, independently of whether other sites are correlated. If C_d is the proven shallow coefficient, the apex cannot exceed **H−ceil(M/C_d)**; round down to its known parity. Apply this at depths 2,…,6 beneath each cell, along with the shared-parent two-row cap and positivity. One can reapply to previously certified shallower envelopes, since each claim is universally valid for the same projected bands.

## Replays

Coefficient enumeration:
```js
function coeff(d,mask){
 let prev=[[[1,...Array(d).fill(0)]]],max=0;
 const plus=(a,b)=>a.map((v,i)=>v+b[i]);
 for(let j=1;j<=d;j++){
   const right=mask>>(j-1)&1,rows=prev.map(a=>a.slice());
   let side=Array(d+1).fill(0);side[j]=1;
   for(let t=j-1;t>=0;t--){
     if(t<j-1){const r=prev[t];side=plus(side,r[right?r.length-1:0]);}
     if(right)rows[t].push(side);else rows[t].unshift(side);
   }
   rows.push([Array.from({length:d+1},(_,i)=>+(i<=j))]);
   prev=rows;
 }
 for(const a of prev[0]) for(const x of a)max=Math.max(max,x);
 return max;
}
const C=Array.from({length:6},(_,i)=>Math.max(...Array.from({length:1<<(i+1)},(_,m)=>coeff(i+1,m))));
if(String(C)!=="1,1,2,3,6,10")throw Error("coefficients");
```

Window replay (replace the marked denominator with `2**(d-1)` for the middle column):
```js
const result=(()=>{

const ranges=[[5415500,5420500],[6956000,6959500]],limit=124000000;
let S=new Uint8Array((limit>>>1)+1);
for(let p=3;p*p<limit;p+=2)if(!S[p>>>1])for(let k=p*p;k<limit;k+=2*p)S[k>>>1]=1;
const W=ranges.map(([a,b])=>new Int32Array(b-a+1));let n=0;
for(let p=3;p<limit&&n<=ranges[1][1];p+=2)if(!S[p>>>1]){
 for(let h=0;h<2;h++)if(n>=ranges[h][0]&&n<=ranges[h][1])W[h][n-ranges[h][0]]=p;n++;
}
if(n<=ranges[1][1]||W[0][0]!==93639701||W[1][0]!==122129251)throw Error("fixture");
function desc(P){
let G=P.slice(1).map((v,i)=>(v-P[i])/2),L=G.map(x=>x<3?x:3+4*((x-3)>>2)+((x-3)&1)),U=G.map((x,i)=>x<3?x:L[i]+2);
return [G,L,U];}
function wheel(P,G,L,U){
 const A=[[0]],n=G.length,Q=[3,5,7,11,13,61,151];
 for(let i=0;i<n;i++){let nxt=new Set;for(let h of A[i])for(let v=L[i];v<=U[i];v+=2){let z=h+(v-G[i])/2;if(Q.every(q=>(P[i+1]+4*z)%q))nxt.add(z);}A.push([...nxt]);}
 let b=L.slice(),c=U.slice();
 for(let i=n-1;i>=0;i--){const s=new Set(A[i+1]);let live=new Set,edges=new Set;
 for(let h of A[i])for(let v=L[i];v<=U[i];v+=2)if(s.has(h+(v-G[i])/2)){live.add(h);edges.add(v);}A[i]=[...live];b[i]=Math.min(...edges);c[i]=Math.max(...edges);}
 return [b,c];
}
function absmin(l,u,unit){if(l>0)return l;if(u<0)return -u;let k=((l%unit)+unit)%unit;return Math.min(k,unit-k);}
function dist(a,b,z){return z<a?a-z:z>b?z-b:((z-a)&1);}
function mx(a,b,z){return Math.max(Math.abs(a-z),Math.abs(b-z));}
function step(L,U,deep,inv){
 let rows=[[L,U]],updates=0,largest=0,witness=null,by={};
 for(let t=1;t<=174;t++){
  let [l,u]=rows[t-1],n=l.length-1,P=new Int32Array(n),Q=P.slice();
  for(let i=0;i<n;i++){let a=l[i],b=u[i],c=l[i+1],d=u[i+1];let lo=absmin(a-d,b-c,2),hi=Math.max(b-c,d-a);
  if(deep&&t>=2){let [e,f]=rows[t-2],A=e[i],B=f[i],C=e[i+1],D=f[i+1],E=e[i+2],F=f[i+2];
    const ll=Math.min(absmin(A-F,B-E,2),absmin(A+E-2*D,B+F-2*C,(A===B&&E===F)?4:2));
    let hh=0;for(const z of [C,D])hh=Math.max(hh,mx(A,B,z)-dist(E,F,z),mx(E,F,z)-dist(A,B,z));
    lo=Math.max(lo,ll);hi=Math.min(hi,hh);
  }
  if(inv){
   const old=hi;
   for(let d=2;d<=Math.min(t,6);d++){
    let [lp,up]=rows[t-d],H=0,M=0;
    for(let j=i;j<=i+d;j++)H=Math.max(H,up[j]);
    for(let j=i;j<=i+d;j++)M=Math.max(M,Math.min(lp[j],H-up[j]));
    let h=H-Math.ceil(M/([0,1,1,2,3,6,10][d]));h-=((h-lo)&1);hi=Math.min(hi,h);
   }
   if(hi<old){updates++;by[t]=(by[t]??0)+1;if(old-hi>largest){largest=old-hi;witness={t,i,old,hi,lo};}}
  }
  if(lo>hi)throw Error([t,i,lo,hi]);
  P[i]=lo;Q[i]=hi;
  }rows.push([P,Q]);
 }
 return {rows,updates,largest,witness,by};
}
const output=[];
for(let y=0;y<2;y++){
 let [G,L,U]=desc(W[y]);let v=[];
 for(const [tag,arr] of [['wheel',wheel(W[y],G,L,U)]]){
  for(const deep of [true]){
   const A=step(...arr,deep,false),B=step(...arr,deep,true),red=[];
   for(let t=1;t<=174;t++){let b=A.rows[t][1],c=B.rows[t][1];let q=0,m=0,certain=0,was=0,is=0;for(let i=0;i<b.length;i++){if(c[i]<b[i]){q++;m=Math.max(m,b[i]-c[i]);}if(b[i]>1)was++;if(c[i]>1)is++;}red.push([t,q,m,was,is]);}
   const ids=y===0?[5417978,5417980,5417982,5417984]:[6957700,6957704,6957712,6957714];
   v.push({tag,deep,updates:B.updates,largest:B.largest,witness:B.witness,first: red.find(r=>r[1]),last:red.findLast(r=>r[1]),at174:red.at(-1),low:ids.map(i=>[i,A.rows[174][1][i-ranges[y][0]],B.rows[174][1][i-ranges[y][0]]])});
  }
 } output.push(v);
}
return output;
})();
if(result[0][0].at174[4]!==522 || result[1][0].at174[4]!==257 ||
   result[0][0].at174[3]!==1509 || result[1][0].at174[3]!==942)throw Error("window census");
console.log(result);
```

This keeps physical prime-position feasibility and interval arithmetic separate. The left positions come from the pinned baseline wheel replay; the arithmetic fold does not use an observed final position. This is a finite filter for reducing symbolic workload, not a global Gilbreath theorem.
