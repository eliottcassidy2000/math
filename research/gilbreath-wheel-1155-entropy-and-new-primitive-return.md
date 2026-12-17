# Eleven further thins the Gilbreath wheel, but leaves a new return

For the unit-residue shallow sign problem of the [joint-wheel entropy calculation](https://github.com/eliottcassidy2000/math/blob/060902bce3be7614e14423ef336be6d93e41a7d0/research/gilbreath-shallow-joint-wheel-sign-entropy.md), add 11 to 3·5·7. If ρ is the exponential rate for wheel 1155, then

    2^(1/4) < ρ < 1.22838 < 1.27298 < ρ_(105).

The lower inequality is witnessed by a **new primitive return** of length 56 at the state (−2,−2), in the ordered pair of normalized prime residues. In run notation its signs are

    +^7 −^3 +^7 −^22 +^7 −^3 +^7.

It returns to (−2,−2) mod 1155, visits no forbidden residue, exits the four-site corridor and has no earlier return. The [four-site return language](https://github.com/eliottcassidy2000/math/blob/c1e90dbadd35d93a768c875db17ceaa3f130728f/research/gilbreath-four-site-wheel-exact-return-language.md) already has one primitive return of each length 4m. Add this genuinely different return to that uniquely cut code: its primitive generating function is z^4/(1−z^4)+z^56. The unique solution of this function equaling one in (0,1) therefore gives an explicit lower bound by taking its reciprocal. The new return is verified for this finite wheel, not every odd prime.

## Exact upper-bound certificate

The full graph has 230400 states. Its large strongly connected component has 83232 states; precisely two other components branch, both of size ten. Every nonbranching component has growth at most one. For each branching component the replay constructs positive integer weights v and checks Av < (61419/50000)v coordinatewise. Floating-point iterations merely propose weights; the final check uses integer cross-multiplication. This certifies the upper bound regardless of how accurate the approximate eigenvector is. The conclusion counts local sign words and asserts neither consecutive-prime realization nor any finite length cap.

```js
function wheel(M){
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 const U=Array.from({length:M},(_,i)=>i).filter(i=>gcd(i,M)===1),f=U.length,N=f*f;
 const id=new Int32Array(M).fill(-1);U.forEach((x,i)=>id[x]=i);
 const E=new Int32Array(2*N).fill(-1),R=E.slice();
 for(let i=0;i<N;i++){const a=i/f|0,b=i%f;for(let s=0;s<2;s++){const c=id[(2*U[b]-U[a]+2*s-1+2*M)%M];if(c>=0){const j=b*f+c;E[2*i+s]=j;R[2*j+s]=i;}}}
 const mark=new Uint8Array(N),finish=[];
 for(let i=0;i<N;i++)if(!mark[i]){const st=[i];mark[i]=1;
  while(st.length){const v=st.at(-1);let adv=false;for(let s=0;s<2;s++){const j=E[2*v+s];if(j>=0&&!mark[j]){mark[j]=1;st.push(j);adv=true;break;}}if(!adv)finish.push(st.pop());}}
 const cid=new Int32Array(N).fill(-1),sizes=[],comps=[];
 for(let k=N-1;k>=0;k--){const i=finish[k];if(cid[i]>=0)continue;const c=sizes.length,q=[i];cid[i]=c;for(let j=0;j<q.length;j++){const v=q[j];for(let s=0;s<2;s++){let u=R[2*v+s];if(u>=0&&cid[u]<0){cid[u]=c;q.push(u);}}}sizes.push(q.length);if(q.length>1)comps.push([c,q]);}
 comps.sort((a,b)=>b[1].length-a[1].length);
 return {N,E,cid,comps};
}
const M=1155,{N,E,cid,comps}=wheel(M);
if(N!==230400||comps[0][1].length!==83232)throw Error("size");
const branching=[];
for(const [c,V] of comps){
 const T=new Map(V.map((v,i)=>[v,i]));
 const a=Int32Array.from(V,v=>T.get(E[2*v])??-1),b=Int32Array.from(V,v=>T.get(E[2*v+1])??-1);
 if(!a.some((j,i)=>j>=0&&b[i]>=0))continue;
 const n=V.length;branching.push(n);
 let x=new Float64Array(n).fill(1),y=x.slice();
 for(let k=0;k<(n>20?850:300);k++){
   let mx=0;
   for(let i=0;i<n;i++){
     const z=x[i]+(a[i]<0?0:x[a[i]])+(b[i]<0?0:x[b[i]]);
     y[i]=z;if(z>mx)mx=z;
   }
   for(let i=0;i<n;i++)y[i]/=mx;[x,y]=[y,x];
 }
 const Z=Array.from(x,v=>BigInt(Math.max(1,Math.round(1e60*v))));
 for(let i=0;i<n;i++){
   const sum=(a[i]<0?0n:Z[a[i]])+(b[i]<0?0n:Z[b[i]]);
   if(50000n*sum>=61419n*Z[i])throw Error("upper certificate");
 }
}
if(branching.join()!=="83232,10,10")throw Error("branching components");
const signs="+++++++---+++++++----------------------+++++++---+++++++";
const mod=x=>(x%M+M)%M,gcd=(a,b)=>b?gcd(b,a%b):a;
let a=-2,b=-2,out=false;
for(let i=0;i<signs.length;i++){
  [a,b]=[b,mod(2*b-a+(signs[i]==="+"?1:-1))];
  if(gcd(mod(a),M)!==1||gcd(b,M)!==1)throw Error("illegal state");
  if(![1,2,M-1,M-2].includes(b))out=true;
  if(mod(a)===M-2&&b===M-2&&i!==signs.length-1)throw Error("early return");
}
if(signs.length!==56||mod(a)!==M-2||b!==M-2||!out)throw Error("new return");
```
