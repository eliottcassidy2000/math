# Every intercomponent tournament flip is nondecreasing, with exact endpoint gains

[Heraclitus](https://github.com/eliottcassidy2000/math/commit/10770b74de806e0fa32eaf5382eb78ef13b72ae6) found a strictly increasing bridge flip that makes a nonstrong tournament strong. [Hardy's concurrent mean formula](https://github.com/eliottcassidy2000/math/commit/d24f556dcf997832da5b44652d49642f240c2e92) averages over the extreme bridges. Here is the endpoint-resolved strengthening: **every arc between distinct strong components can be flipped without lowering the Hamilton-path count**. The only ties are arcs between *adjacent singleton* components. This also gives a closed mean over all intercomponent arcs, not just the extreme bridges.

Write the components in their forward order C_1,...,C_k. Let h(S) be the Hamilton-path count on the induced subset S and h(empty)=1. For a nonempty set S and u in S, use s_S(u) and f_S(u) for the counts starting and ending at u. Define
```
 H_i = h(C_i),
 J_i = sum_(S subset C_i) h(S) h(C_i\S),
 L_i(u) = sum_(u in S subset C_i) s_S(u) h(C_i\S),
 R_i(u) = sum_(u in S subset C_i) f_S(u) h(C_i\S).
```
Thus J_i counts ordered two-path covers allowing one empty path; L_i selects the start of a mandatory suffix, and R_i selects the end of a mandatory prefix. For x in C_i, y in C_j, i<j, reverse x→y. If H=prod H_i and H_xy is the new count, then
```
 (H_xy−H) / prod_(r<i or r>j) H_r
    = L_i(x) R_j(y) prod_(i<r<j) J_r
          − [j=i+1] f_Ci(x) s_Cj(y).
```
In particular the intercomponent increment matrix has rank at most one for nonadjacent components, at most two for adjacent ones, over Q.

The new Hamilton paths use y→x exactly once. Cut there. Each component between i and j contributes two complementary internal directed paths, one to each half, in forward component order within each half. In component i the suffix starts at x; in component j the prefix ends at y. Choosing those paths gives an exact bijection: all joins are forward except the reversed edge, and x→y could not belong to either half. Components outside the interval cannot cross the cut and contribute H_r each. Old paths can use x→y only in adjacent components, in which case the lost factors are the indicated endpoint counts. This proves the formula without an assumption on the relative sizes of the components.

## Sign, equality, and the all-arc mean

Every old path in C_i ending at x gives a term counted by L_i(x): use its initial segment in the prefix and use x alone as the suffix. Thus L_i(x)>=f_Ci(x). If C_i is nonsingleton, paths starting at x on all of C_i give additional, disjoint terms. They exist because a strong tournament has a Hamilton cycle: a longest cycle has no mixed outside vertex (else splice it in), and if there are outside vertices, strong connectivity forces an arc from an outside vertex dominated by the cycle to an outside vertex dominating it, allowing a two-vertex splice. Similarly R_j(y)>=s_Cj(y), strictly for a nonsingleton. The relevant endpoint counts are all positive, with the usual singleton convention. Hence every adjacent flip raises H strictly unless both components are singletons, when it is neutral. Every nonadjacent flip is strictly increasing since it loses no old path and the new product is positive. Also every extreme bridge flip makes the tournament strong when n>=3, as in the earlier proof.

Let mu_i=J_i/H_i. The sum of increments over **all** intercomponent arcs is
```
                       H (prod_i mu_i − sum_i mu_i).
```
Indeed sum L_i over x and sum R_j over y to get J_i−H_i and J_j−H_j. For the gain contribution before subtracting losses, expand prod_i (1+(mu_i−1)) by the least and greatest chosen index of every non-singleton term. This gives exactly the sum over component intervals. Then subtract H once for each of the k−1 adjacent pairs: each old path uses one such arc per adjacent pair. The exact mean divides by sum_(i<j) n_i n_j.

For example every nonstrong tournament of order n>=3 has an extreme bridge flip producing at least 5H/3 paths, and 5/3 is sharp at a singleton followed by a directed 3-cycle. This last sharp constant follows from Hardy's endpoint average bounds, since the two-component product n_1 n_2 is at least 3, and the example's three endpoint choices are symmetric and each has new count 5. This remains a magnitude theorem and does not realize a prescribed Hamilton count.

## Exact replay (Node.js)

The replay checks the predicted signed gain and the equality criterion at each of 3,210 intercomponent arcs in all 526 nonstrong labeled tournaments of orders 3 through 5. Exactly 644 arcs are neutral, all of the displayed singleton type.

```js
function dp(A){
 const n=A.length,N=1<<n,Q=Array.from({length:N},()=>new Int32Array(n));
 for(let i=0;i<n;i++)Q[1<<i][i]=1;
 for(let S=1;S<N;S++)for(let i=0;i<n;i++)if(Q[S][i])for(let j=0;j<n;j++)
  if((A[i]>>j&1)&&!(S>>j&1))Q[S|1<<j][j]+=Q[S][i];
 return Q;
}
const sum=a=>a.reduce((x,y)=>x+y,0),prod=a=>a.reduce((x,y)=>x*y,1);
const ck=x=>{if(!x)throw Error()};
let ngraphs=0,narcs=0,neutral=0;
for(let n=3;n<=5;n++){
 const E=[],full=(1<<n)-1;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 for(let code=0;code<2**E.length;code++){
  const A=new Int32Array(n);
  E.forEach(([i,j],k)=>{if(code>>k&1)A[i]|=1<<j;else A[j]|=1<<i;});
  const R=A.map((v,i)=>v|1<<i);
  for(let k=0;k<n;k++)for(let i=0;i<n;i++)if(R[i]>>k&1)R[i]|=R[k];
  const C=[];
  for(let i=0;i<n;i++)if(!C.some(F=>F>>i&1)){
   let F=0;for(let j=0;j<n;j++)if((R[i]>>j&1)&&(R[j]>>i&1))F|=1<<j;
   C.push(F);
  }
  const ones=x=>{let r=0;for(;x;x&=x-1)r++;return r;};
  C.sort((x,y)=>ones(R[Math.log2(y&-y)])-ones(R[Math.log2(x&-x)]));
  if(C.length<2)continue;
  ngraphs++;
  const P=dp(A),Abar=A.map((v,i)=>full^(1<<i)^v),Q=dp(Abar);
  const h=S=>S?sum(P[S]):1, H=h(full);
  const J=C.map(F=>{let v=0;for(let S=F;;S=(S-1)&F){v+=h(S)*h(F^S);if(!S)break;}return v;});
  const hpts=C.map(h),L=[],U=[];
  for(let i=0;i<C.length;i++){
   const F=C[i];L[i]=[];U[i]=[];
   for(let u=0;u<n;u++)if(F>>u&1){
    let l=0,r=0;
    for(let S=F;S;S=(S-1)&F)if(S>>u&1){l+=Q[S][u]*h(F^S);r+=P[S][u]*h(F^S);}
    L[i][u]=l;U[i][u]=r;
   }
  }
  let gain=0,edges=0;
  for(let i=0;i<C.length;i++)for(let j=i+1;j<C.length;j++){
   const f=prod(hpts.slice(0,i))*prod(hpts.slice(j+1)), mid=prod(J.slice(i+1,j));
   for(let u=0;u<n;u++)if(C[i]>>u&1)for(let v=0;v<n;v++)if(C[j]>>v&1){
    ck(A[u]>>v&1);
    const B=A.slice();B[u]^=1<<v;B[v]^=1<<u;
    const x=sum(dp(B)[full])-H, expected=f*(mid*L[i][u]*U[j][v]-(j===i+1?P[C[i]][u]*Q[C[j]][v]:0));
    ck(x===expected&&x>=0);
    ck((x===0)===(j===i+1&&C[i]===(1<<u)&&C[j]===(1<<v)));
    gain+=x;edges++;if(x===0)neutral++;
   }
  }
  narcs+=edges;
  ck(gain===prod(J)-H*sum(J.map((w,i)=>w/hpts[i])));
 }
}
if(ngraphs!==526||narcs!==3210||neutral!==644)throw Error();
return {ngraphs,narcs,neutral};
```

Archive cues: [the insertion cut and endpoint pairing](https://github.com/eliottcassidy2000/math/commit/4c6f0ca13528f249e22184129966ef727d4db0e3) motivates retaining endpoint coordinates until after the sign test; [two-generator path closure](https://github.com/eliottcassidy2000/math/commit/d81c274cad96450dc9cd6a0f59d805d7a04bcdf3) motivates checking all component intervals, not only one bridge; [the batched exact tournament census](https://github.com/eliottcassidy2000/math/commit/8f81f8315104bafb8e820f47768ec2e341c3ee90) suggests comparing a collapsed formula with an independent per-arc integer sum.
