# A one-sided cut prices a fresh terminal gap before a right collar exists

[Fermat's endpoint-aware symmetric shells](https://github.com/eliottcassidy2000/math/blob/a237768c965ba08f06ea42bbdb0635c8d6bb36f6/research/fermat_gilbreath_nested_rib_endpoint_budget_20261214.md) leave a new rightmost gap uncharged until a right collar arrives. Here a *left cut* charges it immediately, and charges all nearby origins in a single dynamic program. Use [Hadamard's frozen sibling prices](https://github.com/eliottcassidy2000/math/blob/b34fb2fa6a87ac10c5879498862220379fefddbc/research/gilbreath_marked_provenance_exit_toll_20261214.md) and [Weil's shortest-path deficit](https://github.com/eliottcassidy2000/math/blob/21a89b44234d7a7cfd6bbd9c045760f2930643d5/research/weil_gilbreath_saturated_spine_distance_and_rib_bypass_20261214.md). This is a finite actual-prime certificate and a general exact cut formula, not a global conjecture proof.

## One-sided lens

Write h(i,j) for the cell of the interval [i,j], and g_j=h(j,j). Start at [0,B]. A backward path drops the left or right endpoint and pays the height of the sibling interval not chosen. For each named origin j, its possible contribution to the root is g_j minus the cheapest cost of a backward path from [0,B] to [j,j]; the maximum of these contributions is the root height.

Fix a cut 1≤a≤B, and consider only origins j≥a. Every path to one of them must delete a−1 once. If its right endpoint at that step is b, the entrance is [a,b] and the skipped sibling is [a−1,b−1]. Drop all earlier charges but pay this one. The exact minimum of the remaining price over paths in this relaxed suffix is

    C(i,j) = min(
        h(a−1,j−1)                if i=a,
        C(i−1,j) + h(i−1,j−1)      if i>a,
        C(i,j+1) + h(i+1,j+1)      if j<B
    ).

Missing terms are infinite. Compute in decreasing interval width. This gives a certified origin upper bound g_j−C(j,j) for all j≥a. It is exact for the *relaxation* that grants free access to every admissible interval [a−1,b]; the real prefix does not get this free access. A negative upper bound for one origin is allowed and says that origin cannot account for a nonnegative apex. Combining with a different certificate is pointwise minimum of bounds for each origin, not addition of possibly duplicated charges. Take the maximum over all origins only after this minimum. Cost is O(L²) per prefix for L=B−a+1, and the input cells have depth at most L (the recurrence itself uses no deep wall cells). For the terminal origin, b must be B throughout, so the cut is simply a consecutive segment of its unique left-deletion path.

## First 40,000 consecutive-prime half-gaps starting at 3

For L=32, the 39,968 prefixes with a proper cut contain 35,563 terminal origins whose raw half-gap exceeds 1. The cut excludes 35,503 of those from contributing above 1; **60 remain unscreened**. Across the last 32 slots it excludes 1,071,270 of 1,137,900 eligible origin-prefix pairs. These counts are not numbers of proved wall prefixes, since other origins can still contribute.

Against Fermat's centered endpoint-dependent shells (radius 16), the combined upper bound improves **496** prefixes; the largest improvement is 17. When the prefix first ends at prime **370,373**, its terminal half-gap is **56**, the one-sided lens reduces that origin's possible contribution to **2**, and the combined bound on the apex drops **56→39** because older origins still need attention. The final bound at prime 479,951 is unchanged at **46**. The first 2,501 wall prefixes also replayed directly. The next test is to advance the cut toward the wall without losing the names of the older high-score origins. A higher count of marked runs alone does not do this.

```js
function lens(N=40000,L=32) {
const M=500000,s=new Uint8Array(M+1),p=[];for(let x=2;x*x<=M;x++)if(!s[x])for(let y=x*x;y<=M;y+=x)s[y]=1;
for(let x=3;x<=M&&p.length<=N;x+=2)if(!s[x])p.push(x);
const g=p.slice(1).map((x,i)=>(x-p[i])/2),D=[Int32Array.from(g)];for(let k=1;k<=L;k++)D.push(Int32Array.from({length:N-k},(_,i)=>Math.abs(D[k-1][i+1]-D[k-1][i])));
const cap=new Int32Array(N), mat=new Int32Array(L*L);let cand=0,pass=0,lastAll=0,lastEligible=0,lastPass=0,max=0,best=null;let strict=0,tailgt=0, parityPass=0;const bins=[]; const acts=g.map(()=>[]), pen=new Int32Array(N), hist=new Int32Array(1+Math.max(...g));let mx=0,old=0,newer=0,boost=0,maxBoost=0,point,record; for(let j=1;j<N-1;j++)for(let t=1;t<=Math.min(j,N-j-1,16);t++){let c=Infinity;for(let k=t-1;k<=2*t-2;k++)c=Math.min(c,D[k][j-t],D[k][j+t-k]);if(c)acts[j+t].push([j,c]);} const bump=B=>{hist[g[B]]++;mx=Math.max(mx,g[B]);for(const [j,c] of acts[B]){hist[Math.max(0,g[j]-pen[j])]--;pen[j]+=c;hist[Math.max(0,g[j]-pen[j])]++;}while(!hist[mx])mx--;}; for(let B=0;B<L;B++)bump(B);
const exact=g.slice(0,2501);const actual=[];for(let k=exact.length;k;k--){actual.push(exact[0]);for(let i=0;i<k-1;i++)exact[i]=Math.abs(exact[i+1]-exact[i])}
for(let B=L;B<N;B++){
bump(B);old=mx;const a=B-L+1; mat.fill(1e9);let U=0, TU=0;
for(let w=L-1;w>=0;w--)for(let i=0;i<L-w;i++){const j=i+w,k=i*L+j;
let best=i===0?D[w][a-1]:1e9;
if(i>0)best=Math.min(best,mat[k-L]+D[w][a+i-1]);
if(j<L-1)best=Math.min(best,mat[k+1]+D[w][a+i+1]);
mat[k]=best;
}
for(let j=0;j<L;j++)hist[Math.max(0,g[a+j]-pen[a+j])]--;
let u=0;for(let j=0;j<L;j++){
const q=g[a+j], c=q-mat[j*L+j];
u=Math.max(u,Math.min(Math.max(0,c),Math.max(0,q-pen[a+j])));TU=Math.max(TU,c);U=Math.max(U,q);
if(q>1){cand++;if(c<=1)pass++;}
}
let left=old;while(left>0&&!hist[left])left--;newer=Math.max(u,left);for(let j=0;j<L;j++)hist[Math.max(0,g[a+j]-pen[a+j])]++;
if(newer<old){boost++;if(old-newer>maxBoost){maxBoost=old-newer;point={B,end:p[B+1],old,newer};}}
if(B===31543)record={g:g[B],candidate:g[B]-mat[L*L-1],old,newer};
if(B<actual.length&&newer<actual[B])throw Error('combined bad');
const gc=g[B],c=gc-mat[L*L-1];if(gc>1){lastEligible++;if(c<=1)lastPass++;}if(c<=1)lastAll++;
if(TU<=1)tailgt++;
if(TU<U){strict++;if(U-TU>max){max=U-TU;best={B,end:p[B+1],U,TU,tail:g.slice(a,B+1)}}}
if(B<actual.length&&Math.max(...g.slice(0,a),TU)<actual[B])throw Error("bad");
if(B===N-1)bins.push({gc,c,U,TU});
}
return {n:N,L,cand,pass,lastAll,lastEligible,lastPass,tailgt,strict,max,best,bins,old,newer,boost,maxBoost,point,record};
}
console.log(lens(40000,32));
```
