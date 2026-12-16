# Global reciprocal witness charge forces at least 79 changed Moore grid lines

This continues the [77-line two-budget replay](https://github.com/eliottcassidy2000/math/blob/76a9b5ceabeabc0124eff76b4afb0ecd27d516e8/research/moore57-grid-trades-seventy-seven-lines-two-pair-budgets.md) and [two disjoint neighbor banks](https://github.com/eliottcassidy2000/math/blob/78abf9efbec6bd27b23c0a9d857f472065485bcb/research/moore57-77-line-trade-two-disjoint-neighbor-banks.md). Two distinct valid completions of the same marked degree-57 edge grid must differ on **at least 79 rows and columns counted together**. The argument does not assume that a completion exists or establish that the new lower bound is attainable.

The extra step uses the witness packing at every signed edge, not just those incident to a minimum-degree cell. This is a graph-side analogue of the local-to-global step in the [positive radius obstruction for negative coclique cores](https://github.com/eliottcassidy2000/math/blob/4a744d8fc2a4765f6429565f8f113e9d9cb29014/research/moore57-core28-excluded-by-positive-radius.md), not a transfer of its numerical bounds.

## Per-edge reciprocity without a minimum-degree hypothesis

Write s(x) for gain degree, equal to loss degree. The union of the neighbors of y on static lines contains T−d(y) sites (d(y) double-counted in the static rectangle). For a gained edge xy, each of those sites z must be joined to x by a lost path x–w–z in the other completion. The edges yz and wz themselves remain fixed. Distinct sites z require distinct w because y and w have at most one common grid neighbor; no such w shares a row or column with y because same-line grid cells have no common grid neighbor. The lost neighbors in the row and column of y are two distinct sites: those lines must both get lost neighbors to balance the gained edge, and the only intersection is y, which is gained. Thus T−d(y)≤s(x)−2. Reverse the completions for a lost edge. We have, in both directions of every signed edge,
`s(x)+d(y) ≥ T+2.`

## Charge the gain budget

Use q=min s, l=max(0,T+q−55), L=max(l,T+2−q). The new step matters only if a=L−l>0. Put r(x)=s(x)−q, p(x)=d(x)−l, E=sum r, P=sum p=d−nl, and K=max p≤v−l (where v is the smaller number of static lines of either type). Each directed signed edge x→y gives r(x)+p(y)≥a. Sum over both gained and lost edges in both orientations, divide by two, and obtain
```
q(P−an)+(q−a)E + sum r² + sum r p ≥ 0.
```
If S0 is the ordered-pair slack remaining after paying nq² for the gains and the three static-sector pair charges, then 2qE+sum r²≤S0. Also sum rp≤KE. Consequently
```
0 ≤ q(P−an) + S0 + (K−a−q)E.
```
If v≤q+L, the last term is nonpositive, proving **S0≥q(nL−d)**. It is always safe to use at least zero slack. The condition is checked in the replay.

## Exact replay

Keeping the same total d in both pair budgets, replace the old convex changed-pair cost f(d) by f(d)+max(0,q(nL−d)) whenever the condition holds. The static-pair side is unchanged. The replay exhausts 77 and 78; the cited 77-line result already excludes smaller sizes. No relaxed profile at either size passes.
```js
const F=(a,b)=>a<0||(!b&&a)?Infinity:!b?0:(b*Math.floor(a/b)*(Math.floor(a/b)-1)+2*Math.floor(a/b)*(a%b));
function argmin(f,x,y){while(x<y){const k=(x+y)>>1;if(f(k)<=f(k+1))y=k;else x=k+1;}return x;}
const out=[];
for(let r=30;r<=39;r++)for(let c=r;c<=78-r;c++){
 if(r+c<77)continue;
 const u=56-r,v=56-c,S=u*v,T=u+v,A=r*c,S1=u*c,S2=r*v,budget=S*(u-1)*(v-1);
 for(let q=58-r;q<r;q++){
  const l=Math.max(0,T+q-55),L=Math.max(l,T+2-q);
  if(q*L+l>S)continue;
  let mn=Infinity,mx=0;
  for(let n=q*q+1;n<=A;n++){
   const cap=n*(n-1)-F(n,r)-F(n,c)-n*q*q;
   const d0=n*l+2*q*(L-l),d1=n*v;if(d0>d1)continue;
   const f=d=>F(d,S)+F(n*u-d,S1)+F(n*v-d,S2);
   const ff=d=>f(d)+(L>l&&v<=q+L?Math.max(0,q*(n*L-d)):0);
   const dm=argmin(ff,d0,d1);if(ff(dm)>cap)continue;
   let x=d0,y=dm;while(x<y){let k=(x+y)>>1;if(ff(k)<=cap)y=k;else x=k+1;}const dl=x;
   x=dm;y=d1;while(x<y){let k=Math.ceil((x+y)/2);if(ff(k)<=cap)x=k;else y=k-1;}const dh=x;
   for(let h=0;h<=S*(v-1);h+=2){
    const w=S*(57-T)+h,b=F(h,S)+F(S*(u-1)-h,S1)+F(S*(v-1)-h,S2)+h;
    if(b>budget)continue;
    const a=Math.max(dl,w-(A-n)*v), z=Math.min(dh,w,n*v);
    if(a>z)continue;
    if(L>l){const E=Math.floor((cap-f(argmin(f,a,z)))/(2*q+1)),H=Math.floor((z-n*l)/(L-l));if(q*(n-E)>q*H+E)continue;}
    const g=d=>F(w-d,A-n)+(d>=n*L?F(d,n):F(2*q*L,2*q)+F(d-2*q*L,n-2*q));
    if(b+g(argmin(g,a,z))<=budget){mn=Math.min(mn,n);mx=Math.max(mx,n);break;}
   }
  }
  if(mx)out.push([r,c,q,mn,mx]);
 }
}

if(out.length)throw Error(JSON.stringify(out));
```
