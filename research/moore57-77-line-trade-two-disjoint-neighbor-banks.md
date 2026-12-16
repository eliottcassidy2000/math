# Two disjoint neighbor banks leave one Moore-57 trade profile at 77 lines

This sharpens the [77-line two-budget replay](https://github.com/eliottcassidy2000/math/blob/76a9b5ceabeabc0124eff76b4afb0ecd27d516e8/research/moore57-grid-trades-seventy-seven-lines-two-pair-budgets.md) using the named-witness perspective of [static witness feedback](https://github.com/eliottcassidy2000/abstract-structures/blob/0edd1dd33cfaf4c167954df1213a006d4290d4a5/abstract-concepts/moore57-static-witness-feedback.md). A 77-line trade between two distinct valid completions on the same marked axes must have **38 changed rows and 39 changed columns (up to transpose), minimum gain 25, and at least 1,410 changed cells**. The replay is a necessary test, not evidence that the remaining profile is attainable or that a degree-57 graph exists.

Write `s(x)` for the gain degree (also the loss degree), `q=min s(x)`, `T` for the total static lines, and `d(x)` for the number of static-rectangle neighbors. As in the earlier [minimum-gain reciprocity proof](https://github.com/eliottcassidy2000/math/blob/e6d12e2f2343e38c7002c0c5064ce362df6ef0de/research/gauss-moore57-trade-73-lines-minimum-gain-reciprocity.md), every cell has `d(x)≥l=max(0,T+q−55)`. Every gained neighbor of a minimum-degree cell has `d(y)≥L=max(l,T+2−q)`. Apply the identical argument with the completions exchanged: **every lost neighbor** of that same cell has the same floor. The two sets of neighbors are disjoint. Thus at least `2q` distinct sites pay `L`; the witness destinations themselves are *not* being counted twice.

There is a global capacity constraint. Let `E0=Σ(s(x)−q)`. The gained graph actually spends `Σ s(x)^2 ≥ nq²+(2q+1)E0` ordered changed pairs, since its edges and nonbacktracking two-step paths do not overlap. Thus if the remaining slack after the three unchanged-sector pair costs is `S0`, then `E0≤floor(S0/(2q+1))`. At least `n−E0` vertices have degree exactly q. When `L>l`, at most `H=floor((d−nl)/(L−l))` vertices can pay L, with `d=Σd(x)`. Each minimum vertex sends 2q signed changed incidences into these high-contact vertices. The recipients have at most `2qH+2E0` total signed incidences. A necessary test is therefore `q(n−E0)≤qH+E0`. This is an incidence count, so edges with both endpoints in both classes do not cause an overlap error.

Applied to each surviving interval `[a,z]` from the original proof, it is safe to replace d by z for the high-site bound and take the maximum pair slack on that interval for excess. These extrema need not occur at the same d: the test deliberately relaxes that constraint. The refined 2q distinguished-site packing is then checked on the same interval.

## Exact replay

Here F is the balanced minimum ordered-pair cost. This replay starts at 76 lines since the linked earlier proof already excludes smaller trades.
```js
const F=(a,b)=>a<0||(!b&&a)?Infinity:!b?0:(b*Math.floor(a/b)*(Math.floor(a/b)-1)+2*Math.floor(a/b)*(a%b));
function argmin(f,x,y){while(x<y){const k=(x+y)>>1;if(f(k)<=f(k+1))y=k;else x=k+1;}return x;}
const out=[];
for(let r=30;r<=38;r++)for(let c=r;c<=77-r;c++){
 if(r+c<76)continue;
 const u=56-r,v=56-c,S=u*v,T=u+v,A=r*c,S1=u*c,S2=r*v,budget=S*(u-1)*(v-1);
 for(let q=58-r;q<r;q++){
  const l=Math.max(0,T+q-55),L=Math.max(l,T+2-q);
  if(q*L+l>S)continue;
  let mn=Infinity,mx=0;
  for(let n=q*q+1;n<=A;n++){
   const cap=n*(n-1)-F(n,r)-F(n,c)-n*q*q;
   const d0=n*l+2*q*(L-l),d1=n*v;if(d0>d1)continue;
   const f=d=>F(d,S)+F(n*u-d,S1)+F(n*v-d,S2);
   const dm=argmin(f,d0,d1);if(f(dm)>cap)continue;
   let x=d0,y=dm;while(x<y){let k=(x+y)>>1;if(f(k)<=cap)y=k;else x=k+1;}const dl=x;
   x=dm;y=d1;while(x<y){let k=Math.ceil((x+y)/2);if(f(k)<=cap)x=k;else y=k-1;}const dh=x;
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

if(JSON.stringify(out)!=="[[38,39,25,1410,1482]]")throw Error(JSON.stringify(out));
```

The next test can keep the static-neighbor columns individually: if H and H′ are the original completions and B is their common incidence to unchanged cells, then (H−H′)B=0, as Ramanujan noted. The degree bound above uses the named disjointness of gained/lost *neighbors* and does not enforce each of those column equalities in the replay.
