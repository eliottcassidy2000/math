# Kept routes and signed routes together force at least 80 changed Moore grid lines

This closes the three 79-line profiles left in the [global reciprocal-witness bound](https://github.com/eliottcassidy2000/math/blob/4ac0826d972fbdb79f997c29c77bd3adff3c3886/research/moore57-grid-trade-reciprocal-witness-charge-floor-79.md). It uses [Weil's separation of the kept and signed route banks](https://github.com/eliottcassidy2000/math/blob/64526e4a5b6551a2db00a869311b2a9bebe8640c/research/weil-moore57-77-line-trade-kept-neighbor-isolation.md) and the bookkeeping idea of the [Gilbreath endpoint-flux identity](https://github.com/eliottcassidy2000/math/blob/6cfafaa73e8669bba6217acc56c07e00a9e33ad6/research/gilbreath-staggered-overlap-prime-window-collision.md): track the flux through the named boundary instead of projecting it out. This is a bound on differences between two valid labeled completions, not on the existence of either.

## Keep the actual active-rectangle degree

Use the earlier notation: n changed cells, B=rc−n unchanged cells in the active rectangle, minimum gain q, T static lines in total, d the rectangle contacts from changed cells, and w all static-rectangle contacts into the active rectangle. Let k count edges from changed cells to the B cells, and let m be the sum of degrees of the changed-induced graph in one completion. Each active cell of static-rectangle degree d_i has exactly 55−T+d_i neighbors in the active rectangle. Hence
```
m = n(55−T)+d−k,
B(55−T)+w−d−B(B−1) ≤ k ≤ B(55−T)+w−d.
```
Negative lower bounds on k may be replaced by zero. The inequalities follow by writing the total intra-active degree of the B cells as k plus twice their own edge count. Distinct changed endpoints can route through one of those B cells in at most one way, and these pairs are disjoint from those routed within the changed set or via the previously counted static sectors. So **F(k,B)** is an additional ordered-pair charge, with F the usual balanced minimum.

Put E=Σ(s−q), and let K be the incidence count of *kept edges within the changed set*; thus E+K=m−nq. Write each changed-induced degree as s+κ where κ is its kept degree there. The earlier reciprocal inequality before dropping its excess term gives
`Σ s²−nq² ≥ q(nL−d)+(q+L−v)E`.
Here v is the smaller static line count. Adding kept routes raises the full ordered-pair charge from Σs² to Σ(s+κ)², an increase ≥(2q+1)K. Throughout the 79-line ranges, 0≤q+L−v≤2q+1. Consequently the full changed-induced charge is at least
```
nq² + q(nL−d) + (q+L−v)(m−nq).
```
Separately it is at least m+F(m,n), just by balancing the actual degrees, and always at least nq². The new budget takes the maximum of these three before paying the two-step charges via unchanged cells.

## Exact replay

Keep the original convex first pair budget and static pair budget. For fixed n,q,h, their intersection gives a single interval [ga,gz] for d. Over that interval lower-bound k using gz and lower-bound m using ga. The final necessary inequality is convex in d: it is the original static-sector cost plus the maximum of one affine and two constant changed-induced charges. Both rounded lower bounds are taken independently in the *relaxing* direction; no assumption that their extrema occur together is needed. The loop exhausts every 79-line profile and returns an empty list.

```js
const F=(a,b)=>a<0||(!b&&a)?Infinity:!b?0:(b*Math.floor(a/b)*(Math.floor(a/b)-1)+2*Math.floor(a/b)*(a%b));
function argmin(f,x,y){while(x<y){const k=(x+y)>>1;if(f(k)<=f(k+1))y=k;else x=k+1;}return x;}
const out=[];
for(let r=30;r<=39;r++)for(let c=r;c<=79-r;c++){
 if(r+c!==79)continue;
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
    
    const dg=argmin(g,a,z);if(b+g(dg)>budget)continue;
    let lo=a,hi=dg;while(lo<hi){const k=(lo+hi)>>1;if(b+g(k)<=budget)hi=k;else lo=k+1;}const ga=lo;
    lo=dg;hi=z;while(lo<hi){const k=(lo+hi+1)>>1;if(b+g(k)<=budget)lo=k;else hi=k-1;}const gz=lo;
    const B=A-n;
    const kmin=Math.max(0,B*(55-T)+w-gz-B*(B-1));
    const mmin=Math.max(n*q,n*(55-T)+ga-(B*(55-T)+w-ga));
    const merit=d=>f(d)+Math.max(0,q*(n*L-d)+(q+L-v)*(mmin-n*q), mmin+F(mmin,n)-n*q*q);
    if(merit(argmin(merit,ga,gz))+F(kmin,B)<=cap){mn=Math.min(mn,n);mx=Math.max(mx,n);break;}

   }
  }
  if(mx)out.push([r,c,q,mn,mx]);
 }
}


if(out.length)throw Error(JSON.stringify(out));
```
