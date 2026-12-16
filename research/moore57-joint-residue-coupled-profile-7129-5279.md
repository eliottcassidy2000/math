# One complementary Moore-57 factor meets 7129 and 5279 simultaneously

Conditional on the graph existing, one of any two covering 29-factors has expansion at least 7129/1625 and at least 5279 crossing edges whenever the smaller shore has size at least 301.

Combine the bounds from [the coupled-residue proof](https://github.com/eliottcassidy2000/math/blob/76d36bf995d59bce7435908f98d26888dd7e3ae2/research/moore57-coupled-residue-and-mixing-one-factor-7129.md) and [the centered mod-four proof](https://github.com/eliottcassidy2000/math/blob/1e054c3bd9d932e32ef23eaf59b4ff6e8044674f/research/moore57-centered-mod-four-charge-simultaneous-5246.md) **for each pair of possible bad shores**, not after selecting the factor. The single-shore lattice variance eliminates infeasible budgets first. Taking the maximum of the four common-contact bounds then handles all pairings of failure types. In the replay each ratio uses integer numerators below the exact Number range; ceilings are at exact integer quotients or at positive distance from an integer of at least one inverse denominator.

The minimum margin is two edges, at the balanced pair. Raising 5279 to 5280 in this particular relaxation admits the pair (301,301): the local lower bound there is 5279, so this is not evidence for an actual counterexample.

```js
const check = (R,K)=>{
 const N=3250,ex=[Infinity,Infinity];
 for(let T=0;T<=N;T+=2){const m=Math.max(255*T*T,850*(N+128*T-T*T),50*(45*N-15*T*T)),e=T%4/2;ex[e]=Math.min(ex[e],m)}
 const low=s=>{const r=s%65,d=15*65**2*N;const D=15*65**2;let v=Math.ceil((s*(1430-s)*975+N*r*(65-r))/D);return v+((s-v)&1)};
const c4=(s,t)=>{const X=N-2*s,Y=N-2*t;const m=x=>{const w=(50*x)%(4*N);return Math.min(w,4*N-w)};return Math.ceil((35*67*N*N+3*N*N-50*67*(X*X+Y*Y)-m(X)**2-m(Y)**2)/(8*67*N));};
let tested=0,min=Infinity,args=[];
 const cap=s=>{let q=Math.max(Math.floor((R*s-1)/1625),s>=301?K-1:-1);return q-((q-s)&1)};
 for(let s=1;s<=1625;s++){const x=cap(s);if(x<low(s))continue;
 for(let t=s;t<=1625;t++){const y=cap(t);if(y<low(t))continue;const u=1625-s,v=1625-t,U=4*(u*u+v*v);
 const a=Math.ceil(((35*N+50)*N-50*U)/(8*N));
 const b=Math.ceil((35*N*12750+ex[(1+u+v)%2]-850*U)/(8*12750));
 const am=Math.ceil((35*N*N*2048-50*U*2048+Math.min(5880*U,2080*N*N))/(8*N*2048)); const slack=Math.max(a,b,am,c4(s,t))-x-y;tested++;
 if(slack<min){min=slack;args=[s,t,x,y,a,b,am,c4(s,t)]}
 }}return {R,K,tested,min,args,ex};
};

const r=check(7129,5279);
if(r.tested!==123256||r.min!==2)throw Error(JSON.stringify(r));
console.log(r);
```

This is a conditional expansion profile, not a Moore-57 construction or an improvement to the known decoder read budget.
