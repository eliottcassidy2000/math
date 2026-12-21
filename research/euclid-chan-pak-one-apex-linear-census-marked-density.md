# Linear one-apex gap scan and the limiting number of marked witnesses

Start with the [complete one-apex chart](https://github.com/eliottcassidy2000/math/blob/521894a110ccb23a0da515ef348b7c907b387a1b/research/chan-pak-all-one-apex-width-gap-complete-census.md). Put N=2^r, M=N/2, and use its function f_z(x,y), bit reversal R and same-shore weight J. The open chart is 3N/2 < f_z < 9N/4.

## Linear scan

The recurrence implies 0 <= J(u) <= floor(u/2): for the odd step the inductive bounds floor(u/2) and ceil(u/2) sum to u, and the even step only shrinks J. The forward reversal jump is N/4 at even arguments and negative at odd arguments. It follows that each y increment lowers f_z by at least 3N/4: at even y, J does not fall; at odd y, its possible fall is at most y/2 < N/4. So for each fixed z, the first x with f_z > 3N/2 never moves left as y increases. Advance a single cursor, not a fresh binary search.

In addition, no solution has y >= N/3: using x <= N/2-1 and R(y) <= N/2-1 gives f_z <= N²/2 - 3Ny/2 - N/2 + y - 1. In this narrower strip each even x step gains at least 7N/24 - 1 > N/4, using the explicit even J increment at most N/8. At odd x, the reversal helps, the singleton term is unchanged, and any increase of J is at most N/4, so the gain is again greater than N/4. Thus there are at most three x values per y,z in the open gap. The census takes O(N) work.

At r=24, there are **6,291,755** attained values and **6,291,156** missing values among 12,582,911 candidates. There are **10,206,632** marked triples, counting each (x,y,z) separately. The longest missing run has 22 values. The maximal chart multiplicity is 12, achieved at f_z=27,983,550 and 28,501,662. These are chart multiplicities, not counts of tournament isomorphism classes.

## Exact marked-witness asymptotic

The number of triples is
```
(3/2) log(3/2) N + o(N).
```
This does not assert a density of *distinct* attained values.

Write v=y/N and u=v/(1-v). Every possible x differs by O(1) from the smooth curve ψ(y)=Ny/(N-y): divide f_z by N and use the uniform O(N) bound on its correction terms. Losing x or y at the ends of their allowed ranges changes the count by O(1), since the graph crosses each endpoint with derivative bounded above and below.

Let q=2^K be fixed. On x=a mod q, y=b mod q, write A=reverse_K(a)/(2q), B=reverse_K(b)/(2q). Then R(x)/N=A+O(1/q) and R(y)/N=B+O(1/q). Expanding the recurrence gives J(x)=x R(x)/N+O(r), since each bit at position j adds its indicator times ceil(floor(x/2^(j+1))/2). Therefore uniformly within the O(1) strip,
```
f_z/N = (1-v)(x-ψ(y)) -(1+u) A +(1-v) B - z(u+v)/2 + O(1/q+r/N).
```
For each fixed (a,b,z), dropping the error term leaves a moving interval for x of length (3/4)/(1-v), whose position varies continuously with v after subtracting ψ(y).

Here (v,ψ(y)/q mod 1), restricted to y=b mod q and 0<v<1/3, equidistributes with uniform angular coordinate and measure dv for the linear coordinate (normalize counts by N/q). To see it, on any fixed v interval test a nonzero angular Fourier integer h. Index y=b+qj; the derivative in j of hψ(b+qj)/q is h/(1-v)^2, monotone with derivative in v bounded away from zero. Delete the O_h(εN/q+1) indices where the phase increments are within ε of an integer. On each remaining monotone segment, summation by parts using 1/(exp(2πi Δ)-1) bounds the exponential sum by O(ε^-2), independent of N. Normalize, then let ε fall to zero. Fourier approximation on subintervals gives the stated joint equidistribution. Endpoints of the moving intervals have measure zero, and an O(1/q+r/N) thickening changes their mean counts by O(1/q) after summing residues.

In an absolute interval of length l, averaging a uniform angular shift gives l/q points of a fixed x residue class, even when the interval crosses a period seam. Summing over the q² residue pairs and both z yields (3/2) times the integral of dv/(1-v) from 0 to 1/3. Take N to infinity first at fixed q, and then q to infinity. This is the finite-width carry chart's same distinction between marked configurations and their image: the first moment is smooth, while image density still needs collision control.

## Exact replay

```js
const census=r=>{
const N=2**r,M=N/2,R=new Int32Array(M),J=new Int32Array(M);
for(let i=1;i<M;i++){let u=i>>1;R[i]=R[u]/2+(i&1)*M/2;J[i]=J[u]+(i&1)*Math.ceil(u/2);}
const L=1.5*N,U=2.25*N,span=U-L-1,bits=new Uint8Array(span);
let samples=0,steps=0;
for(let z=0;z<2;z++){
 let a=0;
 for(let y=0;3*y<N;y++){
   const c=-N*y+R[y]-J[y]-z*((y+1)>>1),b=N-y;
   while(a<M&&b*a-R[a]-J[a]-z*((a+1)>>1)+c<=L){a++;steps++;}
   if(a===M)break;
   for(let x=a;x<M;x++){
     const v=b*x-R[x]-J[x]-z*((x+1)>>1)+c;
     if(v>=U)break;
     if(v<=L)throw Error("monotone cursor");
     if(bits[v-L-1]===255)throw Error('multiplicity overflow');bits[v-L-1]++;samples++;
   }
 }
}
const mult=Array(16).fill(0);let gap=0,long=0,end=-1,high=0;const maxV=[];
for(let i=0;i<bits.length;i++){const x=bits[i];mult[x]=(mult[x]??0)+1;if(x>high){high=x;maxV.length=0;}if(x===high&&x>0)maxV.push(i+L+1);if(x){if(gap>long){long=gap;end=i+L;}gap=0;}else gap++;}if(gap>long){long=gap;end=U-1;}
return {r,span,samples,steps,mult,long,end,high,maxV};
};
const t=census(24);
if(t.span!==12582911||t.samples!==10206632||t.mult[0]!==6291156||
 t.long!==22||t.high!==12||String(t.maxV)!=="27983550,28501662")throw Error("census");
```
