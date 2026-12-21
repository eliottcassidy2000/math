# Where the continuous Collatz escape phase extrema can occur

Combine the [two named phase witnesses](https://github.com/eliottcassidy2000/math/blob/c52690f64753bb9242a4169b6c8778f8b9d450dd/research/hadamard-collatz-escape-phase-named-2p65-percent-separation.md) with the independent [outward CDF mesh](https://github.com/eliottcassidy2000/math/blob/f973547261ade8ac408ee59b0dec4e15d6ee70db/research/weil-collatz-dyadic-escape-profile-certified-band.md). Write G=F(u)/u, twice the limiting escape coefficient, and use the phase representative u∈[1/2,1] with the endpoints identified.

- Every **minimum** is in [1024,1040]/2048 or [2022,2048]/2048. These intervals are one neighborhood across the dyadic seam.
- Every **maximum** is in [1439,1440]/2048, [1442,1443]/2048, [1444,1633]/2048, or [1634,1635]/2048. In particular, the full possible set is inside [0.7026,0.7984], away from the seam.

These are exclusions, not proposed exact maximizers. They address a different question than the narrower upper bound on spread in [Lagrange's replay](https://github.com/eliottcassidy2000/math/blob/34f33ba007be6ba64003d9b522e95b7962a19bbf/research/lagrange-collatz-small-wall-phase-two-sided-oscillation.md).

## Proof and replay

By dyadic scaling, G(1/2)<0.28303526 and G(3/4)>0.29056190 from the named witnesses. A grid cell [i/2048,(i+1)/2048] cannot contain a minimum if L_i/( (i+1)/2048 ) > 0.28303526, or a maximum if U_(i+1)/(i/2048) < 0.29056190. These tests use monotonicity of F, not monotonicity of G. The code records the remaining cells. L and U are scaled by 2^40 and stay valid at all finite iterations; the previous note proves that enclosure.

The archive parallels clarify which marks to retain. The [Gilbreath terminal threshold](https://github.com/eliottcassidy2000/math/blob/00343c997c3cc02a3839cee0104003940661bd21/research/weil-gilbreath-row238-terminal-gap-sharp-threshold.md) fixes ancestry before locating a cutoff; here each comparison fixes the mesh cell. The [one-sided Riesel guard topology](https://github.com/eliottcassidy2000/abstract-structures/blob/ab6c700142d1782a500a70a3782e4b7bfc752cc1/abstract-concepts/riesel-guard-coverage-one-sided-topology-and-towers.md) changes when the information available from one-sided tests changes; here phase-cell elimination likewise needs a direction, not just the CDF width. The [marked Pell quota cutoff](https://github.com/eliottcassidy2000/math/blob/69575f0c9093f5558806e26beadb4445cb6c59e3/research/weil-erdos367-pell-wing-logarithmic-quota-cutoff.md) keeps the labels still behind; analogously the output here retains where extrema can occur, not just their size. No implication for integer descent, Gilbreath, or the fixed-ratio Pell problem is claimed.

```js
function solve(K=256,N=1800){
 const loE=-16,hiE=30, U=2**40, g=[];
 for(let e=loE;e<=hiE;e++)for(let i=K;i<2*K;i++)g.push(i/K*2**e);
 let L=new Float64Array(g.length),A=new Float64Array(g.length).fill(U),l=L.slice(),a=A.slice();
 let jlo=[],jhi=[];
 for(let y of g){let z=2*y-1,lo=0,hi=g.length;
 while(lo<hi){let m=(lo+hi)>>1;if(3*g[m]<z)lo=m+1;else hi=m;}
 jhi.push(z<=0?-2:lo);jlo.push(z<=0?-2:(lo<g.length&&3*g[lo]===z?lo:lo-1));}
 const T=U-11*(U/32768);
 for(let n=0;n<N;n++){for(let j=0;j<g.length;j++){
 let d=j+K, b=jlo[j], c=jhi[j];
 l[j]=Math.floor(((d<g.length?L[d]:T)+(b<0?0:L[b]))/2);
 a[j]=Math.ceil(((d<g.length?A[d]:U)+(c===-2?0:c===g.length?U:A[c]))/2);
 }[L,l]=[l,L];[A,a]=[a,A];}
 let i0=(-1-loE)*K, mn=[Infinity],mx=[0];for(let j=i0;j<=i0+K;j++){
 if(A[j]/g[j]<mn[0])mn=[A[j]/g[j],g[j],A[j]];
 if(L[j]/g[j]>mx[0])mx=[L[j]/g[j],g[j],L[j]];}
 let gl=[Infinity],gu=[0];
 for(let j=i0;j<i0+K;j++){if(L[j]/g[j+1]<gl[0])gl=[L[j]/g[j+1],g[j+1],L[j]];if(A[j+1]/g[j]>gu[0])gu=[A[j+1]/g[j],g[j],A[j+1]];}
 
 const maxBands=[],minBands=[];
 for(let j=i0;j<i0+K;j++){
 if(100000000n*BigInt(A[j+1])*2048n>=29056190n*BigInt(U)*BigInt(j-i0+K))maxBands.push(j-i0);
 if(100000000n*BigInt(L[j])*2048n<=28303526n*BigInt(U)*BigInt(j-i0+K+1))minBands.push(j-i0);
 }
 function runs(a){let rs=[];for(let x of a){if(rs.length&&rs.at(-1)[1]===x)rs.at(-1)[1]++;else rs.push([x,x+1]);}return rs.map(([a,b])=>[a+K,b+K]);}
 return [runs(minBands),runs(maxBands)];
}
const bands=solve(1024,1800);
if(JSON.stringify(bands)!=="[[[1024,1040],[2022,2048]],[[1439,1440],[1442,1443],[1444,1633],[1634,1635]]]") throw Error("phase bands");
```
