# A quarter-integral Petersen square at 144 wraps, with 16 raw reads

This supplies all 15 pure edge products and their paired calibrations on **both actual distance-12 Collatz merger rails**, in one common square under the cap P<145·min(m). The previous [half-integral square](https://github.com/eliottcassidy2000/math/blob/f9d4b61e3643e3cd8e35a4277b32a5b8630f39bf/research/collatz-petersen-half-integral-phase-160-wrap-and-sixteen-raw-reads.md) used cap 160. In this quarter-phase layout, **16 raw reads recover the entire hidden order among all 20 candidates with one wrong cell**. Sixteen is sharp with the 15 raw edge cells pinned. This does not make the one-cell-per-edge calibrated bank literal; the support bank and the raw 16-cell code are distinct observations.

## Coefficients and integer square

In outer-then-inner vertex order take
```
a = [164,184,84,124,94,144,104,129,59,64]
```
Let ell be 2124 and T a large positive integer. Set U=6144 ell T+j, V=6144 T+1, and N=UV. Use j=4915 on the plus rail and j=1229 on the minus rail, with r=297 or 1227 respectively. Define d_i as the least nonnegative residue of a_i j−4r modulo 6144. The two d-profiles are
```
[8,4,24,16,22,12,20,15,29,28]
[40,44,24,32,26,36,28,33,19,20]
```
Thus 0<d_i<48, and m_i=(a_iN−d_i)/4 is an integer congruent to r modulo 1536. Its rival is m_i+12.

For each edge i,j of Petersen let l=lcm(a_i,a_j)/4. Every l is integral (the coefficients divisible by four cover the edges), and no other coefficient divides 4l; this is verified by the table below. Use the cell (U,lV). Its product sits between the endpoint wrap thresholds and has lower/upper quotients 4l/a_i and 4l/a_i−1 at each endpoint for all sufficiently large T. At a nonendpoint both quotients are floor(4l/a_i), since a_i does not divide 4l. Thus the flip mask is exactly this edge. The calibration cell (U−1,l(V+1)) increases the product by l(U−V−1), which is positive, tends to infinity, and is o(N). This passes the upper endpoint thresholds while preserving the lower quotient and every nonendpoint quotient. Paired XOR of normalized parities isolates the edge mask. Distinct edges have distinct LCMs, and the two products for each edge are distinct, so all 30 cells have distinct products for large T.

The largest l is ell. Take R=max(U,ell(V+1)). Then R²/min(m) tends to 4ell/59=144, so the entire common square fits under the stated 145 threshold and R<min(m). The largest edge product exceeds 144·min(m), so 144 is the actual wrap cap used by this chart, not claimed optimal over charts.

## Raw decoder

Normalize by XOR with the known product parity to obtain quotient parity. Among the 20 raw words of length 15 the only pair with distance below three is the smaller order at vertex 4 versus the smaller order at vertex 6, at distance two. The calibration of edge (8,5) separates them. Appending it gives distance at least three, hence ordinary single-error correction without knowing the scale, rail member, or baseline at decoding time (the chosen rail/chart is known).

## Replay (Node.js)

```js
const a=[164,184,84,124,94,144,104,129,59,64].map(BigInt), E=[[0,1],[5,7],[0,5],[1,2],[6,8],[1,6],[2,3],[7,9],[2,7],[3,4],[8,5],[3,8],[4,0],[9,6],[4,9]];
const gcd=(a,b)=>b?gcd(b,a%b):a, L=E.map(([i,j])=>a[i]*a[j]/gcd(a[i],a[j]));
const bit=x=>Number(x%2n), pop=x=>{let s=0;for(;x;x&=x-1)s++;return s;};
if(L.join()!=="7544,6192,5904,3864,6136,2392,2604,8256,3612,5828,8496,7316,7708,832,3008")throw Error("LCM");
E.forEach(([i,j],k)=>{if(L[k]%4n||a.some((v,h)=>h!==i&&h!==j&&L[k]%v===0n))throw Error("pure");});
for(const [r,j] of [[297n,4915n],[1227n,1229n]]){
 const ell=2124n,T=1000n,U=6144n*ell*T+j,V=6144n*T+1n,N=U*V;
 const d=a.map(x=>(x*j-4n*r+6144n)%6144n);
 const m=a.map((x,i)=>(x*N-d[i])/4n);
 if(d.some(x=>x<=0n||x>=48n)||m.some(x=>x%1536n!==r))throw Error("progression");
 const l=L.map(x=>x/4n),p=l.map(x=>x*N),q=l.map(x=>x*(U-1n)*(V+1n));
 const R=U>ell*(V+1n)?U:ell*(V+1n),lo=m[8];
 if(R*R>=145n*lo||R>=lo||new Set([...p,...q]).size!==30)throw Error("square");
 for(let k=0;k<15;k++)for(let i=0;i<10;i++){
   const x=m[i],y=x+12n,hit=BigInt(E[k].includes(i));
   if(p[k]/x!==q[k]/x||q[k]/x!==q[k]/y||p[k]/x-p[k]/y!==hit)throw Error("cells");
 }
 const orders=[...m,...m.map(x=>x+12n)];
 const words=P=>orders.map(x=>P.reduce((z,p,k)=>z|(bit(p/x)<<k),0));
 let w=words(p),bad=[];
 for(let i=0;i<20;i++)for(let j=i+1;j<20;j++)if(pop(w[i]^w[j])<3)bad.push([i,j,pop(w[i]^w[j])]);
 if(JSON.stringify(bad)!=="[[4,6,2]]")throw Error("pinned pair");
 w=words([...p,q[10]]);
 for(let i=0;i<20;i++)for(let j=i+1;j<20;j++)if(pop(w[i]^w[j])<3)throw Error("raw distance");
}
```

The quarter phase is genuine: the coefficients 129 and 59 are odd, and so is N. More precisely, the complement of the multiples-of-four cover is {94,129,59}, an independent set. The denominator-four choice cannot be canceled by rescaling all coefficients.
