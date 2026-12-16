# Fourteen distinct product owners suffice in the original quarter-phase square

The [fourteen-cell raw code](https://github.com/eliottcassidy2000/math/blob/e2fd037384c155dcf75d57ecb62c72c52a481fa8/research/collatz-quarter-phase-optimal-fourteen-physical-cell-joint-decode.md) reused product values. The [affine-factor exclusion](https://github.com/eliottcassidy2000/math/blob/5c184a364a7340196798a0052304549341e5ca9f/research/heraclitus_collatz_quarter_phase_distinct_affine_factor_cut_20261216.md) does not extend to unrestricted physical cells. At the **positive parameter T=1** in the original quadratic chart on **both signed rails**, fourteen distinct products fit the original square and decode all twenty possible orders with one wrong product report. An exact cutoff sweep proves fourteen is optimal at these two concrete boards. This is an unrestricted finite example, not an infinite factorization progression or a refutation of the affine-family lower bound.

Keep the same fourteen-row raw code and ten product phases. For each phase, use the full common half-open interval on which all twenty quotient floors agree with their values at the baseline product, rather than just shifts +1 or +2 from the [forced product quota](https://github.com/eliottcassidy2000/math/blob/ee80271fd780b89f1e8ca40100c80c09b9003b7d/research/collatz-quarter-phase-forced-product-strip-quota.md). Factor separate integers in this interval by scanning a first coordinate x and trying the admissible quotients between ceil(lo/x) and floor((hi−1)/x), inside the original square. No coefficient or order has to change: only the factor pairs and the bounded product offsets change.

The certificate below uses the exact residue parity, not an assumed baseline, and checks the common square, distinct products and all 190 opposite-word distances. For the lower bound, charge each within-scale pair other than scale 5 a unit. The parity disagreement of each such pair is constant between multiples of either order. Sweeping those integer endpoints across the *entire square's product range* verifies maximum charge two, even allowing products without a valid factorization. Nine within-scale pairs each need three separations, so 13 products cannot suffice. The maximum full-square wrap cap remains 144 according to the original convention R²<145 min order.

```js
const a=[164,184,84,124,94,144,104,129,59,64];
const mod=(x,y)=>(x%y+y)%y;
for(const [r,j,T,cells] of [[297,4915,1,[[10397340,13054771],[11239205,13054771],[11270175,13018897],[11298219,12986582],[11503440,13054771],[11533904,13020290],[11589470,13054771],[11841415,13054771],[11853363,13041612],[12683280,13054771],[5548935,13054771],[11097870,13054771],[5936070,13054771],[3674710,13054771]]],[1227,1229,1,[[10395817,13052997],[11239205,13051085],[11252588,13035563],[11270150,13015250],[11501236,13053586],[11502185,13052509],[11589470,13051085],[11841415,13051085],[11981182,12898837],[12683280,13051085],[5548935,13051085],[11097870,13051085],[5936070,13051085],[3674710,13051085]]]]){
 const U=6144*2124*T+j,V=6144*T+1,N=U*V,R=Math.max(U,2124*(V+1));
 const m=a.map(v=>(v*N-mod(v*j-4*r,6144))/4);
 const words=[...m,...m.map(x=>x+12)],C=cells.map(([x,y])=>x*y);
 if(m[8]!==Math.min(...m)||R*R>=145*m[8]||R>=m[8]||
    new Set(C).size!==14||m.some(x=>x%1536!==r)||
    cells.some(z=>z.some(x=>x<1||x>R))||
    [...C,R*R].some(x=>!Number.isSafeInteger(x)))throw Error('square or phase');
 const bit=(P,x)=>(P%x)&1;
 let distance=14;
 for(let i=0;i<20;i++)for(let j=0;j<i;j++)
    distance=Math.min(distance,C.reduce((s,P)=>s+(bit(P,words[i])^bit(P,words[j])),0));
 if(distance!==3)throw Error('distance');
 const cut=new Set([0]);
 for(const x of words)for(let P=x;P<=R*R;P+=x)cut.add(P);
 let max=0;
 for(const P of cut){
  const price=m.reduce((s,x,i)=>s+(i===5?0:(Math.floor(P/x)^Math.floor(P/(x+12)))&1),0);
  max=Math.max(price,max);
 }
 if(max!==2)throw Error('cut');
 console.log({r,T,N,R,products:C.length,minDistance:distance,cutPoints:cut.size});
}

```
