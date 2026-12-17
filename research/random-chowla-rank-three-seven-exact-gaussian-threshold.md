# Seven is the exact uniform threshold for three parity dependencies

[Hadamard's rank-three bracket](https://github.com/eliottcassidy2000/abstract-structures/blob/be2a32e00cda6461a067af1bc77743eee1ef8feb/research/random-chowla-rank-three-seven-sharp-gaussian-threshold.md) excludes six and proves eight sufficient. Here is an exact finite certificate for **seven**. The certificate is an integer-only stationary-point exclusion, not a floating-point search over weights.

Let C be the binary dependency code of sign characters of independent fair bits, with arbitrary frozen signs. If C has dimension three and minimum weight seven or more, then for every real row weighting w and tilt t,

    E exp(t Σ_i w_i Y_i) ≤ exp(t² Σ_i w_i²/2).

The sharpness witness at six is Hadamard's 11-report model. This is an abstract random-sign theorem only.

## Positive envelope and minimal codes

Put z_i=|tanh(t w_i)|, D(z)=(atanh z)^2/2+log(1−z²)/2, and p_a=∏_(i:a·v_i=1) z_i for nonzero a∈F₂³, where v_i are the named generator columns. It suffices to show F=log(1+Σ_a p_a)−Σ_i D(z_i)≤0. Zero columns can be dropped. Dropping any further column while preserving minimum distance seven can only increase this positive envelope for fixed retained z: every removed factor in p_a was at most one and its cost was nonnegative. Thus reduce to inclusion-minimal multisets of nonzero columns. Every multiplicity is at most seven, and the minimality test is that each present type belongs to a support of length seven. The replay gives 2,541 labeled minimal multisets, with 33 orbits under the 168 invertible linear maps. Their lengths are at most 21 (bounded by the union of all tight supports, or directly by enumeration).

The continuous envelope attains a maximum on the cube below z=1: log(1+Σ_a p_a)≤log 8 while D diverges toward one. At a maximum, every positive site's derivative vanishes. Two positive sites of the same type satisfy the same strictly increasing equation, hence have equal z. A zero site is harmless for upper bounds. In fact no type needs both a zero and a positive site at a maximum: a zero kills all products using that type and the positive site costs strictly more than zero.

## Coupled stationary caps

For a positive site of type v, multiplying the derivative equation by z gives

    h(z) = B/(1+B+C_other),
    h(z)=z(atanh z−z)/(1−z²),
    B=Σ_(a·v=1) p_a,     C_other=Σ_(a≠0,a·v=0) p_a.

First the largest z is <3/4. If it were at least 3/4, then at that site B≤4z^7 and h(z)≤4z^7/(1+4z^7). But h/z^7 is increasing on [3/4,1) and already exceeds 4/(1+4z^7) at 3/4. For a rational check, write h(z)=Σ_(j≥2) H_j z^(2j), H_j=Σ_(k=1)^(j−1) 1/(2k+1). The derivative of h/z^7, multiplied by z^4, is bounded below throughout the interval by −3H_2−H_3+Σ_(j=4)^8 (2j−7)H_j(3/4)^(2j−4)>0. The initial strict comparison uses terms j≤7.

For subsequent steps retain a separate cap per named column type. Compute U_a as p_a with all z replaced by those caps. The four selected a with a·v=1 form an affine plane; every one of the three unselected nonzero words is the sum of exactly two unordered pairs in that plane. A pair with sum c satisfies

    p_a p_b ≤ p_c * U_a U_b/U_c,

because its intersection coordinates are squared and bounded by their caps. For positive U's this yields

    C_other ≥ (1/2) Σ_{a<b selected} p_a p_b U_(a+b)/(U_a U_b).

Terms with a zero bounding product have p_a p_b=0 and are omitted, so the same bound extends by restriction. Replace C_other by this lower bound in the stationary equation. The resulting rational function is fractional-linear separately in each of the four p_a∈[0,U_a], with positive denominator. Thus its maximum is at one of the sixteen vertices of this box. At a chosen nonzero corner, let B be the sum of the chosen U_a and Z be the sum of U_(a+b) over chosen pairs. The upper bound for h(z) is max 2B/(2+2B+Z).

This is where the missing direction goes: the two chosen support products have to fund the third, even when that third check is not incident to the row. Dropping it gives a stalled cap on the 13-site type multiset (1,2,2,2,2,2,2).

The replay uses a grid of denominator 1024 and compares against the first nine positive terms of h rounded *down*. All 33 cases contract from 3/4 to at most 1/2 in at most 18 iterations. Finally, when every z≤1/2, the log correction is at most Σ_a p_a ≤ (4/7)Σ_i z_i^7 ≤ Σ_i z_i^4/14 by AM–GM and fourfold incidence. This is strictly below Σ_i D(z_i) at every nonzero site since D(z)≥z^4/12. The only remaining maximizing possibility is the zero vector, giving the theorem.

## Standalone replay

```js
const p=x=>[0,1,1,0,1,0,0,1][x], G=1024n, K=1n<<48n;
const T=Array.from({length:7},(_,a)=>Array.from({length:7},(_,i)=>p((a+1)&(i+1))));
const sum=a=>a.reduce((r,v)=>r+v,0);
const mult=Array(7).fill(0), orbits=new Map(), maps=[];
for(let a=1;a<8;a++)for(let b=1;b<8;b++)if(a!==b)
  for(let c=1;c<8;c++)if(![a,b,a^b].includes(c))
    maps.push([a,b,a^b,c,c^a,c^b,c^a^b].map(x=>x-1));
let total=0;
function list(i){
  if(i<7){for(let a=0;a<=7;a++){mult[i]=a;list(i+1);}return;}
  const w=T.map(row=>sum(row.map((v,i)=>v*mult[i])));
  if(w.some(v=>v<7)||mult.some((v,i)=>v&&!w.some((u,j)=>u===7&&T[j][i])))return;
  total++;
  const k=maps.map(perm=>perm.map(i=>mult[i]).join('')).sort()[0];
  if(!orbits.has(k))orbits.set(k,[mult.slice(),w]);
}
list(0);
if(total!==2541||orbits.size!==33)throw Error('enumeration');
const Hden=[3n,5n,7n,9n,11n,13n,15n,17n,19n].reduce((a,b)=>a*b);
let pref=0n; const H=[];
for(let j=2;j<=10;j++){pref+=Hden/BigInt(2*j-1);H[j]=pref;}
// Monotonicity of h/z^7 on [3/4,1): negativity bound plus positive terms.
let slope=(-3n*H[2]-H[3])*4n**12n;
for(let j=4;j<=8;j++)slope+=BigInt(2*j-7)*H[j]*3n**BigInt(2*j-4)*4n**BigInt(16-2*j);
if(slope<=0n)throw Error('initial monotonicity');
let h0=0n;
for(let j=2;j<=7;j++)h0+=H[j]*3n**BigInt(2*j)*4n**BigInt(14-2*j);
if(h0*(4n**7n+4n*3n**7n) <= Hden*4n**14n*4n*3n**7n)
  throw Error('initial cap');
const hr=Array.from({length:769},(_,x)=>{
  let r=0n;
  for(let j=2;j<=10;j++)r+=H[j]*BigInt(x)**BigInt(2*j)*K/(Hden*G**BigInt(2*j));
  return r;
});
const gp=Array.from({length:22},(_,a)=>G**BigInt(a));
let worst=0;
for(const [m,w] of orbits.values()){
  const n=sum(m);let u=m.map(()=>768),i=0;
  for(;i<25&&Math.max(...u)>512;i++){
    const P=w.map((a,c)=>m.reduce((r,k,j)=>r*BigInt(u[j])**BigInt(k*T[c][j]),gp[n-a]));
    u=u.map((z,i)=>{
      if(!m[i])return 0;
      const A=[1,2,3,4,5,6,7].filter(a=>p(a&(i+1)));
      let Bn=0n,Bd=1n;
      for(let mask=1;mask<16;mask++){
        let b=0n,c=0n;
        for(let j=0;j<4;j++)if(mask>>j&1){
          b+=P[A[j]-1];
          for(let k=j+1;k<4;k++)if(mask>>k&1)c+=P[(A[j]^A[k])-1];
        }
        const r=2n*b,s=2n*(gp[n]+b)+c;
        if(r*Bd>Bn*s){Bn=r;Bd=s;}
      }
      let a=0,b=z;
      while(a<b){const mid=(a+b)>>1;if(hr[mid]*Bd>=Bn*K)b=mid;else a=mid+1;}
      return a;
    });
  }
  if(Math.max(...u)>512)throw Error('contraction');
  worst=Math.max(worst,i);
}
if(worst!==18)throw Error('iterations');
console.log([total,orbits.size,worst]);
```

## Transfer and archive links

- [Paired inverse endpoints](https://github.com/eliottcassidy2000/math/blob/554af7ca88a343aa1b0a099438553c9d9e0afefb/research/hardy-littlewood-inverse-paired-endpoint-frequency-gain.md) gain by keeping the partner before taking absolute values. Here every two selected checks force an unselected one before maximizing.
- [Mod-four prime-site edit decoder](https://github.com/eliottcassidy2000/math/blob/4079591dae0f78acfc835079dd8bc2a204987288/research/gilbreath-upper-half-edit-cost-on-prime-residues.md) distinguishes a physical site from two induced changes. A single type cap likewise prices all four dependent reads at once.
- [Square-gate differences](https://github.com/eliottcassidy2000/math/blob/a2392d87f1f2876bc43d69be55e34ca04735b0e3/research/twin-chowla-square-gate-mixed-differences-drop-five-square-primes.md) gain by keeping the square mark through a mixed difference. The present retained intersection supplies the sharper stationary bound; it does not bound the deterministic square gates.

Independently, [the fixed-width remapping obstruction](https://github.com/eliottcassidy2000/math/blob/9bd4206ad2b9c4b311540209f2bc6c56e1563bb2/research/gauss-hardy-littlewood-guth-maynard-pinned-window-and-growing-wheel.md) and [the fixed-gap synthetic multiplier construction](https://github.com/eliottcassidy2000/abstract-structures/blob/6795a2d4c84d48ae24056fb1d2ae3b66779b8688/research/hardy-littlewood-all-fixed-gap-multipliers.md) both reinforce the distinction: a surrogate estimate is not cancellation of fixed Liouville on the pinned arithmetic starts.
