# The Chebyshev return sign decides when split tournament reads recover both traces

[Gauss’s marked Chebyshev twist](https://github.com/eliottcassidy2000/math/blob/1ddc99bb10ff05046f2ce30c649fd2245a8250eb/research/gauss-elliptic-double-edge-chebyshev-twist.md) links the quartic at one parameter to the cubic at its successor. This makes a closed chain of split probes an exact signed linear system. Its unique-recovery criterion has a direct interpretation as the sign of the lift of a periodic point under a square root.

Use Gauss’s half-shift normalization to one, in odd characteristic at least five. Put t=a+2 and F(t)=t³−3t. Work on an admissible F_q-cycle t₀,…,t_(N−1), excluding ±1 and ±2. Let T_i be the cubic elliptic trace at t_i−2, D_i the raw shared-coordinate double-edge read, and s_i=χ_q(−t_i−1). Gauss’s identity says precisely

    T_i+s_i T_(i+1) = −1−D_i

with indices modulo N. This is a local point-count system. It does not assume one can infer an integral, global, or rank invariant from the local read.

## The monodromy is a sign, and can be read from one marked lift

Pick z in F_(q²) with z+z^(-1)=t₀. Along the marked lift define z_i=z^(3^i), so t_i=z_i+z_i^(-1). The excluded values ensure no z_i is 1 or −1 and none of the displayed factors vanish. At the end z_N=z^ε for a unique ε∈{1,−1}. Put

    σ = z^[(3^N−ε)/2] ∈ {1,−1}.

Equivalently for any square root w of z in an algebraic closure, w^(3^N)=σ w^ε. Changing w to −w or z to z^(-1) leaves the sign unchanged. The elementary identity t_i+1=(z_i³−1)/(z_i(z_i−1)) telescopes:
    
    ∏_i (t_i+1) = (z_N−1)/(z−1) · z^[-(3^N−1)/2] = ε σ.

The equality in the second case uses (z^(-1)−1)/(z−1)=−z^(-1). The resulting product is ±1 even for nonsplit z, so the quadratic character is taken in the original field. Hence

    ∏_i s_i = χ_q((-1)^N ε σ).

Iterating the linear equations around the cycle returns T₀ with multiplier (−1)^N∏s_i. The rational trace vector is uniquely determined by the split probe counts **iff this multiplier is −1**. If it is +1 there is one rational homogeneous direction; actual trace bounds or other field information can still reduce the ambiguity, so this is not a statement that two different elliptic families realize every vector in that line. In particular:

- q≡1 mod 4: the split reads suffice on precisely the odd-length cycles.
- q≡3 mod 4: the split reads suffice exactly when εσ=−1, regardless of the period parity.

In a singular linear system, knowing the cubic trace at *one* marked vertex determines all the others. The [nonsplit companion read](https://github.com/eliottcassidy2000/math/blob/58b2332fa80bab0d1fe86888c6f694862ff68350/research/hardy-elliptic-tournament-split-and-nonsplit-anchor-traces.md) supplies that single anchor without enlarging the F_q-vertex set.

## Small examples and exact replay

Over F7 the cycle 3→4→3 has (ε,σ)=(1,−1). The two split reads are (3,−1) and recover the ordered cubic traces (−2,2). The fixed point t=0 instead has (ε,σ)=(−1,−1), raw read −1 and a nonzero cubic trace 4; the split-only linear equation loses it. Over F17 the four-cycle 5→8→12→9→5 is a split-only singular example of even length. The replay checks the original character sums and the return criterion on all 143 admissible cycles across the primes 5 through 97 in the list below.

```js
function run(p){
 const mod=x=>(x%p+p)%p,chi=Array(p).fill(-1),rt=Array(p).fill(-1);chi[0]=0;rt[0]=0;
 for(let x=1;x<p;x++){chi[mod(x*x)]=1;rt[mod(x*x)]=x;}
 const nu=chi.indexOf(-1),inv=Array.from({length:p},(_,i)=>i?Array.from({length:p},(_,j)=>j).find(j=>mod(i*j)===1):0);
 const mul=([a,b],[c,d])=>[mod(a*c+nu*b*d),mod(a*d+b*c)],pow=(x,n)=>{let a=[1,0];for(;n;n>>=1n,x=mul(x,x))if(n&1n)a=mul(a,x);return a;};
 const f=t=>mod(t*t*t-3*t),u=t=>mod(t-2),bad=t=>[0,-1,-3,-4].some(a=>u(t)===mod(a));
 const point=a=>{let s=0;for(let x=0;x<p;x++)s-=chi[mod(x*(x*x+2*a*x+a*(a+4)))];return s;};
 const out=[];
 for(let t=0;t<p;t++){
  if(bad(t))continue;const row=[t];let x=f(t);while(x!==t&&!bad(x)&&!row.includes(x)){row.push(x);x=f(x);}
  if(x!==t||t!==Math.min(...row))continue;
  const N=row.length,d=mod(t*t-4),v=chi[d]===1?[rt[d],0]:[0,rt[mod(d*inv[nu])]];
  const z=[mod((t+v[0])*inv[2]),mod(v[1]*inv[2])],e=3n**BigInt(N),im=pow(z,e);
  const eps=String(im)===String(z)?1:-1;
  if(eps<0&&String(mul(im,z))!=="1,0")throw Error("branch");
  const sig=pow(z,(e-BigInt(eps))/2n);
  if(sig[1]||![1,p-1].includes(sig[0]))throw Error("lift");
  const tau=sig[0]===1?1:-1;
  const prod=row.reduce((a,t)=>a*chi[mod(-t-1)],1),want=chi[mod((N%2?-1:1)*eps*tau)];
  if(prod!==want)throw Error("cocycle");
  for(const y of row){const a=u(y);let D=0;
    for(let k=0;k<p;k++){const l=k-1,r=k+1;D+=chi[mod(l*(l*l+a))]*chi[mod(r*(r*r+a))];}
    if(-1-D!==point(a)+chi[mod(-y-1)]*point(u(f(y))))throw Error("Gauss relation");
  }
  out.push({p,row,eps,tau,unique:prod!==(N%2?-1:1),T:row.map(t=>point(u(t)))});
 }return out;
}
const out=[5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97].flatMap(run);
if(out.length!==143||out.filter(x=>x.unique).length!==76)throw Error('cycle totals');
```

The distinction is analogous to [marked torque in the tournament midpoint archive](https://github.com/eliottcassidy2000/math/blob/14b41eb6ce1dc5de3c6dc7c5a21f77da94a57d9e/research/geodesic-rotation-parity-tournament-hypergraph-memory-atlas.md): the return time alone does not give the sign of the return on a marked lift. Here the sign is exact, but this does not address BSD rank.
