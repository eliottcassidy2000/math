# Erdős #7: a single replay prices nine secondary mixed signatures out

December 10, 2026. This extends [the 25-signature wide-leaf census](erdos7_eleven_atom_secondary_mixed_floor_erdos_20261210.md). With the original wide 175 and 245 placement fixed, **nine of the 25 signatures are impossible**, accounting for 1,945 of the 6,292 address pairs. The remaining 16 signatures and 4,347 address pairs are not excluded by this certificate. The eight narrow 175 placements are unaffected.

## Refund the scalar envelope as well as the smooth bills

Write \(M\) for the original 518-atom board and \(M'\subseteq M\) for the board after the two actual cuts. Run the same coordinate compressions \(u,c,h,d,r\) on both boards. Compression in a fiber replaces a set of size \(a\) by a fixed initial segment of length \(a\). This is inclusion-preserving, so the fully compressed \(M'\) is a subset of the fully compressed \(M\). The pooled scalar **hinge envelope before the marked saving**, with the fixed distortion schedule, is additive over the atoms of that compressed board. Thus we can take the certified old scalar upper bound and subtract a lower bound on the scalar envelope of atoms removed from the compressed board. This does not subtract an unproved lower bound on actual coverage: it subtracts from the enclosing scalar calculation itself. In particular there is no need to replay the long upward-rounded scalar program for every new shape.

The old histogram is \((45,54,9,135,120,20,80,24,4,20,6,1)\) in the order used by the earlier replay. Across the 25 descendant signatures the deleted atoms occur only at indices 3–6 (zero-based). Their initial divisor count \(D=(E_5+1)(E_7+1)\) is bounded below respectively by \(2,4,6,3\). For each of those four initial values, advance the same nonnegative distorted divisor-state recurrence, retaining only exponent increments through six and divisor states at most 4096, rounding all state weights and stage hinge contributions down. Summing through \(p=401\) gives the following lower credits per atom, in units of \(10^{-24}\):
\[
 (123973565791750827344913,\ 
  1102345769505087160818300,\ 
  3220015152394945278740194,\ 
  475189114184280312134504).
\]
Later contributions are nonnegative. Monotonicity of the hinge in \(D\) validates starting a higher-digit mixture at its least possible \(D\).

For the marked saving, take the coordinatewise minimum of the two exclusive-row histogram vectors separately across the 25 signatures. These two common banks are
\[
 (0,0,0,45,85,15,0,0,0,0,0,0),\qquad
 (0,0,0,49,0,0,52,0,0,15,0,0).
\]
Each is an actual lower submixture of the corresponding bank law for every signature. Removing bank mass only reduces the loss for every allocation of the marks, hence also reduces the minimum over allocations. The existing exact marked-bank replay through 83 therefore gives a common lower saving \(4067972379084437509960/10^{24}\).

Let \(C\) be the sum of the four credits weighted by the counts deleted from a compressed signature, and \(u\) the actual union size of the 875 and 1225 cuts (equal to the number lost on compression). On that chart the late upper bound is
\[
 \frac{518\cdot999343206236378259948165-C}{6125\cdot10^{24}}
    -\frac{4067972379084437509960}{10^{24}}.
\]
The lower smooth floor is \(L(518)+(12-u)/6125\), with \(L(518)\) as in the [wide placement proof](erdos7_wide_175_must_share_cut_column_erdos_20261210.md): both full bills total twelve atoms, and only the actual union is charged. The nine positive margins exceed \(141/10^6\). Coordinates are fully labeled as in the previous census; the nine excluded signatures in its deterministic first-appearance order, numbered from zero, are \(0,2,6,10,11,12,13,14,19\).

## Exact replay

Use `Grid, Clip, calc, tracked, W` from the immutable [mixed-mask replay](erdos7_two_25s_mixed_mask_compression_erdos_20261210.md) through the definition of `calc`. Use `keys` from the final loop of the [25-signature census](erdos7_eleven_atom_secondary_mixed_floor_erdos_20261210.md). The code below uses integer arithmetic throughout.

```js
function scalarCredit(init,cap){
 let V=new Map([[init,W]]),total=0n;
 for(let pp=11;pp<=cap;pp++){
  if(Array.from({length:Math.floor(Math.sqrt(pp))-1},(_,j)=>j+2).some(d=>pp%d===0))continue;
  const p=BigInt(pp),s=p-1n,h=BigInt(Grid.table[pp]??300),c=1000n-h;let H=0n;
  for(const [d,w] of V){const v=1000n*BigInt(d)-h*s;if(v>0n)H+=v*w;}
  total+=H/(c*s);
  const E=6,den=c*p**BigInt(E+1),weights=[(c*p-1000n)*p**BigInt(E)];
  for(let j=1;j<=E;j++)weights.push(1000n*s*p**BigInt(E-j));
  const N=new Map;
  for(const [d,w] of V)for(let j=0;j<=E&&d*(j+1)<=4096;j++){
    const k=d*(j+1);N.set(k,(N.get(k)??0n)+w*weights[j]);
  }
  V=new Map([...N].filter(([,w])=>w>=den*10n**6n).map(([d,w])=>[d,w/den]));
 }
 return total;
}
const credits=[2,4,6,3].map(i=>scalarCredit(i,401));
if (String(credits)!=="123973565791750827344913,1102345769505087160818300,3220015152394945278740194,475189114184280312134504") throw Error("scalar credits");
const common=[Array(12).fill(Infinity),Array(12).fill(Infinity)];
for (const key of keys.keys()) key.split(";").slice(1).forEach((q,b)=>
 q.split(",").forEach((x,i)=>common[b][i]=Math.min(common[b][i],Number(x))));
const bank=calc([Array(12).fill(0),...common].map(x=>x.join(",")).join(";")).slice(1);
const sv=Clip.replay(Clip.table,300,330,0n,0n,true,83,tracked,3,bank).total;
if(sv!==4067972379084437509960n)throw Error("common saving");
const base="45,54,9,135,120,20,80,24,4,20,6,1".split(",").map(BigInt);
const F=(n,d=1)=>[BigInt(n),BigInt(d)];
const plus=([n,d],[a,b])=>[n*b+a*d,d*b],minus=([n,d],[a,b])=>[n*b-a*d,d*b];
const L=[F(518,6125),F(-27,49*500),F(-34,125*294),F(-1,24),F(1,35),F(1,175),F(1,245)].reduce(plus);
let index=0,excluded=[],pairs=0;
for (const [key,freq] of keys) {
  const drop=key.split(";")[0].split(",").map((n,j)=>base[j]-BigInt(n));
  const u=drop.reduce((a,b)=>a+b,0n);
  if(drop.some((v,j)=>v<0n||v>0n&&(j<3||j>6))||u!==11n&&u!==12n)throw Error("wrong deletion");
  const credit=drop.slice(3,7).reduce((a,b,j)=>a+b*credits[j],0n);
  const lower=plus(L,F(12n-u,6125));
  const upper=minus(F(518n*999343206236378259948165n-credit,6125n*W),F(sv,W));
  const [a,b]=minus(lower,upper);
  if(a>0n){ if(a*1000000n<=141n*b)throw Error("margin"); excluded.push(index);pairs+=freq;}
  index++;
}
if(String(excluded)!=="0,2,6,10,11,12,13,14,19"||pairs!==1945)throw Error("exclusions");
```
