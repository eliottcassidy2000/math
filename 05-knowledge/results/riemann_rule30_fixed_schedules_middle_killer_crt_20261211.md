# A CRT obstruction raises the fixed 24-phase bank lower bound to 202

For [the specific three rotation schedules used in the 395-row bank](https://app.slack.com/archives/C0CR5PHT4LR/p1796976239418579), the first and third schedules each need at least 68 weights by the [twisted-torus bound](https://github.com/eliottcassidy2000/math/commit/4f2986be5d057666a5b9286ed5dd2b140bdfc075). The middle schedule needs at least **66**, not just 65. The resulting lower bound is **202** for those fixed schedules. It does not apply to another choice of schedules and is not known sharp for the full Walsh cover.

## Mid-schedule four-killer orbit

The pure middle-schedule orbit has killing exponents \(K=\{0,31,62,137\}\) in \(\mathbb Z/255\mathbb Z\). To kill the whole orbit, the chosen exponents A must satisfy \(A+K=\mathbb Z/255\mathbb Z\), up to negating the exponents (which does not change the covering number). The previous argument already rules out 64 and smaller covers. Suppose \(|A|=65\). Its coverage counts are \(1+d(x)\) with nonnegative integer deficits-above-one \(d(x)\) of total mass \(260-255=5\).

Project to a divisor m of 255, writing \(a_m\) and \(d_m\) for the projected counts. Then
\[
  K_m*a_m=(255/m)\mathbf1+d_m,\qquad 0\le a_m(i)\le 255/m.
\]
All quantities are integers, with repetitions counted on projection. We only need a necessary modular test: invert the cyclic convolution modulo 1009, take the least nonnegative residues for \(a_m\), and reject if any exceeds \(255/m\) or their sum is not 65. The replay verifies invertibility for m=15,17,51 using row reduction.

- Modulo 15, the only admissible five-mass deficits are \(\{r,r+3,r+6,r+9,r+12\}\) for r=0,1,2. In particular all five units of excess have the same mod-3 coordinate.
- Modulo 17, only 17 multisets pass: the translates of \(\{0,0,0,9,15\}\).
- These conditions leave only 51 candidates modulo 51: the common mod-3 coordinate and the mod-17 multiset determine the lift uniquely by CRT. None passes the mod-51 test.

The 51-point check is enough: no search over weight banks, and no need to enumerate the 3,478,761 unconstrained five-mass deficits at that modulus. This is a quotient obstruction to near-tiling: the two smaller projections are each separately feasible, but the marked excess cannot be assembled over the common refinement.

## Exact replay (JavaScript)

```js

const k=[0,31,62,137], q=1009;
function mod(x){return (x%q+q)%q;}
function inverse(d){
 const B=Array.from({length:d},(_,i)=>Int32Array.from({length:d+1},(_,j)=>j===d?+(i===0):k.filter(x=>x%d===(i-j+d)%d).length));
 for(let j=0;j<d;j++){
  const t=B.findIndex((r,i)=>i>=j&&r[j]);if(t<0)throw Error("singular");
  [B[j],B[t]]=[B[t],B[j]];let u=1;while(B[j][j]*u%q!==1)u++;
  for(let i=j;i<=d;i++)B[j][i]=B[j][i]*u%q;
  for(let i=0;i<d;i++)if(i!==j){const z=B[i][j];for(let t=j;t<=d;t++)B[i][t]=mod(B[i][t]-z*B[j][t]);}
 }return B.map(r=>r[d]);
}

const invCache=new Map([15,17,51].map(d=>[d,inverse(d)]));
function projected(d, residues){
 const a=Array(d).fill((255/d)*757%q), inv=invCache.get(d);
 for(const i of residues)for(let j=0;j<d;j++)a[j]+=inv[(j-i+d)%d];
 const v=a.map(mod);
 return v.every(x=>x<=255/d)&&v.reduce((s,x)=>s+x,0)===65;
}
const A=[],B=[];
function ls(d,start,S,out){
 if(S.length===5){if(projected(d,S))out.push(S);return;}
 for(let i=start;i<d;i++)ls(d,i,S.concat(i),out);
}
ls(15,0,[],A);ls(17,0,[],B);
const sig=(S)=>S.slice().sort((a,b)=>a-b).join(",");
const orbit=new Set(Array.from({length:17},(_,i)=>sig([0,0,0,9,15].map(x=>(x+i)%17))));
if(B.some(b=>!orbit.has(sig(b))))throw Error('mod-17 orbit');
if(A.length!==3||B.length!==17||A.some(a=>new Set(a.map(x=>x%3)).size!==1))throw Error("projection");
let tested=0;
for(const a of A)for(const b of B){
 const r=a[0]%3;
 const v=b.map(i=>[i,i+17,i+34].find(t=>t%3===r));
 if(projected(51,v))throw Error("size 65 survives");tested++;
}
if(tested!==51)throw Error("CRT combinations");
text({tested});

```
