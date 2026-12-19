# Mixed interval–Paley returns split six extra seven-adic root branches

The [interval–interval clock](https://github.com/eliottcassidy2000/math/blob/ed1c8abb3e4487e7cfc7bd4c0314a4c4692abc63/research/euler-chan-pak-uniform-return-seven-adic-root-classes.md) has nine simple seven-adic root branches and three branches that die at the next digit. The **mixed interval–Paley** sequence also has nine simple branches, but its three singular phases **each split into two** at the next digit. At every precision k≥3 it has 51 congruence classes modulo 48·7^(k−1) with extra divisibility by 7^k, versus nine for each equal-skew sequence. The three sequences have **no common pair of zero classes modulo 49** at the same return length.

Here f_s denotes the Hamilton count of the [uniform return](https://github.com/eliottcassidy2000/math/blob/5e318b87f94330640f6bc694e6b7179b784f587d/research/chan-pak-uniform-return-rational-tribonacci-growth.md) divided by 49, and s≥2. The factor 49 is the two independent rotations. Use T(x,y,z,w)=(y,z,w,2w−x). Euler's computation gives T^48=I+Δ with Δ divisible by 7.

## Three clocks in the same marked frame

The complete zero classes mod seven, listed as return length residues mod 48, are:
```
II: 4,11,14*,15,20,27,30*,31,36,43,46*,47
IP: 2*,3,8,15,18*,19,24,31,34*,35,40,47
PP: 3,6*,7,12,19,22*,23,28,35,38*,39,44
```
Stars mark the zero derivative of s↦f_s per 48-step increment after division by seven. For II and PP all starred phases fail mod 49; for IP all three vanish mod 49 along their entire 48-phase. The nine other roots in each row lift uniquely as in the interval clock. Testing the seven subphases mod 336 gives 9,30,9 classes mod 49 respectively, and the three sets are pairwise disjoint.

For the IP starred phases, put g_s(t)=f_(s+48t). The binomial expansion of (I+Δ)^t gives
```
g_2(t)/49  ≡ 3+5t+2 binom(t,2)  mod 7,  roots t=4,6;
g_18(t)/49 ≡ 3+4t+  binom(t,2)  mod 7,  roots t=1,6;
g_34(t)/49 ≡ 6+ t+4 binom(t,2)  mod 7,  roots t=1,3.
```
All six roots are simple. To justify lifting at every precision, write g_s(t)=Σ_j binom(t,j)(Δ^j v_s)_1. For j≥3 the coefficients of the j-th polynomial, after division by 49, have valuation at least j−2−ν₇(j!)≥1 and these valuations tend to infinity. Thus the normalized expression is an integral restricted power series with the displayed quadratic reduction, and ordinary simple-root Hensel lifting applies. The ordinary simple roots use g_s/7, whose reduction is linear. Each singular branch gives one class mod 48·7^(k−2) for divisibility by 7^k with k≥3, hence seven classes on the shared modulus 48·7^(k−1). This yields 9+6·7=51. There is no assertion that an individual prime cofactor ever occurs.

## Small exact replay

```js
const m=343, T=[[0,1,0,0],[0,0,1,0],[0,0,0,1],[m-1,0,0,2]];
const norm=x=>(x%m+m)%m, I=T.map((r,i)=>r.map((_,j)=>Number(i===j)));
function mul(a,b){return a.map(row=>b[0].map((_,j)=>norm(row.reduce((v,x,i)=>v+x*b[i][j],0))));}
function mv(a,v){return a.map(row=>norm(row.reduce((y,x,i)=>y+x*v[i],0)));}
let P=I;for(let i=0;i<48;i++)P=mul(P,T);
const E=P.map((r,i)=>r.map((x,j)=>norm(x-I[i][j]))), E2=mul(E,E);
const initial=[[3982769,4678569,9326513,17987851],[4040883,4769415,9505755,18316053],[4099977,4862025,9688329,18650331]];
const roots=[], sets=[], polys=[];
for(let type=0;type<3;type++){
 let v=initial[type].map(x=>norm(x/49)), row=[], zero49=new Set();
 for(let s=2;s<50;s++){
  if(v[0]%7===0){
   const read=mv(E,v)[0], d=read/7%7;
   row.push(s%48+(d===0?"*":""));
   let a=v;for(let t=0;t<7;t++){if(a[0]%49===0)zero49.add((s+48*t)%336);a=mv(P,a);}
   if(type===1&&d===0)polys.push([s%48,v[0]/49,read/49,mv(E2,v)[0]/49]);
  }
  v=mv(T,v);
 }roots.push(row.join());sets.push(zero49);
}
if(roots.join("|")!=="4,11,14*,15,20,27,30*,31,36,43,46*,47|2*,3,8,15,18*,19,24,31,34*,35,40,47|3,6*,7,12,19,22*,23,28,35,38*,39,44")throw Error("mod seven");
if(sets.map(x=>x.size).join()!=="9,30,9"||sets.some((a,i)=>sets.some((b,j)=>i<j&&[...a].some(x=>b.has(x)))))throw Error("joint mod 49");
if(JSON.stringify(polys)!=="[[2,3,5,2],[18,3,4,1],[34,6,1,4]]")throw Error("quadratics");
```
