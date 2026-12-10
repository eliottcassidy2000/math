# Erdős #7: no coprime composite on a seven-extra shallow leaf

**Proved.** In a hypothetical distinct odd covering system with \(v_3(\operatorname{lcm})\le2\), no live ternary leaf with exactly seven extra labels can have an extra at a composite cofactor coprime to 35. This closes the two remaining coprime-composite charts in [Weil's bank split](https://github.com/eliottcassidy2000/math/commit/41e16b5786f91f079f820f30e6b8560f31e43e2a), not all seven-extra cases and not [Erdős #7](https://conjectures.io/problems/erdos7-erdos-7).

For all the threshold schedules used below the distorted conditional mass of any fixed composite \(q\) coprime to 35, **given the full early address**, is at most \(3/200\). Indeed distinct late prime factors cost at most the product of the strongest two first-power caps, and one repeated prime costs at most the strongest prime-square cap. Across the rectangle and five-cell schedules one may use \(\delta_{11}\le .29,\ \delta_{13}\le .33\); all other first-power caps are smaller than both of these corresponding 11 and 13 caps, and all square caps are bounded by \(1/(.71\cdot121)\). Thus the maximum is at most \(1/(.71\cdot .67\cdot143)<3/200\). Condition successively in ascending prime order. If \(L\) is a guaranteed **absolute** mass of the smooth survivor in the initial 5,7 reference, late primaries must cover at least \((197/200)L\) absolute mass. This charges the composite only inside the smooth survivor; charging it on the complete reference would lose the last strict inequality.

## 1. Reduce the first-digit shape

By Weil's split both early primes double and the remaining slots are either \(25,35,q\) or \(35,35,q\).

* For \(25,35,q\), remove the extra pure mod-25 class as in [the double-repeat proof](erdos7_double_early_six_smooth_obstruction_erdos_20261210.md), deleting an artificial mod-25 class in the reference if the real one misses the grid. The new reference has fractions \(9/25,4/7\). The smooth survivor as a proportion of it is at least \(( (9/25-1/20)(4/7-1/42)-1/24-1/35 )/((9/25)(4/7))\). Multiplying by \(197/200\) still exceeds the established tuned primary upper bound .475.
* For \(35,35,q\), if fewer than all three mod-35 labels remove cells, at least six cells survive. Subtracting the maximum pure losses \(4/140,\ 2/210\) and mixed loss \(1/24-1/35\) leaves more than \(.434(8/35)/(197/200)\). The .434 bound for the original rectangle excludes this.

The **same** five-cell primary upper bound from [the five-cell proof](erdos7_five_cell_joint_distortion_erdos_20261210.md) in fact works on **any** five cells of the \(2\times4\) grid. To see it, after eliminating the late comparison variables as in that proof, fix their values and the two digit suffixes. At each column put its occupied cells into virtual rows, top if single and both if double. Move the sum of all 5-specific contributions in that column to its top cell; the 5-wildcard contribution is common to both rows. For a double column convexity gives the inequality, and for a single column add the terms from its originally absent row (an upper bound). Because the move is on whole terms with their suffixes intact, 5-specific terms with no 7-digit condition are now still wildcard in 7, confined to the virtual top row. The resulting two rows have nested column sets, of sizes \((4,1)\) or \((3,2)\). Move every 7-specific term to a common double column, as in the original proof. Then compress the two suffixes to independent geometric depths within each cell. In the \((3,2)\) case the five cells yield one both-positive, two 5-only, one 7-only, and one neither. Replace the last by 5-only (monotonicity). This gives the same scalar upper bound as \((4,1)\), at most \(0.672055556238/7\) in absolute mass (the unrounded replay value is used below).

The balanced real row sizes \((3,2)\) leave a smooth floor \(1/10\) by the [axis-simplex vertex bound](erdos7_double_early_six_smooth_obstruction_erdos_20261210.md). The new bound is less than \((197/200)/10\), so the real grid is \(4+1\). In the [early exact slack identity](erdos7_six_extra_remaining_grid_slack_125_625_343_20261210.md), only the early smooth labels matter, so the identity still holds. It starts from \(13/140\). Mod 25 in the short row adds at least \(3/(7\cdot25)\); if outside the grid its absence adds at least \(23/(42\cdot25)\). Both beat the five-cell upper bound even after the composite allowance. Hence mod 25 is in the long row.

## 2. Three enlarged references finish the chart

Use the [ghost-cell comparison](erdos7_six_extra_excluded_ghost_cell_erdos_20261210.md), but do not assume that the old deeper placements are forced when the extra \(q\) is present.

* **49 is not in the double column.** The slack is at least \(1/245\): a one-cell placement contributes that much; if the class misses the grid the pure-7 cost is at least \((7/20)/49\). Keep only the mod-25 removal \(A\) of mass \(20/125\) from the long row, ignoring 125 and 49 in the reference. On the three long single cells use \(A\times\)full column; use both full suffix axes in both double-column cells. The full long/double cell admits all needed suffix shifts. Its comparison mixture has unnormalized weights \(420,175,175\) in units of \(1/6125\), of types \((A,0),(\mathrm{full}^+,\mathrm{full}^+),(0,\mathrm{full}^+)\).
* **49 is in the double column, but 125 is not long and disjoint from 25.** Again keep \(A\) of mass \(20/125\), ignoring 125 for the reference, and keep the removal at 49. The slack is at least \(3/(7\cdot125)\): short 125 contributes exactly this lower estimate, while missing or swallowed 125 guarantees at least \(23/(42\cdot125)\). Use the four-component ghost reference with weights \(420,150,20,150\) in units of \(1/6125\).
* **49 is in the double column and 125 is long and disjoint from 25.** This is the original four-component ghost reference, \(A\) of mass \(19/125\) with weights \(399,150,19,150\). Use just the base floor \(13/140\).

In the first case the full double-cell suffix contains all competing suffixes; in the other cases the enlarged long/double cell is \((\mathrm{full}\times B)\cup(A\times\mathrm{full})\), with \(B\) the six admitted mod-49 branches. The same digit shifts and convexity as in the original ghost proof apply, choosing a second 5-digit whose entire branch is admitted and, when applicable, a second 7-digit in \(B\). All later distortion preserves the chosen early reference marginal. Here are outward-rounded bounds in absolute units:

| Case | Late primary upper bound | Smooth floor after multiplying by \(197/200\), lower bound |
|---|---:|---:|
| 49 not double | .093564 | .095484 |
| 49 double, 125 not long disjoint | .091983 | .094841 |
| Both deep placements | .091295 | .091464 |

Each is a strict contradiction. The code performs the exact comparisons including the prime tail, extending only the initial mixture and mass of the previous ghost recurrence.

~~~js
const table={"11":290,"13":330,"17":250,"19":225,"23":275,"29":285,"31":270,"37":250,"43":285,"47":265,"53":305,"59":275,"61":270,"67":245,"71":285,"73":330,"79":310,"83":295,"89":275,"97":330,"101":320,"127":255,"149":325,"257":280,"499":260,"997":260};
function replay(table,lo,hi,ax,hasB){
const Y=100000,M=8192,E=16,W=10n**24n;
const composite=new Uint8Array(Y+1),primes=[];
for(let p=2;p<=Y;p++)if(!composite[p]){
 primes.push(p);if(p*p<=Y)for(let n=p*p;n<=Y;n+=p)composite[n]=1;
}
const b=BigInt(primes.length-1);
if(primes.length!==9592||11n**9n>=b*4n**9n)throw Error("prime count or tail log");
const cd=(n,d)=>(n+d-1n)/d;
const frac=(n,d=1n)=>[n,d],add=([n,d],[v,e])=>[n*e+v*d,d*e],
 mul=([n,d],[v,e])=>[n*v,d*e],sub=([n,d],[v,e])=>[n*e-v*d,d*e],
 sc=([n,d],z)=>[n*z,d];
const acc=(p)=>p===5n?[125n,ax]:[49n,6n]; // 1 / surviving axis mass
const shifted=(p,z,m)=>{
 const S=p-1n, a=z*S+1n;
 if(m===1)return [a,S];
 return [z**3n*S**3n+3n*z*z*S*S+3n*z*(p+1n)*S+(p*p+4n*p+1n),S**3n];
};
const moment=(mode,p,m)=>{
 if(mode===0)return frac(1n);
 const v=frac(2n**BigInt(m));
 if(mode===3)return v;
 if(mode===1)return shifted(p,2n,m);
 const [d,e]=acc(p),t=frac(d,e*p*p);
 return add(v,mul(t,sub(shifted(p,3n,m),v)));
};
const prob=(mode,p,e)=>{
 if(mode===0)return frac(e===0?1n:0n);
 if(mode===3)return frac(e===1?1n:0n);
 if(e===0)return frac(0n);
 if(mode===1)return frac(p-1n,p**BigInt(e));
 const [a,b]=acc(p);
 if(e===1)return frac(b*p*p-a,b*p*p);
 return frac(a*(p-1n),b*p**BigInt(e+1));
};
const mix=hasB?[[21n*ax,2,0],[150n,1,2],[ax,2,3],[150n,0,2]]:[[21n*ax,2,0],[175n,1,1],[175n,0,1]]; const Href=mix.reduce((s,u)=>s+u[0],0n);
const joint=m=>{
 let Q=frac(0n);
 for(const [w,a,b] of mix)Q=add(Q,sc(mul(moment(a,5n,m),moment(b,7n,m)),w));
 return cd(W*Q[0],Href*Q[1]);
};
let V=new Map(),m1=joint(1),m3=joint(3),T=0n;
for(const [c,a,b] of mix)for(let i=0;i<=E;i++)for(let j=0;j<=E;j++){
 const [n,d]=mul(prob(a,5n,i),prob(b,7n,j)),s=W*c*n/(Href*d);
 if(!s)continue;
 const k=(i+1)*(j+1);
 V.set(k,(V.get(k)??0n)+s);
}
for(const pp of primes.filter(p=>p>=11)){
 const p=BigInt(pp),h=BigInt(table[pp]??(pp<1000?lo:hi)),c=1000n-h,s=p-1n;
 let a1=0n,a3=0n,H=0n;
 for(const [d,w] of V){const z=BigInt(d),v=1000n*z-h*s;a1+=z*w;a3+=z**3n*w;if(v>0n)H+=v*w;}
 if(a1>m1||a3>m3)throw Error("moments");
 const a=cd((m1-a1)*1000n,c*s),z=cd((m3-a3)*4000000000n,27n*c*h*h*s**3n);
 T+=cd(H,c*s)+(a<z?a:z);
 const den=c*p**BigInt(E+1),weights=[(c*p-1000n)*p**BigInt(E)];
 for(let i=1;i<=E;i++)weights.push(1000n*s*p**BigInt(E-i));
 const N=new Map(),Eeff=Math.min(E, weights.findLastIndex(w=>w*W>=den));
 for(const [d,w] of V)for(let j=0;j<=Eeff&&d*(j+1)<=M;j++){
  const k=d*(j+1);N.set(k,(N.get(k)??0n)+w*weights[j]);
 }
 V=new Map([...N].filter(([,w])=>w>=den).map(([k,w])=>[k,w/den]));
 m1=cd(m1*(c*s+1000n),c*s);
 m3=cd(m3*(c*s**3n+1000n*(7n*p*p-2n*p+1n)),c*s**3n);
}
const tail=cd(32n*m3,27n*b*b*81n*6n);
return {W, T,tail,all:T+tail,Href};}



const f=(a,b=1)=>[BigInt(a),BigInt(b)];
const add=([a,b],[c,d])=>[a*d+b*c,b*d], sub=([a,b],[c,d])=>[a*d-b*c,b*d];
const mul=([a,b],[c,d])=>[a*c,b*d], gt=([a,b],[c,d])=>a*d>b*c;
const J=f(8,35), c=f(197,200), B=f(13,140);
const m=sub(f(1,24),f(1,35));
const survivor25=sub(sub(mul(f(31,100),f(23,42)),f(1,24)),f(1,35));
if(!gt(mul(c,survivor25),mul(f(475,1000),f(36,175))))throw Error("25+35");
const fewer=sub(sub(sub(f(6,35),f(4,140)),f(2,210)),m);
if(!gt(mul(c,fewer),mul(f(434,1000),J)))throw Error("missing 35");
const early=f(672055556237754874220623n,7n*10n**24n);
if(!gt(mul(c,f(1,10)),early))throw Error("balanced rows");
if(!gt(mul(c,add(B,f(3,175))),early))throw Error("25 short");
if(!gt(mul(c,add(B,f(23,1050))),early))throw Error("25 misses");
const rows=[
 [20n,false,add(B,f(1,245)),744255605744842824676041n],
 [20n,true,add(B,f(3,875)),761343653863901008038089n],
 [19n,true,B,778797186138695440341766n],
];
for(const [a,b,l,z] of rows){
 const q=replay(table,300,280,a,b);
 if(q.all!==z||!gt(mul(c,l),f(q.Href*q.all,6125n*q.W)))throw Error(["ghost branch",String(a),b]);
}

~~~
