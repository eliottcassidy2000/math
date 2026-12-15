# A named largest block gives an orthogonal partition screen at 52 pins

This is conditional on the degree-57 Moore graph. The imposed-pin interval is still [52–56](https://github.com/eliottcassidy2000/math/blob/88975d68d109d5ec117169afe0d4ded6ec16ba9e/research/moore-57-52-pin-overlap-second-moment.md). The [marked-block parity hole](https://github.com/eliottcassidy2000/math/blob/44546234eaa0f5f29dd5f9d121a61738540f7499/research/weil-moore-marked-block-parity-hole-in-first-pin-budget.md) shows why covering all labeled pairs fractionally need not produce the actual partitions. The following deterministic test prices orthogonality between distinct marked partitions without enumerating their labeled realizations.

## Exact constraints and a relaxed dynamic program

Every pair of moved vertices has one common neighbor. The nontrivial common-neighbor blocks are consequently a pairwise balanced design on the movers. Mark a largest block B with s movers and call the other n=m−s movers outsiders. At any marked mover, the blocks other than B through that mover partition the outsiders into parts of size at most s−1. Two such partitions, from different marked movers, can have no common pair of outsiders. Equivalently, any two of their parts intersect in at most one element. If a largest meeting part has size a in one marked partition, each of the other s−1 partitions must consequently have **at least a nonempty parts**: every element of the largest part occupies a separate part there.

The repeated-deletion charge D is the sum of block size minus one. The largest block costs s−1 and the crossing blocks cost exactly sn, irrespective of their sizes. Put c=D−(s−1)−sn. Outside-only blocks spend this remaining charge. A block spending j contributes exactly binom(j+1,2) outsider pairs, with 1<=j<=s−1. The outside-only possible pair totals at cost c are the union of the shifted totals at all costs c−j; this is an integer bitset recurrence.

For each a, compute the possible within-part pair totals for each of the s partitions by another bitset recurrence, adding a part of size j at shift binom(j,2). The distinguished partition starts with a part of size a, and the other partitions are required to have at least a parts. Add their possible totals and check whether the complement to binom(n,2) occurs in the outside-only bitset at the prescribed cost c. Reject only if every a fails.

These are necessary, not sufficient: there can still be no jointly orthogonal realization of the allowed part-size lists. Unlike a single upper bound on overlap, the test retains exact pair totals at each integer charge, and also catches a cross-partition obstruction that separate per-mover lists do not see.

## Conditional numerical result

The earlier [grouped spectral rounding screen](https://github.com/eliottcassidy2000/abstract-structures/blob/59d27a9bc92a6d5f329df464c214419e3a23a9a7/abstract-concepts/moore57-rounded-mover-projection-and-pentagon-screen.md), extended with the mixed squared-overlap penalty, leaves 1,604 profiles at budget 52. The new DP removes 37, leaving 1,567 numerical profiles. As a comparison, separate maximum pair totals without the orthogonality count leave 1,571; adding just the orthogonality maximum already eliminates the all-moved profile s=7, D=388, f=622. This is not a claim that other concurrent screens cannot eliminate the same profiles.

| moved | unchanged | remaining profiles | survivor range |
|---:|---:|---:|---:|
| 50 | 2 | 251 | 691–777 |
| 51 | 1 | 501 | 642–774 |
| 52 | 0 | 815 | 593–771 |

The mixed moment uses degree minus 5 at every survivor. It dominates the sum of t−1 over incident deletion sites of multiplicity t; each deletion site still has at least five surviving neighbors. The resulting square penalty uses 5[m(m−1)−D], with the degree-charge constants obtained by checking every allowed degree pair. No pentagon is prohibited.

This is the same modeling distinction as [fixed-word Ferrers capacities](https://github.com/eliottcassidy2000/abstract-structures/blob/09fea8a333314bc4770ab9bb1b76a6035969a9cd/abstract-concepts/named-sheet-word-packing-and-capacity-cuts.md): pair totals do not remember where a named label has to go. Here the marked part of size a literally needs a different slot for every one of its labels in every other partition. The [Hoffman–Singleton neighborhood arc](https://github.com/eliottcassidy2000/abstract-structures/blob/db72e9501e768dd51122bb91173ead12d75e1597/abstract-concepts/moore-midpoint-arcs-and-third-collision-moment.md) is the opposite extreme, where no pair addresses collide.

## Standalone JavaScript replay

```js
const designCache=new Map, outCache=new Map;
function bits(x){let a=[],i=0;while(x){if(x&1n)a.push(i);x>>=1n;i++;}return a;}
function unionSums(a,b){let y=0n;for(const i of bits(a))y|=b<<BigInt(i);return y;}
function cross(n,s){const key=n+":"+s;if(designCache.has(key))return designCache.get(key);
 const target=n*(n-1)/2, cap=(1n<<BigInt(target+1))-1n;let U=0n;
 if(n===0)return 1n;
 for(let a=1;a<=Math.min(s-1,n);a++){
  const M=Array.from({length:n+1},()=>Array(n+1).fill(0n));M[0][0]=1n;
  for(let i=1;i<=n;i++)for(let k=1;k<=i;k++)for(let j=1;j<=Math.min(i,a);j++)M[i][k]|=M[i-j][k-1]<<BigInt(j*(j-1)/2);
  const repeat=M[n].slice(a).reduce((x,y)=>x|y,0n);
  let P=M[n-a].reduce((x,y)=>x|y,0n)<<BigInt(a*(a-1)/2);
  for(let k=1;k<s&&P;k++)P=unionSums(repeat,P)&cap;
  U|=P;
 }
 designCache.set(key,U);return U;
}
function outCharges(s,c){let P=outCache.get(s);if(!P){P=[1n];outCache.set(s,P);}
 for(let r=P.length;r<=c;r++){let B=0n;for(let j=1;j<=Math.min(r,s-1);j++)B|=P[r-j]<<BigInt(j*(j+1)/2);P.push(B);}return P[c];}
function exactDesign(m,s,D){let n=m-s,c=D-(s-1)-s*n;if(c<0)return false;
 const P=cross(n,s),T=n*(n-1)/2,W=outCharges(s,c);
 return bits(P).some(i=>i<=T&&(W>>BigInt(T-i)&1n));}
const charges=new Map;
function allCh(delta,top){const key=delta+":"+top;if(charges.has(key))return charges.get(key);let C=[];
for(let j=delta;j<=Math.min(top,16);j++){
 let S=3*j*j-j,I=-j*(2*j-1)*(j+1),A=Infinity;
 for(let d=delta;d<=top;d++)for(let e=d;e<=top;e++){
  let p=(d-j)*(d-j-1)*e+(e-j)*(e-j-1)*d;
  if(p){let L=(2*(d-1)*(e-1)+(d<=j&&e>j?e-d:0)-2*S)*d*e-I*(d+e);A=Math.min(A,Math.floor(12*L/p));}
 }
 if(A===Infinity)A=0;C.push([j,BigInt(S+1),BigInt(I+1),BigInt(A)]);
}
charges.set(key,C);return C;}
function audit(){
 const out=[];const d=57,n=3250;
 for(let k=52;k<=52;k++){
 let survivors=[];
 for(let m=0;m<=k;m++){const u=k-m;for(let s=m?1:0;s<=m;s++){
 if(m>=2&&s<2)continue;
 if(s>0&&k-s<=27)continue;
 const hi=s&&s===m?m-1:m*(m-1)/2;
 const lo=m<2?0:Math.max(s-1+s*(m-s),Math.ceil(m*(m-1)/s));
 for(let E=lo;E<=hi;E++){const f=n-58*m-u+E;if(f<1||f>917)continue;
 const z=400-m;const den=BigInt(z*f),num=BigInt(Math.max(z*(d-k)*f,z*((d-m)*f-u*d+(d-k)*E),f*(8*f-8*z)));
 if(BigInt(f-1)*den**3n<num*den**2n+num*(num-den)**2n)continue;
 const D=BigInt(z), ff=BigInt(f);
 const fr=(x)=>{let y=((x%z)+z)%z;return Math.min(y,z-y);};
 const n1=Math.max(0,n-f-m-u-E);
 const v1=Math.max(0,z*(d-k)-7*f);
 const vs=Math.max(0,z*(d-k)-(8-s)*f);
 const S=BigInt(n1*Math.max(fr(7*f),v1)**2+Math.max(fr((8-s)*f),vs)**2);
 let ok=false;
 let z0=Number(2n*((num*ff+2n*den-1n)/(2n*den)));
 for(let ed=z0;ed<=d*f;ed+=2){
   const ee=BigInt(ed);
   if(BigInt(f-1)*ff**3n<ee*ff*ff+ee*(ee-ff)**2n)break;
 const j=ee/ff;
 if((3n*j*j-j+1n)*ee+(1n-2n*j**3n-j*j+j)*ff>ff*ff)break;
   const Q=Math.floor(ed/f), R=ed%f;
   const delta=d-k, top=Math.min(d,Math.floor((f-1)/(1+(delta-1)**2)));
 const minimumSq=BigInt(delta*(m*(m-1)-E));
 const extra=ee-BigInt(delta)*ff;
 let skip=false;
 for(const [j,S,I,A] of allCh(delta,top)){
   const b=BigInt(j-delta), P=minimumSq-(2n*b+1n)*extra+b*(b+1n)*ff;
   if(12n*(S*ee+I*ff)+A*(P>0n?P:0n)>12n*ff*ff){skip=true;break;}
 }
 if(skip)continue;
 const A=BigInt(z*(Q+8)-8*f);
   const L=BigInt(f-R)*A*A+BigInt(R)*(A+D)**2n+S;
   if(L<=15n*(ee*D-8n*ff*ff+8n*ff*D)*D){ok=true;break;}
 }
 if(!ok||s>=2&&!exactDesign(m,s,E))continue;
 survivors.push({m,u,s,E,f});}}}
 out.push({k,byMover:Object.fromEntries([...new Set(survivors.map(x=>x.m))].map(m=>[m,survivors.filter(x=>x.m===m).length])),combos:survivors.length,profiles:[...new Set(survivors.map(x=>x.m+"/"+x.u))], byRange:Object.fromEntries([...new Set(survivors.map(x=>x.m))].map(m=>{const w=survivors.filter(x=>x.m===m);return [m,Object.fromEntries(["s","E","f"].map(k=>[k,[Math.min(...w.map(z=>z[k])),Math.max(...w.map(z=>z[k]))]]))]})), ranges:Object.fromEntries(["s","E","f"].map(a=>[a,survivors.length?[Math.min(...survivors.map(x=>x[a])),Math.max(...survivors.map(x=>x[a]))]:[]]))});
 }
 return out;
}

console.log(audit());
```
