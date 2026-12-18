# The named Steiner reserve requires at least eight progression triangles

The named 930-triangle remainder from the [physical reserve](https://github.com/eliottcassidy2000/math/blob/64e034052524c7c60357b85ed38e0f6f44eb5157/research/tournament-31-physical-reserve-translation-only.md) cannot have a Steiner sheet with exactly five arithmetic-progression triangles. This raises the [previous lower bound of five](https://github.com/eliottcassidy2000/math/blob/d62d0c923923cba4e9445eb8d2e1c451ea66c87c/research/tournament-31-noncyclic-progression-lower-mod31.md) to **eight** for any physical sheet in this named bank, without assuming translation invariance of the sheet. It does not establish an eight-progression placement or exclude all sheets.

## Why four reads suffice

The [physical mod-961 test](https://github.com/eliottcassidy2000/math/blob/4dba09b02ea74a2d542165f11c5ad85909ae0dd4/research/heraclitus-steiner-31-physical-center-charge-mod-961.md) reduces every five-progression candidate to one of 378 sorted distance inventories, and forces the fifth center after the first four are chosen. In each candidate we fix the center in the first sorted slot to zero by translation. If a sheet exists, such a translation preserves the named reserve. Equal distances keep labeled slots; repetitions only overcount. Candidates with a shared pair are eliminated using exact edge distances and midpoints.

Let B be the 465×465 matrix of physical pair incidence in the 465 *non-progression* triangles. For prescribed progressions P, a sheet forces
`B x = 1 − Σ_{T∈P} incidence(T), x ∈ {0,1}⁴⁶⁵`.
Over F₁₀₁ the replay gives det(B)=3, so the solution is unique there. It suffices to look at the coefficients of the first four translations of the first legal orbit (representative {0,1,22}). To read coefficient i without solving anew, compute the row y with `Bᵀ y=e_i`; then read `yᵀ(1−Σ incidence(T))`. The replay verifies each dual identity against all 465 actual columns independently of matrix inversion.

The numbers of surviving labeled, normalized center choices are:

| Reads required to be binary | Survivors |
|---:|---:|
| 0 (already pair-disjoint, mod 961) | 9,170,861 |
| 1 | 181,294 |
| 2 | 3,633 |
| 3 | 57 |
| 4 | 0 |

The old mod-9 clock forces the number of progressions to be 2 modulo 3: the all-pairs target evaluates to 6, every legal orbit term vanishes, and each progression contributes 3. The mod-31 charge rules out two, since the two terms are nonzero multiples of squares by the same unit and −1 is not a square. Thus excluding five pushes the first possible number to eight. These reads check physical coefficients, not just nonnegative orbit totals.

## Standalone exact replay (JavaScript)

The lists below were checked against the physical bank: translate and remove all 115 starters from the linked physical-reserve replay, then take the least translate containing 0 in each non-progression orbit. These are the 15 resulting representatives. The charge vector is independently verified from the 15×15 edge-midpoint matrix in the linked mod-961 replay.

```js
const legal=[{"t":[0,1,22]},{"t":[0,1,24]},{"t":[0,1,28]},{"t":[0,2,25]},{"t":[0,10,18]},{"t":[0,11,13]},{"t":[0,11,16]},{"t":[0,11,17]},{"t":[0,12,16]},{"t":[0,12,17]},{"t":[0,14,16]},{"t":[0,18,25]},{"t":[0,19,28]},{"t":[0,21,28]},{"t":[0,22,27]}];
const C=[471,830,735,3,495,26,447,167,246,213,573,73,767,703,420];
function replay(P){
const N=31,M=x=>(x%N+N)%N,mp=x=>(x%P+P)%P,dist=x=>Math.min(M(x),M(-x)),mid=(x,y)=>M(16*(x+y));
const eid=(x,y)=>(dist(x-y)-1)*N+mid(x,y),inv=(x,p)=>Array.from({length:p},(_,i)=>i).find(i=>(x*i)%p===1);
const T=legal.flatMap(o=>Array.from({length:N},(_,c)=>o.t.map(x=>M(x+c))));
const E=T.map(([a,b,c])=>[eid(a,b),eid(a,c),eid(b,c)]);
const Q=465,K=8,A=E.map((es,i)=>{let row=new Uint8Array(Q+K);es.forEach(e=>row[e]=1);if(i<K)row[Q+i]=1;return row;});
const inverses=Array.from({length:P},(_,i)=>inv(i,P));
let det=1;
for(let i=0;i<Q;i++){
 let j=i;while(j<Q&&!A[j][i])j++;if(j===Q)return {P,singular:i};
 if(j!==i){[A[i],A[j]]=[A[j],A[i]];det=mp(-det);}
 let r=A[i], z=inverses[r[i]];det=mp(det*r[i]);
 for(let k=i;k<Q+K;k++)r[k]=(r[k]*z)%P;
 for(let j=0;j<Q;j++){if(j===i)continue;let s=A[j];if(!s[i])continue;let z=P-s[i];for(let k=i;k<Q+K;k++)s[k]=(s[k]+z*r[k])%P;}
}
const Y=Array.from({length:K},(_,i)=>A.map(x=>x[Q+i]));
for(let k=0;k<K;k++)for(let i=0;i<Q;i++)if(mp(E[i].reduce((s,e)=>s+Y[k][e],0))!==+(i===k))throw Error("wrong dual");
const base=Y.map(y=>mp(y.reduce((s,v)=>s+v,0)));
const ec=(d,c)=>{const a=M(c-d),b=c,z=M(c+d);return [eid(a,b),eid(a,z),eid(b,z)];};
const R=Y.map(y=>Array.from({length:16},(_,d)=>Array.from({length:N},(_,c)=>d?mp(ec(d,c).reduce((s,e)=>s+y[e],0)):0)));
const off=d=>[[d,M(16*d)],[d,M(-16*d)],[dist(2*d),0]];
const w=C.map(x=>M(21*x));const I=w.map(x=>inv(x,31));
const out=[], hits=Array(K+1).fill(0), vals=[];
function test(v){
 let sum=v.reduce((s,d)=>s+C[d-1],0);if(sum%31)return;
 let k=I[v[4]-1],s0=M(-k*sum/31),s1=M(-k*w[v[1]-1]),s2=M(-k*w[v[2]-1]),s3=M(-k*w[v[3]-1]);
 const F=v.map(off);const B=v.map((_,i)=>v.map((_,j)=>F[i].reduce((b,[d,c])=>F[j].reduce((b,[e,f])=>e===d?b|1<<M(c-f):b,b),0)));
 const tab=R.map(r=>v.map(d=>r[d]));let n=0;
 for(let x=0;x<N;x++){if((B[0][1]>>>x)&1)continue;
 for(let y=0;y<N;y++){if(((B[0][2]>>>y)|(B[1][2]>>>M(y-x)))&1)continue;
 for(let z=0;z<N;z++){if(((B[0][3]>>>z)|(B[1][3]>>>M(z-x))|(B[2][3]>>>M(z-y)))&1)continue;
 let u=M(s0+s1*x+s2*y+s3*z);if(((B[0][4]>>>u)|(B[1][4]>>>M(u-x))|(B[2][4]>>>M(u-y))|(B[3][4]>>>M(u-z)))&1)continue;
 n++;hits[0]++;let j=0;
 for(;j<K;j++){const r=tab[j], a=mp(base[j]-r[0][0]-r[1][x]-r[2][y]-r[3][z]-r[4][u]);if(a>1)break;hits[j+1]++;}
 if(j===K) vals.push([v,[0,x,y,z,u]]);
 }}}
 out.push(n);
}
function rec(v){if(v.length===5){test(v);return;}for(let d=v.at(-1)||1;d<=15;d++)rec([...v,d])} rec([]);
return {P,det,hits,n:out.length,vals};
}
const r=replay(101);
if(JSON.stringify(r)!=="{\"P\":101,\"det\":3,\"hits\":[9170861,181294,3633,57,0,0,0,0,0],\"n\":378,\"vals\":[]}") throw Error("wrong replay");
console.log(r);
```
