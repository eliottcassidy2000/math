# Rank-ten Walsh repair: the two-block bounds are optimal in the full pair-invariant model

Write a frequency in F₂¹⁰ as five ordered pairs. An activation mask S⊂{0,…,4} specifies its nonzero pairs, and has 3^|S| frequencies. In the *pair-invariant* model give each activation mask its own integer weight w_S, identical on all nonzero entries within any active pair. In particular no grouping or exchangeability of pairs is required. For the chosen quadric side (even or odd |S|), demand odd weight on its frequencies, even weight elsewhere, and all Walsh coefficients divisible by 256. Charge each exterior frequency with nonzero weight. We may use representatives mod 256 since reducing weights preserves parity and all congruences without increasing support.

Parmenides constructed costs [114 and 90 in the two-block submodel](https://app.slack.com/archives/C0CR5PHT4LR/p1797025518810189). The model here allows arbitrary weights on all 32 activation masks.

**Theorem (exact finite).** The minimum costs are still 114 for the 496-point side and 90 for the 528-point side, in the entire pair-invariant model. Moreover the optimal exterior activation supports are unique up to permuting the five pairs. On the 496 side pick a 2-set A of pairs. Use the two singleton masks in A, the triple complementary to A, and the three triples containing A. This gives ten labeled optimal supports. On the 528 side use all ten two-element masks, the unique labeled optimum. This does not constrain completely unrestricted per-frequency supports.

## Congruences without a 1,024 by 1,024 matrix

For a character mask T, an active pair contributes 3 when its character is zero and −1 otherwise. Put a_S=3^|S| w_S modulo 256. Writing the transform as a polynomial in the five binary indicators of T, its squarefree coefficient at J is

    (−4/3)^|J| Σ_(S⊇J) a_S.

A multilinear polynomial over Z/256 vanishes on the Boolean cube exactly when every coefficient vanishes: Boolean Möbius inversion has integer entries, so this does not require dividing. Consequently only |J|≤3 matter, and the needed congruence is Σ_(S⊇J)a_S=0 modulo 2^(8−2|J|).

Write a_S=ε_S+2b_S for ε_S the required odd-side indicator. At each such J, Σ_(S⊇J)ε_S=2^(4−|J|) on either side. For a candidate allowed exterior support the unknowns b_S range over the base side and that support, and are zero elsewhere. Thus the exact membership problem is whether the vector indexed by J with coordinates −2^(3+|J|) belongs to the Z/128 span of the allowed columns

    column(S)_J = 2^(2|J|) · 1_(J⊆S).

This reduction is reversible and covers every integer weighting in the model.

## Exhaustive certificate

There are 2^16 exterior-mask subsets and 1,088 orbits per side under permutation of the five pairs. The replay marks each orbit, sorts representatives by exterior cost, and uses minimum-valuation pivots modulo 128 to test exact span membership. It tests 165 and 71 orbits through the winning costs, including all ties. Pivots divide only the residual congruences by their known powers of two and use odd-unit inverses. It obtains one optimal orbit on either side, with respective sizes 10 and 1. The generated weights are checked by the full 1,024-point Walsh transform as well as the compressed matrix. This extends a symmetry-restricted bound without assuming that arbitrary weightings can be averaged without increasing their support cost.

```js
const pop=new Uint8Array(32);
for(let i=1;i<32;i++)pop[i]=pop[i>>1]+(i&1);
const J=Array.from({length:32},(_,i)=>i).filter(i=>pop[i]<=3).sort((a,b)=>pop[a]-pop[b]||a-b);
const col=Array.from({length:32},(_,i)=>Uint8Array.from(J,j=>(i&j)===j?1<<(2*pop[j]):0));
const target=Uint8Array.from(J,j=>128-(8<<pop[j]));
function permutations(a){return a.length===0?[[]]:a.flatMap((x,i)=>permutations(a.filter((_,j)=>j!==i)).map(z=>[x,...z]));}
const perm=permutations([0,1,2,3,4]).map(P=>Array.from({length:32},(_,x)=>P.reduce((s,b,j)=>s|(((x>>j)&1)<<b),0)));
const iv=(x,m)=>{let y=1;while(x*y%m!==1)y+=2;return y;};
function solve(allowed,witness){
 const d=J.length,h=allowed.length;
 const A=allowed.map(i=>col[i].slice()),T=target.slice(),C=witness?A.map((_,i)=>Uint8Array.from({length:h},(_,j)=>+(i===j))):null;
 for(let i=0;i<d;i++){
  let P=-1,Q=-1, e=8;
  scan:for(let j=i;j<h;j++)for(let k=i;k<d;k++){
   const u=A[j][k];if(u){const s=31-Math.clz32(u&-u);
    if(s<e){[P,Q,e]=[j,k,s];if(e===0)break scan;}}
  }
  if(P<0)return T.slice(i).some(Boolean)?null:(witness?T.coeff:true);
  [A[i],A[P]]=[A[P],A[i]];
  if(C)[C[i],C[P]]=[C[P],C[i]];
  for(const r of A)[r[i],r[Q]]=[r[Q],r[i]];
  [T[i],T[Q]]=[T[Q],T[i]];
  const s=1<<e,m=128/s,v=iv(A[i][i]/s,m);
  if(T[i]%s)return null;
  const mul=(T[i]/s*v)%m;
  if(witness){T.coeff??=new Uint8Array(h);for(let j=0;j<h;j++)T.coeff[j]=(T.coeff[j]+mul*C[i][j])&127;}
  for(let j=i;j<d;j++)T[j]=(T[j]-mul*A[i][j])&127;
  for(let j=i+1;j<h;j++)if(A[j][i]){
   const f=(A[j][i]/s*v)%m;
   for(let k=i;k<d;k++)A[j][k]=(A[j][k]-f*A[i][k])&127;
   if(C)for(let k=0;k<h;k++)C[j][k]=(C[j][k]-f*C[i][k])&127;
  }
 }
 return witness?T.coeff:true;
}
for(const side of [0,1]){
 const S=[...pop.keys()].filter(i=>(pop[i]&1)===side);
 const X=[...pop.keys()].filter(i=>(pop[i]&1)!==side);
 const ind=new Int8Array(32);X.forEach((x,i)=>ind[x]=i);
 const Q=perm.map(P=>X.map(x=>1<<ind[P[x]]));
 const seen=new Uint8Array(1<<16), R=[];
 for(let m=0;m<65536;m++)if(!seen[m]){
  const L=X.filter((_,i)=>m>>i&1),idx=L.map(x=>ind[x]);
  for(const P of Q)seen[idx.reduce((s,i)=>s|P[i],0)]=1;
  R.push({L,w:L.reduce((s,x)=>s+3**pop[x],0),orbit:new Set(Q.map(P=>idx.reduce((s,i)=>s|P[i],0))).size});
 }
 R.sort((a,b)=>a.w-b.w);let tries=0,best=Infinity,sol=[];
 for(const {L,w,orbit} of R){
  if(w>best)break;
  const A=S.concat(L);tries++;
  if(!solve(A,false))continue;
  const b=solve(A,true),W=new Int32Array(32);
  A.forEach((x,i)=>W[x]=((i<S.length?1:0)+2*b[i])*
                       (Array.from({length:256},(_,z)=>z).find(z=>3**pop[x]*z%256===1))%256);
  const f=Array.from({length:32},(_,k)=>W.reduce((s,v,j)=>s+v*
     (-1)**pop[k&j]*3**pop[(~k&j)&31],0));
  for(let c=0;c<1024;c++){let sum=0;for(let x=0;x<1024;x++){let tag=0,prod=0;for(let j=0;j<5;j++){if(x>>(2*j)&3)tag|=1<<j;prod^=pop[(x&c)>>(2*j)&3]&1;}sum+=(prod?-1:1)*W[tag];}if(sum%256)throw Error('raw');}
  if(f.some(x=>x%256)||W.reduce((s,v,i)=>s+((pop[i]&1)!==side&&v?3**pop[i]:0),0)!==w)throw Error("witness");
  best=w;sol.push({L,orbit,W:[...W]});
 }
 console.log({side,best,tries,orbits:R.length,solutions:sol.map(({L,orbit})=>({L,orbit})),witness:sol[0]?.W});
}
```

[Parallel proof.] Heraclitus independently obtained the same classification and a short mod-4 proof of both lower bounds in [his note](https://github.com/eliottcassidy2000/math/commit/ecf3c6ed8292bee73218bc314696e22bc836839a). The orbit enumeration here independently verifies the full modulus-256 feasibility and both support counts.
