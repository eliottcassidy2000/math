# Sparse synchronized products push the periodic Gilbreath drift obstruction through 61

The [earlier certificate through 37](https://github.com/eliottcassidy2000/math/blob/300bc544695db53a228da78785ae19035c79e0fe/research/littlewood-gilbreath-periodic-drift-primorial-obstruction.md) left surviving 105-wheel product components at 41 and 43. These do **not** give viable periodic drift: just a few more named wheel factors kill all such components, provided we keep the same sign at each step.

**Result.** A mixed, periodically signed unit half-gap-difference word that passes every odd wheel through **61** indefinitely has signed drift divisible by **58,644,190,679,703,485,491,635**, the product of the odd primes through 61. Its period, if its drift is nonzero, has length at least **58,644,190,679,703,485,491,637**.

For a finite actual-prime consequence, let all the primes in the run exceed 61. A mixed nonzero-drift period shorter than this last integer can occur at most **60 full times**. If 61 copies occur, at each small p the first p copies read every period-index residue in every phase, giving precisely the indefinite wheel condition at p. This extends the applicability of the earlier finite 36-lap bound to much larger periods, but the smaller bound still applies at its original shorter range. No restriction on arbitrary aperiodic runs follows.

## Why the small product is enough

Let q be period length and S its signed drift. For a tested prime p with p not dividing S, p cannot divide q (the linear coefficient at some phase is then nonzero). Write r=q/S mod p. By the discriminant calculation in the previous proof, every phase must carry a nonzero quadratic nonresidue w_j, and
`w_(j+2)=2w_(j+1)−w_j+8(1−r s_j)`.
Negating all physical residues flips the signs and sends r to −r, so test r=1,...,(p−1)/2. The sign sum of the closed walk is S and is nonzero mod p by assumption.

For every other factor l≤37 used here, l divides S by the previous theorem. The physical residues return after q steps: the gap state returns because its net drift vanishes mod l; the residual position step must also be zero, or repeated laps hit zero at that prime. Thus the wheel states at these factors are genuinely closed, not just valid over one passage. This justifies taking the synchronized product of the p-discriminant graph with their ordinary ordered-pair graphs.

A mixed closed walk of nonzero signed weight mod p must project into a single strongly connected component with both signs and in which the signed edge labels are *not* a difference of vertex potentials. Test the latter by assigning potentials from one reverse spanning tree and checking every internal edge. Discarding the other components before adjoining the next factor is safe: projection of the exact same mixed word retains its nonzero weight mod p at every stage. Different local phases are allowed; incompatible choices of sign are not.

## Surviving candidate components before they die

Each chain below starts after the 105-wheel factor, then adjoins ordinary wheels at 11,13,17,19 in that order until no candidate component remains. It is not necessary to build the full product.

| Target prime | Ratio representative | Candidate SCC sizes at successive stages |
|---:|---:|---|
| 41 | 13 | 163,163 → none |
| 41 | 18 | 187,187 → none |
| 43 | 10 | 169 → none |
| 43 | 18 | 127 → none |
| 47 | 19 | 161,161,161 → none |
| 53 | 13 | 187,187 → none |
| 53 | 17 | 123,123,123,123 → none |
| 59 | none | none |
| 61 | 7 | 187,187 → none |
| 61 | 23 | 147,147 → none |

The test covers arbitrary period lengths. Its scope is still only the mixed periodic sign branch. Enlarging the prime bank does not prove the [deterministic prime-2-wall problem](https://arxiv.org/abs/2607.08712), and admissibility of a finite shape does not realize consecutive primes.

## Exact replay

```js
function mod(x,p){return (x%p+p)%p;}
function pair(p,allowed,acc){
 const n=allowed.length,I=new Int32Array(p).fill(-1);allowed.forEach((x,i)=>I[x]=i);
 const E=new Int32Array(2*n*n).fill(-1);
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)for(let t=0;t<2;t++){
  const z=I[mod(2*allowed[j]-allowed[i]+acc[t],p)];if(z>=0)E[2*(i*n+j)+t]=j*n+z;
 }return E;
}
function ordinary(p){let a=[];for(let i=1;i<p;i++){let x=i,y=p;while(y)[x,y]=[y,x%y];if(x===1)a.push(i);}return pair(p,a,[-2,2]);}
function discr(p,r){let Q=new Set(Array.from({length:p},(_,i)=>i*i%p));return pair(p,Array.from({length:p},(_,i)=>i).filter(i=>!Q.has(i)),[8*(1+r),8*(1-r)]);}
function product(A,B){
 const n=A.length/2,m=B.length/2,R=new Int32Array(2*n*m).fill(-1);
 for(let i=0;i<n;i++)for(let j=0;j<m;j++)for(let t=0;t<2;t++){const a=A[2*i+t],b=B[2*j+t];if(a>=0&&b>=0)R[2*(i*m+j)+t]=a*m+b;}return R;
}
function retain(E,p,condition){
 const n=E.length/2,F=new Int32Array(E.length).fill(-1);
 for(let i=0;i<n;i++)for(let t=0;t<2;t++){let y=E[2*i+t];if(y>=0){if(F[2*y+t]>=0)throw Error("not partial permutation");F[2*y+t]=i;}}
 const seen=new Uint8Array(n),order=new Int32Array(n);let j=0;
 for(let u=0;u<n;u++)if(!seen[u]){
  const S=[u];while(S.length){let x=S.pop();if(x<0){order[j++]=-1-x;continue;}if(seen[x])continue;
   seen[x]=1;S.push(-1-x);for(let t=0;t<2;t++){const y=E[2*x+t];if(y>=0&&!seen[y])S.push(y);}
  }
 }
 const c=new Int32Array(n).fill(-1),D=new Int32Array(n),P=new Int32Array(n).fill(-1);let id=0;const out=[];
 for(let j=n-1;j>=0;j--){const u=order[j];if(c[u]>=0)continue;
  const Q=[u];c[u]=id;for(let k=0;k<Q.length;k++){const x=Q[k];for(let t=0;t<2;t++){const y=F[2*x+t];if(y<0||c[y]>=0)continue;c[y]=id;D[y]=mod(D[x]-(t?1:-1),p);Q.push(y);}}
  let mask=0,bad=false;for(const x of Q)for(let t=0;t<2;t++){let y=E[2*x+t];if(y<0||c[y]!==id)continue;mask|=1<<t;if(mod(D[x]+(t?1:-1)-D[y],p))bad=true;}
  if(condition?mask===3&&bad:mask!==0){Q.forEach((x,i)=>P[x]=i);const a=new Int32Array(Q.length*2).fill(-1);Q.forEach((x,i)=>{for(let t=0;t<2;t++){let y=E[2*x+t];if(y>=0&&c[y]===id)a[2*i+t]=P[y];}});out.push(a);}
  id++;
 }return out;
}
function run(p,more){
 const W=retain(ordinary(105),p,false);let rows=[];
 for(let r=1;r<=(p-1)/2;r++){
  let C=W.flatMap(A=>retain(product(A,discr(p,r)),p,true));if(!C.length)continue;
  const v=[r,C.map(E=>E.length/2)];
  for(const l of more){C=C.flatMap(A=>retain(product(A,ordinary(l)),p,true));v.push(C.map(E=>E.length/2));if(!C.length)break;}
  rows.push(v);
 }return rows;
}
for(const p of [41,43,47,53,59,61]){
 const rows=run(p,[11,13,17,19]);
 if(rows.some(row=>row.at(-1).length))throw Error("still live at "+p);
 console.log(p,JSON.stringify(rows));
}
```
