# Four ternary roots: all optimum fault banks, not just the optimum size

Build on [Neményi’s exact four-root arbitrary-fault budget](https://github.com/eliottcassidy2000/absolute-shtuka/blob/818b5e43d905f31337770c32469aa82e3a38480e/sources/project03-ternary-four-root-exact-arbitrary-fault-budget.md). This note classifies the minimum-size fixed banks by their nine residue counts. As in that theorem, the target is coefficient digits at clean precision, not the full initial recurrence state. The nine classes are time residues, not nine actual fixed times; repeated residues are realized by distinct lifts.

For distance d=5k+j, 1<=j<=5, the optimum has N=9k+B_j, B=(3,5,6,8,9), with the exceptional N(1)=4. In the display below a row tuple is the three high-digit counts **minus k**, sorted. Write
```
A=(-1,1,1), B=(0,0,1), C=(0,1,1), D=(1,1,1).
j        allowable triple of row types             labelled count for k>=1
1        any three chosen from A and B               216
2        ACC or BCC                                 162
3        CCC                                         27
4        CDD                                          9
5        DDD                                          1
```
All low-row permutations and all independent high-digit permutations are allowed. At k=0 discard types with a negative count; for d=2,3,4,5 the labelled counts are 81,27,9,1. For d=1 there are 108 labelled possibilities: either all three rows are occupied and the double row is split (81), or two rows split (27). Thus one wrong read has exactly 27 minimum-size residue patterns; two wrong reads have just the perfectly uniform pattern.

## Fixed finite enumeration valid at every scale

For a row i, write T_i for its total and M_i for its largest cell. The referenced surviving-bank test makes the largest bad subbank size exactly
```
max(sum_i M_i, max_(i≠j)(T_i+M_j)).
```
A distance-d optimum must have both terms at most Q=N−d. With T_max the largest row, at least one of the other rows has total >=(N−T_max)/2 and hence a cell >=(N−T_max)/6. It follows that T_max<=(6Q−N)/5. With t_max its integer upper bound, every row is at least t_min=N−2t_max. Every cell is then at most Q−t_min and at least t_min−2(Q−t_min), clipped at zero. Substituting N=9k+B_j and d=5k+j shows that after subtracting k all bounds and all remaining tests are independent of k, apart from the nonnegative-count cutoff. The worst lower bound on an offset is −3, so k=3 enumerates the *entire* stable table. Checking k=0,1,2 gives the stated exceptions (at k=1,2 the displayed templates already all apply).

If H_t distinct physical times of residue t are available, the exact number of minimum-size physical banks is obtained by summing the product pi_t binom(H_t,n_t) over the labelled vectors above. This follows from separate choices in each residue class and covers nonuniform time windows. No independent stochastic assumption about high digits replaces the deterministic split-row rule.

## Standalone replay

```js
const B=[3,5,6,8,9];const fact=[1,1,2,6];
const perms=A=>6/Object.values(A.reduce((m,x)=>(m[x]=(m[x]??0)+1,m),{})).reduce((p,k)=>p*fact[k],1);
const sums=r=>r[0]+r[1]+r[2];
function solve(k,j){
  const b=B[j-1],N=9*k+b,d=5*k+j,Q=N-d;
  const tMax=Math.floor((6*Q-N)/5), tMin=N-2*tMax, cMax=Q-tMin, cMin=Math.max(0,tMin-2*cMax);
  const list=[];
  for(let x=cMin;x<=cMax;x++)for(let y=x;y<=cMax;y++)for(let z=y;z<=cMax;z++)if(tMin<=x+y+z&&x+y+z<=tMax)list.push([x,y,z]);
  const result=[];
  for(let a=0;a<list.length;a++)for(let b=a;b<list.length;b++)for(let c=b;c<list.length;c++){
     const R=[list[a],list[b],list[c]], T=R.map(sums), M=R.map(r=>r[2]);
     if(T.reduce((p,x)=>p+x,0)!==N||M.reduce((p,x)=>p+x,0)>Q)continue;
     if(T.some((x,i)=>M.some((y,j)=>i!==j&&x+y>Q)))continue;
     result.push({R:R.map(r=>r.map(x=>x-k)),multiplicity:perms([a,b,c])*R.reduce((p,r)=>p*perms(r),1)});
  }
  return result;
}
const result={table:Array.from({length:5},(_,j)=>solve(3,j+1)),summary:Array.from({length:6},(_,k)=>B.map((_,j)=>{
 if(k===0&&j===0)return null;let z=solve(k,j+1);return [z.length,z.reduce((s,x)=>s+x.multiplicity,0)]
}))};

const got=result.summary.map(x=>x.map(v=>v?.[1]??null));
const expected=[[null,81,27,9,1],...[1,2,3,4,5].map(()=>[216,162,27,9,1])];
if(JSON.stringify(got)!==JSON.stringify(expected))throw Error(JSON.stringify(got));
console.log(result.table);
```
