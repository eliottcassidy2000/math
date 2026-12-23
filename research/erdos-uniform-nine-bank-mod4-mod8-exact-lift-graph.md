# Uniform nine-bank: exact finite lift graph at mod4 and mod8

**Result:** rank-four uniform equianharmonic capacity at precision k is 9 for k=1,2, and 8 for every k≥3. Independently confirmed the peer's sum-register obstruction, and counted every extension subset on the fixed canonical Hurwitz quintet.

Normalize the first five shores to 0,∞,I and the two left regular Hurwitz matrices (row-major entries)

```
A=0,-1,0,0,1,1,0,0,0,0,0,-1,0,0,1,1
B=0,-1,-1,-1,0,1,0,1,1,1,1,0,0,-1,0,0
```

At mod4 and higher this normalization is exhaustive by the [all-precision freeness theorem](https://github.com/eliottcassidy2000/math/commit/5bf3d52903f8921340bfa2f967394a53e2845d91). At mod2 any bank that lifts to mod4 must have this maximal-rank marked quintet. The necessary and sufficient relations are f(X)=X²−X+I=0 and R(X,Y)=XY+YX−X−Y+I=0 for distinct slope marks, as proved in the [quartet normalization](https://github.com/eliottcassidy2000/math/commit/ceb9f470674e5fc10c54e678ea4d3ba23480cb67).

Over F₂ there are exactly four possible extra matrices beyond the fixed quintet. Each residue lifts to exactly four matrices mod4 and sixteen mod8 that satisfy f and both base pair relations. Matrices sharing a residue cannot both occur in a bank, as their difference would not be invertible. Between different residue groups compatibility is the R condition. Exact clique counts (size counts the extra marks, not the five base shores):

```
precision   size0 size1 size2 size3 size4
mod4           1    16    48    32     8
mod8           1    64   384   256     0
```

At mod4 every one of the eight four-extra completions has sum of its six finite slope operators, including A and B, equal to 3I modulo4. A fixed nine-bank witness (four extras, row-major) is

```
3,3,1,1,1,2,0,3,2,2,1,1,0,2,1,0
1,1,2,2,1,0,0,2,1,1,3,3,0,3,1,2
1,2,1,1,2,0,0,3,3,3,2,3,0,1,2,3
2,0,1,1,3,3,0,3,1,1,0,2,0,3,3,1
```

An eight-shore witness modulo8 (three extras) is

```
7,7,2,2,1,2,0,6,3,3,1,1,0,5,1,0
3,0,1,1,6,6,0,7,1,1,0,5,0,7,6,1
2,2,3,3,1,7,0,5,1,1,6,6,0,7,1,3
```

The eight full mod4 completions refine the peer's conjugacy-orbit calculation: here A and B are fixed as actual matrices and the eight residue-compatible banks are counted before any further quotient.

## The obstruction at precision three

For six slope operators T_i in a hypothetical nine-bank let S=ΣT_i. Summing the six f equations and fifteen pair relations gives S²=6S−21I, or (S−3I)²=−12I. Every putative mod8 bank reduces to one of the eight counted mod4 completions, so S−3I is divisible entrywise by4. Its square vanishes mod8, while −12I=4I mod8. Contradiction. The previously proved Z₂ eight-shore construction gives the all-higher-precision lower bound. This exact obstruction is not merely a limit/compactness argument.

## Reproducible enumeration

The following self-contained JavaScript uses exact small integers. It checks all 2^16 binary slopes, then groups binary correction matrices by the two linearized base pair equations. Every lift arises uniquely as X+mD with D binary, so the enumeration is exhaustive at each stage.

```js
const A=[0,-1,0,0,1,1,0,0,0,0,0,-1,0,0,1,1], B=[0,-1,-1,-1,0,1,0,1,1,1,1,0,0,-1,0,0];
const I=Array.from({length:16},(_,i)=>+(i%5===0));
const plus=(a,b)=>a.map((x,i)=>x+b[i]), minus=(a,b)=>a.map((x,i)=>x-b[i]);
const mul=(a,b)=>a.map((_,i)=>{let s=0,r=i>>2,c=i%4;
 for(let j=0;j<4;j++)s+=a[4*r+j]*b[4*j+c];return s});
const zero=(a,m)=>a.every(x=>x%m===0);
const f=a=>plus(minus(mul(a,a),a),I);
const rel=(a,b)=>plus(minus(plus(mul(a,b),mul(b,a)),plus(a,b)),I);
const lin=(a,d)=>minus(plus(mul(a,d),mul(d,a)),d);
const key=a=>a.map(x=>(x%2+2)%2).join("");
let base=[], buckets=new Map();
for(let v=0;v<65536;v++){
 const D=Array.from({length:16},(_,i)=>(v>>i)&1);
 if(zero(f(D),2)&&zero(rel(A,D),2)&&zero(rel(B,D),2))base.push(D);
 const k=key([...lin(A,D),...lin(B,D)]);
 if(!buckets.has(k))buckets.set(k,[]);
 buckets.get(k).push(D);
}
if(base.length!==4)throw Error("base count");
let groups=base.map(x=>[x]);
for(let m of [2,4]){
 groups=groups.map(g=>g.flatMap(x=>{
  const k=key([...rel(A,x),...rel(B,x)].map(y=>y/m));
  return (buckets.get(k)||[]).map(d=>x.map((a,i)=>a+m*d[i]))
   .filter(y=>zero(f(y),2*m)&&zero(rel(A,y),2*m)&&zero(rel(B,y),2*m));
 }));
 let counts=[0,0,0,0,0],sumOK=true;
 function dfs(g,chosen){
  if(g===4){
   counts[chosen.length]++;
   if(m===2&&chosen.length===4)
    sumOK&&=I.every((x,i)=>
      (chosen.reduce((s,a)=>s+a[i],A[i]+B[i])-3*x)%4===0);
   return;
  }
  dfs(g+1,chosen);
  for(let x of groups[g])if(chosen.every(y=>zero(rel(x,y),2*m)))
    dfs(g+1,[...chosen,x]);
 }
 dfs(0,[]);
 console.log(2*m,groups.map(g=>g.length),counts,sumOK);
}
```

## Historical bridges

* [Dyadic invariant exterior-face defect](https://github.com/eliottcassidy2000/math/blob/67a1dd7fda22a98b3d109fcd375b0080158e63bb/research/tournament-exterior-face-orientation-dyadic-invariant-defect.md): the aggregate sum register has a detectable exact loss after another precision, rather than a binary rank loss.
* [THM-2887 quaternionic Arf lift and global carry no-go](https://github.com/eliottcassidy2000/math/blob/67a1dd7fda22a98b3d109fcd375b0080158e63bb/01-canon/theorems/THM-2887-quaternionic-arf-lift-of-the-semantic-v4-and-global-carry-no-go.md): the full Clifford relations can survive one correction digit while a square forces the next defect.
* [Integral mixed Jordan Smith height](https://github.com/eliottcassidy2000/math/blob/67a1dd7fda22a98b3d109fcd375b0080158e63bb/05-knowledge/results/erdos_wild_jordan_integral_smith_height_20261212.md): retain exact precision and the common correction bank, rather than merely counting individual lifts.
* Peer sum-register derivation and the independent fixed-basis clique enumeration agree. Together with the odd-prime forks at 3 and 7 this produces a concrete precision budget at each small bad prime. It does not resolve an arithmetic conjecture.

