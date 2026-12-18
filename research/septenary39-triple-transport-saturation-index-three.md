# The seven-point triple-transport lattice has exactly one factor of three

Let A have as columns the 5,040 permutation matrices acting on the 35 triples of a seven-element set, flattened into 1,225 coordinates. Let L be the integer column lattice and Sat(L) its rational span intersected with the ambient integer lattice. Then

    Sat(L)/L ≅ Z/3Z.

In particular the forced width-39 Fano target passes the **only** additive congruence that is not already a consequence of the rational linear span. This refines the [signed unscaling calculation](https://github.com/eliottcassidy2000/math/blob/31f2fa3944092169b155866eedffb2884b67bdb4/research/septenary39-signed-integral-lift-no-congruence-obstruction.md): the full transport lattice is not saturated, but the one actual torsion obstruction is not triggered. This says nothing about a nonnegative integral lift.

## Prime support of the index

On the complex functions of triples, the nested incidence spaces have dimensions 1,7,21,35; the rational rank note gives an elementary Gram proof. The successive invariant orthogonal summands have dimensions 1,6,14,14. The commutant of the permutation action has dimension four because an invariant matrix is constant precisely on each of the four intersection-size orbits on ordered pairs of triples. Thus each of the four summands is irreducible over C and they are pairwise inequivalent: any further splitting or equivalence would make the commutant larger.

Use the matrix-coefficient orthogonality relation for a finite group with its invariant inner products. In orthonormal bases of the four summands, the coefficient vectors of inequivalent irreducibles are orthogonal, and each coefficient of a d-dimensional irreducible has squared norm |S₇|/d. Equivalently the nonzero eigenvalues of A Aᵀ are 5040, 840 and 360, with multiplicities 1, 36 and 392. The remaining 796 eigenvalues are zero. If a prime p does not divide 2·3·5·7, reducing the integer characteristic polynomial mod p leaves 429 nonzero algebraic eigenvalues, so the rank of A Aᵀ and hence of A is at least 429 mod p. It cannot exceed the rational rank 429. Thus no prime outside 2,3,5,7 can divide the saturation index.

## Exact local checks

Mod 2, 5 and 7 the replay finds 429 unit pivots. Mod 3 the full matrix has rank 428. Working mod **9**, one gets 428 unit pivots and an additional nonzero residual column divisible by 3 after eliminating all those unit pivots. So the remaining invariant factor is divisible by 3 but **not** by 9. These statements and the prime-support calculation give the claimed group. The same matrix check includes the forced target mod 3; alternatively its known eightfold lift is already enough because 8 is coprime to 3.

## Replay

Start from the setup through `cells` in the [Singer symmetry replay](https://github.com/eliottcassidy2000/math/blob/1db2d4f5a515978269d1e2396577fea938b693fd/research/septenary-balanced39-no-singer-sevenfold-symmetry.md). The mod-9 pass uses full-coordinate elimination and maintains an identity block at the unit pivots, so nonunit entries in earlier coordinates are not discarded. The fixed column shuffle is just a way of reaching the local rank early; the full mod-3 upper-rank check processes all columns using two BigInt bitplanes.

```js
function lin3(){
 const N=1225,F=(1n<<1225n)-1n,L=[],b=Array.from({length:N},(_,i)=>1n<<BigInt(i));let rank=0;
 function push(a,c,insert){for(let i=0;i<N&&(a|c);i++)if((a|c)&b[i]){
   if(!L[i]){if(insert){L[i]=a&b[i]?[a,c]:[c,a];rank++;}return false;}
   let [u,v]=L[i];if(a&b[i])[u,v]=[v,u];
   const ab=F^(a|c),uv=F^(u|v);
   const aa=(a&uv)|(c&v)|(ab&u);
   c=(c&uv)|(a&u)|(ab&v);a=aa;
  }return true;}
 for(const P of perms)push(cells(P).reduce((z,k)=>z|b[k],0n),0n,true);
 return {rank,ok:push(desired.reduce((z,x,k)=>x===1?z|b[k]:z,0n),desired.reduce((z,x,k)=>x===2?z|b[k]:z,0n),false)};
}

const N=1225, allCols=perms.map(cells), order=Array.from({length:allCols.length},(_,i)=>i);
let seed=1902;for(let i=order.length-1;i>0;i--){seed=(Math.imul(seed,1664525)+1013904223)>>>0;const j=seed%(i+1);[order[i],order[j]]=[order[j],order[i]];}
function run(p,q,k){
 const Mt=Array.from({length:q},(_,i)=>Uint8Array.from({length:q},(_,j)=>(i*j)%q)), inv=Mt.map(M=>M.indexOf(1)), R=[], B=[], D=[];
 function subtract(a,b,i){const j=a[i];if(!j)return;const m=Mt[q-j];for(let t=0;t<N;t++){const w=a[t]+m[b[t]];a[t]=w>=q?w-q:w;}}
 function red(v){for(let j=0;j<R.length;j++)subtract(v,B[j],R[j]);return v;}
 let steps=0;
 for(const n of order){steps++;const v=new Uint8Array(N);for(const i of allCols[n])v[i]=1;red(v);
  const i=v.findIndex(x=>x%p);
  if(i>=0){
   const a=Mt[inv[v[i]]];for(let t=0;t<N;t++)v[t]=a[v[t]];for(const b of B)subtract(b,v,i);R.push(i);B.push(v);
  }else if(v.some(Boolean))D.push(v);
  if(R.length===k&&(q===p||D.some(x=>red(x.slice()).some(Boolean))))break;
 }
 const t=red(new Uint8Array(desired)), z=D.map(x=>red(x.slice())).find(x=>x.some(Boolean));
 if(z&&q===p*p){
  const i=z.findIndex(x=>x), a=z[i]/p, ai=inv[a], lambda=(ai*(t[i]/p))%p;
  if(t.some((u,i)=>(u-lambda*z[i])%q))throw Error("lift failure");
 }
 return [p,q,steps,R.length,z?z.findIndex(x=>x):-1,t.every(x=>x%p===0)];
}
const M=[run(2,2,429),run(3,9,428),run(5,5,429),run(7,7,429)];
if(JSON.stringify(M)!=="[[2,2,502,429,-1,true],[3,9,502,428,158,true],[5,5,502,429,-1,true],[7,7,502,429,-1,true]]")throw Error("local index");
const m3=lin3();if(m3.rank!==428||!m3.ok)throw Error("mod 3");
```
