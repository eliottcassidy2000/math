# Exact finite lifetime of the shortest mixed 210-drift period

The [3/5/7 drift veto](https://github.com/eliottcassidy2000/math/blob/2a70e46a77aa1adfb2dab809fc2bff89a6ae2920/research/ramanujan_gilbreath_periodic_cold_drift_veto_210.md) forces the shortest possible persistent positive-drift mixed candidate to have period at least 107. Equality forces 106 increases by 2 and one decrease by 2 in full-gap units. It is unique up to rotation. Number phases from 0, placing the minus sign last.

**Exact all-wheel lifetime over every rotation:** the maximal admissible window has **878 gaps, hence 877 cold comparisons**. Rotation 96 attains it and can append a downward full-gap change of 8 to launch hot half-height 4. There is no claim of occurrence on consecutive primes.

## Two quadratic axes

For any m>0 put L=m+2 and take the period of L−1 increases and one decrease. Full-gap drift is 2m. With first gap g at phase 0, offset from the first label at block n and position k is
```
P(n,k)=Lm n²+L(g+1)n+k(g+2mn+k−1),   0≤k<L.
```
At odd p≤L, completing the square in k gives each whole block's image as C_n+Q, with Q the squares including 0 and
```
C_n=2m n²+2(g+m+1)n−(g−1)²/4.
```
If p divides m, take g=−1 mod p, so every chart has the same missing residue. Thus 107 really is the minimum period that survives all three named small wheels. Otherwise, varying g moves the vertex of C_n arbitrarily, even if p divides L. A hole across a series of complete block charts is a consecutive run of n on which a fixed value minus 2m n² is a nonsquare, up to translation of n. If −2m is nonsquare, p−1 charts can pass by placing the vertex at the unvisited n and taking its center as the hole. At p complete charts, the two square-image sets in the sum both have (p+1)/2 elements, which forces coverage of every residue. This background calculation concerns complete charts, not the extra terminal label.

## Exact two-prime veto and witness

For each rotation, generate offsets A with g=0. In a window of length ell beginning at phase r, the actual offsets are A_(r+j)−A_r+jg for 0≤j≤ell. A prime passes exactly when some first-gap residue leaves an omitted label residue. For 879 gaps, 31 leaves only phases 93 through 98 and 29 rules out all six. For 878 gaps at phase 96 every prime up to the number of labels passes, both before and after the hot append. Larger primes cannot be filled by that many labels. CRT picks one even g realizing the separate gap residues and a positive initial label avoiding the occupied classes; g can be raised by a full modulus to make gaps positive. This certifies only wheel admissibility.

[Prime-ending flow](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/prime-ending-circulation) prompted retaining drift; [projected wheel vetoes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/divisor-symmetry-unit-quotient/projected-wheel-veto-weighted-cap.md) prompted retaining the rotation until every phase was tested; [radial band filtering](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/radial-band-filter) prompted using a cheap wheel as a first filter and carrying the surviving exceptional phases into the second.

## Exact replay

```js
function check(){
  function ps(N){const P=[];for(let p=2;p<=N;p++)if(!P.some(q=>q*q<=p&&p%q===0))P.push(p);return P;}
  function tape(m,q){
   const L=m+2,A=[0];let g=0,s=0;
   for(let i=0;i<q*L;i++){s+=g;A.push(s);g+=i%L===L-1?-2:2;}
   return A;
  }
  function local(A,p){
   const B=A.map(v=>v%p),seen=new Uint32Array(p);
   for(let g=0;g<p;g++){
    let count=0,k=0;
    for(const a of B){
     let z=a+k;if(z>=p)z-=p;
     if(seen[z]!==g+1){seen[z]=g+1;if(++count===p)break;}
     if((k+=g)>=p)k-=p;
    }
    if(count<p)return [g,Array.from(seen).findIndex(i=>i!==g+1)];
   }
   return null;
  }
  function test(m,q){
   const A=tape(m,q), fails=[], W=[];
   for(const p of ps(A.length)){
     const x=local(A,p);
     if(x===null)fails.push(p);else W.push([p,...x]);
   }
   return {m,q,count:A.length,fails,small:W.filter(([p])=>p<50)};
  }
  const L=107,U=tape(105,11);
  const prefix=(r,n)=>U.slice(r,r+n+1).map(v=>v-U[r]);
  function fails(A){return ps(A.length).filter(p=>!local(A,p));}
  const sur=[];
  for(let r=0;r<L;r++){
   const A=prefix(r,879);
   if(local(A,31))sur.push([r,fails(A)]);
  }
  const Z=prefix(96,878),delta=Z.at(-1)-Z.at(-2);
  return {sur,plain:fails(Z),hotUp:fails(Z.concat(Z.at(-1)+delta+8)),hotDown:fails(Z.concat(Z.at(-1)+delta-8)),checks:ps(Z.length).length, m31:local(Z,31)};
}
const r=check(), eq=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error([a,b]);};
eq(r.sur,[[93,[29]],[94,[29]],[95,[29]],[96,[29]],[97,[29]],[98,[29]]]);
eq(r.plain,[]);eq(r.hotDown,[]);
```
