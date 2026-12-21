# Eleven-primary linear unread torsion first needs thirteen colors

Continue the [linear-palette ladder for orders five and seven](https://github.com/eliottcassidy2000/math/blob/32bff3a1af1190bd99277766171d0bdf1472b252/research/hardy-gilbreath-linear-three-shore-five-seven-torsion-minima.md) under the same one-color-per-shore, no-repeated-pair rule. **Thirteen total colors are necessary and sufficient for an 11-primary defect.** One width-three partial Latin mask on shores (4,4,5) has exactly ℤ/11 torsion:
```
000 011 022 033 113 124 132 204 220 301 314
```
After gauging away the zero register on each shore, the 11-by-11 determinant has absolute value 11. This is a result about finite unread masks, not the minimum in the unrestricted squarefree model or about prime occurrence.

## Exhaustion below thirteen colors

With one color on a shore there is no torsion; with two, [Fermat's thin-shore law](https://github.com/eliottcassidy2000/math/blob/13850037acd10cebb2650523ff116d6d2eba5768/research/fermat-gilbreath-linear-three-shore-torsion.md) bounds the order by the smaller other shore, at most five at these widths. The remaining cases embed in (3,3,6), (3,4,5) or (4,4,4). It is enough to consider masks with at most a+b+c−2 rows: take any subset of rows forming a basis over ℚ. It retains the rational rank and cannot have larger modular rank than the original mask. At least four rows are required for any modular dependence: each row in a putative nonzero dependence needs another row sharing each of its three colors, and linearity makes those three distinct.

Work first with occupancy patterns on the a-by-b board, modulo row and column permutations. For one representative of each occupancy orbit, assign symbols with no row or column repetition, introducing new symbols in order of first use. The complete search at total size 12 checks 1,105, 6,376 and 17,973 such symbol assignments, respectively; none drops rank modulo 11. These are enumeration counts after the specified search reductions, not numbers of fully labeled masks or a count modulo any extra occupancy stabilizer. Compare the modular rank at 65521 for a certified rational rank: each matrix row has Euclidean norm at most two, and relevant determinants are bounded by 2^11. The width-13 search finds the displayed witness.

## Exact replay
```js
function rk(A,p){let B=A.map(x=>x.map(z=>(z+p)%p)),r=0;for(let c=0;c<B[0]?.length;c++){let i=B.findIndex((x,i)=>i>=r&&x[c]);if(i<0)continue;[B[i],B[r]]=[B[r],B[i]];let u=B[r][c];for(let j=r+1;j<B.length;j++)if(B[j][c]){let v=B[j][c];for(let k=c;k<B[j].length;k++)B[j][k]=((u*B[j][k]-v*B[r][k])%p+p)%p;}r++;}return r;}

function perms(n){let L=[];function go(a){if(a.length===n){L.push(a);return;}for(let i=0;i<n;i++)if(!a.includes(i))go([...a,i]);}go([]);return L;}
function orb(a,b,c,p){let permA=perms(a),permB=perms(b);
 const all=(1<<(a*b)),map=new Uint8Array(all),pc=new Uint8Array(all);for(let i=1;i<all;i++)pc[i]=pc[i>>1]+(i&1);
 const transforms=permA.flatMap(A=>permB.map(B=>Array.from({length:a*b},(_,i)=>1<<(A[Math.floor(i/b)]*b+B[i%b]))));
 let R=new Int32Array(a),C=new Int32Array(b),E=[],n=0,hit=null,orbits=0;
 let m=a+b+c-2;let rows=Array.from({length:a*b},(_,j)=>Array.from({length:c},(_,k)=>{let x=Array(m).fill(0);let i=Math.floor(j/b),l=j%b;if(i)x[i-1]=1;if(l)x[a-1+l-1]=1;if(k)x[a+b-2+k-1]=1;x[m-1]=-1;return x;}));
 for(let h=0;h<all;h++){if(map[h]||pc[h]>m||pc[h]<4)continue;orbits++;
  let V=[];for(let i=0;i<a*b;i++)if((h>>i)&1)V.push(i);
  for(let t of transforms){let q=0;for(let u of V)q|=t[u];map[q]=1;}
  function f(i,q){if(hit)return;if(i===V.length){n++;const M=E.map(([j,k])=>rows[j][k]);if(rk(M,65521)<=rk(M,p))return;hit=E.map(([j,k])=>[Math.floor(j/b),j%b,k]);return;}
   let x=Math.floor(V[i]/b),y=V[i]%b;
   for(let z=0;z<Math.min(c,q+1);z++){let k=1<<z;if((R[x]|C[y])&k)continue;R[x]|=k;C[y]|=k;E.push([V[i],z]);f(i+1,Math.max(q,z+1));E.pop();R[x]^=k;C[y]^=k;}
  }
  f(0,0);if(hit)return {a,b,c,p,n,orbits,hit};
 }
 return {a,b,c,p,n,orbits,hit};
}
function det(E,a,b,c){
 const n=a+b+c-2,M=E.map(([i,j,k])=>{let x=Array(n).fill(0n);if(i)x[i-1]=1n;if(j)x[a+j-2]=1n;if(k)x[a+b+k-3]=1n;x[n-1]=-1n;return x;});
 let D=1n,sg=1n;
 for(let i=0;i<n-1;i++){
  const z=M.findIndex((a,k)=>k>=i&&a[i]);if(z<0)return 0n;
  if(z!==i){[M[z],M[i]]=[M[i],M[z]];sg=-sg;}
  const u=M[i][i];for(let x=i+1;x<n;x++){for(let y=i+1;y<n;y++){const v=u*M[x][y]-M[x][i]*M[i][y];if(v%D)throw Error("exact");M[x][y]=v/D;}M[x][i]=0n;}D=u;
 }
 const v=M[n-1][n-1]*sg;return v<0n?-v:v;
}

const L=[[3,3,6],[3,4,5],[4,4,4],[4,4,5]].map(a=>orb(...a,11));
if(JSON.stringify(L.map(x=>[x.n,x.orbits,!!x.hit]))!=="[[1105,25,false],[6376,74,false],[17973,258,false],[88353,267,true]]")throw Error("census");
if(det(L.at(-1).hit,4,4,5)!==11n)throw Error("witness");

```
