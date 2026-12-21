# The cap-six crown on one admissible 99-tuple

**Finite-exact CRT certificate; prime occurrence conditional.** Take the [fixed-span determinant-two crown](https://github.com/eliottcassidy2000/math/blob/3bc3f96c0614160dbb7e9d573a030d9753653982/research/riemann-gilbreath-cap-six-full-crown-determinant-two.md) at root 271 mod 1155. Its three prefixes are 3263, 3245, 3623, and its three suffixes are 453436, 615436, 633436. As in the [checkerboard prime rectangle](https://github.com/eliottcassidy2000/math/blob/bfa96556df5e5f5fc9c97b8abbb832aa0c479d46/research/lagrange-gilbreath-checkerboard-single-parameter-prime-rectangle.md), place all nine words at roots of the form
`M n + r + X_i + Y_j`. Here the shifts within a shore need not be equally spaced. Each added guard prime is **shore-separable**, meaning its root phase may depend on the prefix or on the suffix or neither, but not both. The optimal common menu has **four** added composite-guard primes, and among shore-separable menus of that size the minimum possible largest prime is **29**.

## Attaining menu

The entries are root residues, in the listed order of rows or columns of the crown.

| Guard prime | Prefix-dependent phases | Suffix-dependent phases |
|---:|---|---|
| 13 | — | 1, 2, 1 |
| 17 | — | 9, 5, 9 |
| 23 | — | 6, 10, 10 |
| 29 | 11, 7, 19 | — |

Every one of the nine tapes uses eleven retained positions. The 1155 wheel leaves exactly five holes per corner. The new phases cover every hole and never hit a retained point. In row two, column one, the only way for a prime above 11 to remove more than one hole is 17, removing 42 and 76 in full offsets. Thus even if phases are allowed to vary arbitrarily by corner, at least four new primes are necessary.

For the sharp ceiling in the shore-separable model, any ceiling below 29 restricts the added guards to 13, 17, 19, 23. Represent their actions as subsets of the 45 labeled holes (five per corner). A legal row-phase assignment is three independently chosen safe residues, each tested against the three retained sets in its row; column assignments are the transpose. Take the union of both lists of masks at each prime, deleting dominated masks. The exact union census ends with 31,920 distinct masks, at most 42 covered holes. Thus 23 cannot suffice. This lower bound is specifically for shore separation, not for additive tables in which the same prime varies with both indices.

## The single-parameter lift

Let M be the product of all primes up to 99. At the old primes take the common root phase 271 and odd parity. At 13, 17, 23, 29 use the table. At every other prime up to 99 take the least common safe residue of the crown's 14-position envelope; such a residue exists. CRT gives an additive row and column decomposition because each prime depends on at most one index. Add disjoint large multiples of M to the row and column shifts. The replay checks that the 99 offsets are distinct and that every skipped odd site in each interval has a fixed prime divisor. Each retained form is nonzero modulo every prime dividing M. Every prime not dividing M exceeds 99, so 99 affine forms cannot exhaust its residue classes. Thus the 99 linear forms are admissible. Under Dickson's conjecture all nine blocks occur as consecutive-prime blocks at the same parameter n, with their six-versus-three fourth-row distinction unchanged. No actual occurrence has been certified.

## Exact replay

```js
const out=(()=>{

const A=[[0,6,10,22,28],[0,6,10,18,28],[0,6,18,22,28]];
const B=[[28,36,46,52,60,66,78],[28,40,42,52,60,66,78],[28,40,46,52,60,66,78]];
const T=A.map(a=>B.map(b=>[...new Set(a.concat(b))]));
const U=[...new Set(A.concat(B).flat())];
const old=[3,5,7,11],W=Array.from({length:40},(_,i)=>2*i).filter(t=>old.every(p=>(t+271)%p));
const H=T.map(L=>L.map(u=>W.filter(t=>!u.includes(t))));
const mod=(a,p)=>(a%p+p)%p, pop=x=>x.toString(2).replace(/0/g,"").length;
const P=Array.from({length:98},(_,i)=>i+2).filter(p=>Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d));
const ALL=(1n<<45n)-1n;
const pm=(p,i,j,r)=>H[i][j].reduce((m,t,k)=>m|(!mod(t+r,p)?1n<<BigInt(5*(3*i+j)+k):0n),0n);
function masks(p,shore){
 const R=Array.from({length:p},(_,r)=>r),Z=[];
 for(let h=0;h<3;h++){
  const cells=[];for(let i=0;i<3;i++)for(let j=0;j<3;j++)if((shore===0?i:j)===h)cells.push([i,j]);
  Z.push([...new Set(R.filter(r=>cells.every(([i,j])=>T[i][j].every(x=>mod(x+r,p)))).map(r=>cells.reduce((m,[i,j])=>m|pm(p,i,j,r),0n)))]);
 }
 return Z[0].flatMap(a=>Z[1].flatMap(b=>Z[2].map(c=>a|b|c)));
}
let D=[0n],counts=[];
for(let p of [13,17,19,23]){
 let M=[...new Set(masks(p,0).concat(masks(p,1)))];
 M=M.filter(a=>!M.some(b=>a!==b&&(a&b)===a));
 D=[...new Set(D.flatMap(a=>M.map(b=>a|b)))];counts.push([p,M.length,D.length]);
}
if(D.includes(ALL)||Math.max(...D.map(pop))!==42)throw Error("sharp small ceiling");
const double=[];
for(let p of P.filter(p=>p>11&&p<=78))for(let t of H[1][0]){
 if(T[1][0].some(x=>!mod(x-t,p)))continue;
 const h=H[1][0].filter(x=>!mod(x-t,p));
 if(h.length>1&&!double.some(a=>a.join()===[p,...h].join()))double.push([p,...h]);
}
if(JSON.stringify(double)!=="[[17,42,76]]")throw Error("four-guard lower");
const phase=new Map(P.map(p=>[p,p===2?[1,0,0,0,0]:
 old.includes(p)?[271%p,0,0,0,0]:
 p===13?[1,0,0,1,0]:
 p===17?[9,0,0,13,0]:
 p===23?[6,0,0,4,4]:
 p===29?[11,25,8,0,0]:
 [Array.from({length:p},(_,r)=>r).find(r=>U.every(x=>mod(r+x,p))),0,0,0,0]]));
function crt(j){
 let a=0n,m=1n;for(let [p,t] of phase){if(t[j]===undefined)throw Error("missing phase");let q=BigInt(p);while(a%q!==BigInt(t[j]))a+=m;m*=q;}
 return [a,m];
}
const [r,M]=crt(0),X=[0n,crt(1)[0]+10n*M,crt(2)[0]+20n*M],Y=[0n,crt(3)[0]+3n*M,crt(4)[0]+6n*M];
let F=new Set;
for(let i=0;i<3;i++)for(let j=0;j<3;j++){
 const x=r+X[i]+Y[j],a=new Set(T[i][j]);
 for(let t=0;t<=78;t+=2){
  const y=x+BigInt(t),div=P.filter(p=>y%BigInt(p)===0n);
  if(a.has(t)){if(div.length)throw Error("retained");F.add(y);}
  else if(!div.length)throw Error("hole");
 }
}
if(F.size!==99)throw Error("overlap");
return {counts, roots:[r,M,X,Y].map(x=>Array.isArray(x)?x.map(String):String(x))};

})();
if(out.counts.map(x=>x.join()).join(";")!=="13,43,43;17,5,157;19,21,2090;23,73,31920")throw Error("phase census");
```
