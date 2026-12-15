# Four-axis Hessian ideal: exact threshold for the eight-plane linear relaxation

For the fixed [eight-plane sextic](https://github.com/hodge-computer/sextics/blob/83fbf5c9a0afe9136ce4f1ed324d085a2c899bd0/data/eight-plane-configuration/instance.rec), the linearized method behind the [three-axis exclusion](https://github.com/eliottcassidy2000/math/blob/5536688d9c33a52fe371ca192b8b773c226cc4a1/research/hodge-eight-plane-degree-seven-three-coordinate-complex.md) reaches a sharp change at four coordinate axes. The degree-eight span of their ten Hessian entries is **all** of the degree-eight Jacobian quotient. More strongly, just the first eight entries in lexicographic upper-triangular order suffice, for **each** of the fifteen axis choices; seven entries never suffice. This is an exact boundary of the relaxed linear test, not an exclusion of four-axis denominators.

Let S=C[Z_0,…,Z_5], J=(F_i), R=S/J. For four distinct coordinate indices I write H_I=(F_ij : i≤j in I) and K_I=(H_I) in R. The fifteen graded quotients R/K_I have the same Hilbert function:
```
degree        0   1   2   3   4    5    6    7    8+
dimension     1   6  21  56  116  186  216  106   0
```

## Rank certificate

The original sextic is smooth; the six quintic derivatives form a regular sequence, giving Hilbert series (1+t+⋯+t^4)^6 for R. The exact modular replay below adds columns to J before computing the rank increment. At p=101, for each I:
* Degree seven: J has rank 126, and all 560 Hessian columns (ten slots, each with 56 cubic monomials) add independent directions.
* Degree eight: J has rank 336, and the first eight Hessian entries (1008 quartic columns) add 951 independent directions, the whole of R_8.

The Jacobian ranks are their exact characteristic-zero dimensions, and rank of each combined block can only increase under passage to characteristic zero. Dimension of source and target give the matching upper bounds. Injectivity in coefficient degree three implies injectivity in lower coefficient degrees: multiply any relation by a nonzero monomial to make all coefficients cubic. Surjectivity in ambient degree eight implies surjectivity in higher degrees by multiplication by monomials. Seven entries could only supply 7·126=882 directions in degree eight, less than 951, proving minimality of eight among these entries.

For all ten entries the degree-eight kernel has dimension 1260−951=309, of which exactly 45 dimensions are the constant skew Koszul relations (the Hessian entries are independent by the degree-seven test). The quotient by those known relations therefore has dimension **264**. At coefficient degrees at most three there is no kernel. This pinpoints where the three-coordinate proof that relies on a purely skew kernel stops working. The legal vector of slots comes from products of four quadratic coefficients in one field; a vector found in the 309-dimensional kernel is not a legal field without that nonlinear check.

## Replay

Run the script with the pinned instance as input. It adapts the rank replay for the three-axis result to the two adjacent degrees and all four-axis choices. Every listed arithmetic operation is over integers of small magnitude before reduction, and the script counts modular pivots. No Lean run or upstream submission is claimed.

```js
const raw=require('node:fs').readFileSync(process.argv[2],'utf8');
const emit=()=>{};
const four=(raw,P,d)=>{
const m=raw.match(/^F: ([\s\S]*?)^A:\s*(.*)$/m), names=['X0','X1','X2','Y0','Y1','Y2'], pw=names.map((_,i)=>16**i), inv=new Int32Array(P);inv[1]=1;for(let i=2;i<P;i++)inv[i]=P-Math.floor(P/i)*inv[P%i]%P;
const lee=(s)=>s.trim().replace(/\s+/g,'').match(/[+-]?[^+-]+/g).map(u=>{let [t,b='1']=u.split('/'),a=1,ex=Array(6).fill(0),sg=1;if(t[0]==='-')sg=-1;t=t.replace(/^[+-]/,'');for(const f of t.split(/(?<!\*)\*(?!\*)/)){let [n,e='1']=f.split('**');if(names.includes(n))ex[names.indexOf(n)]=+e;else a=a*(Number(n)%P)%P;}if(Number(b)%P===0)throw Error('bad prime');return [ex.reduce((s,e,i)=>s+e*pw[i],0),(sg*a*inv[Number(b)%P]%P+P)%P,ex];});
const F=lee(m[1]),A=lee(m[2]);if(F.length!==236)throw Error(F.length);
const mon=(k)=>{let a=[];const f=(j,r,c)=>{if(j===5){a.push(c+r*pw[j]);return;}for(let i=0;i<=r;i++)f(j+1,r-i,c+i*pw[j]);};f(0,k,0);return a;};
const rows=mon(d), idx=new Map(rows.map((v,i)=>[v,i])), basis=Array(rows.length);let r=0;const push=(seed,shift)=>{const a=new Int32Array(rows.length);for(const [k,x] of seed)a[idx.get(k+shift)]=x;for(let i=0;i<a.length;i++)if(a[i]){const b=basis[i],s=(a[i]%P+P)%P;if(!s)continue;if(!b){const t=inv[s];for(let j=i;j<a.length;j++)if(a[j])a[j]=((a[j]%P+P)%P)*t%P;basis[i]=a;r++;return;}for(let j=i;j<a.length;j++)if(b[j])a[j]-=b[j]*s;}};
for(let i=0;i<6;i++){const df=F.filter(([k,x,e])=>e[i]&&x).map(([k,x,e])=>[k-pw[i],x*e[i]%P]);for(const t of mon(d-5))push(df,t);}
const J=r,base=basis.slice(), out=[];const diff=(i,j)=>F.filter(([k,x,e])=>e[i]&&e[j]>(i===j?1:0)&&x).map(([k,x,e])=>[k-pw[i]-pw[j],x*e[i]*(e[j]-(i===j?1:0))%P]);
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let k=j+1;k<6;k++)for(let l=k+1;l<6;l++){for(let z=0;z<basis.length;z++)basis[z]=base[z];r=J;
let I=[i,j,k,l];let entries=I.flatMap((u,s)=>I.slice(s).map(v=>[u,v])); if(d===8)entries=entries.slice(0,8); for(const [u,v] of entries)for(const t of mon(d-4))push(diff(u,v),t);console.log(I.join(""),r-J);out.push([I,r-J]);}
return {J,out};}; console.log(JSON.stringify(four(raw,101,7))); console.log(JSON.stringify(four(raw,101,8)));
```
