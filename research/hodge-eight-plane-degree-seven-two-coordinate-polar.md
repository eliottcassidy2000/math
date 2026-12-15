# Eight-plane case: degree-seven two-coordinate polar denominators are impossible

For the [fixed eight-plane instance](https://github.com/hodge-computer/sextics/blob/83fbf5c9a0afe9136ce4f1ed324d085a2c899bd0/data/eight-plane-configuration/instance.rec), no degree-seven certificate can have denominator

    D = a F_i + b F_j + L F,

where a,b are arbitrary complex homogeneous quadratics, L is linear, and F_i,F_j are any two of the six coordinate partial derivatives. No restriction on numerator, parity or quotient is made. This extends the [one-coordinate polar exclusion](https://github.com/eliottcassidy2000/math/blob/15b4971e062d2e36dc6b3bc0f0dace4f2dcf580e/research/heraclitus_hodge_eight_plane_degree_seven_coordinate_polar_obstruction_20261215.md) and uses the certificate identities discussed in [upstream #176](https://github.com/hodge-computer/sextics/discussions/176). It is not a degree-seven exclusion for arbitrary denominators.

## Two shared Jacobian equations

Let J=(F_i), R=S/J, A=X0³Y0³. Reducing the cleared identity modulo F and using coprimality shows AD−N·∇F=FB. The next equation gives D(B+div N)−N·∇D∈(F). Computation below shows multiplication by A is injective on R_7 and R_8. The first injectivity forces an arbitrary possible degree-seven D to be D=w·∇F, with quadratic coefficients w_i. For any such expression, the first equation and Euler's identity give N≡Aw−(B/6)x modulo J: the remaining relation among the regular-sequence partials is Koszul. Since x·∇D=7D lies in J, the second equation gives A wᵀ Hess(F) w∈J; the second injectivity gives wᵀ Hess(F) w∈J_8. Adding (L/6)x to w adds only terms in J to this quadratic expression, since Hess(F)x=5∇F. Hence the L F part does not affect this test.

## The two-coordinate kernel is exactly Koszul

For i≠j, put (P,Q,T)=(F_ii,F_ij,F_jj). The map (U,V,W)↦UP+VQ+WT mod J_8 on three quartic slots has rank 375 of 378 at p=101, **for every coordinate pair**, and the degree-eight Jacobian block has rank 336 (all its columns). Thus over characteristic zero its kernel has dimension at most 3. The Hessian triple is linearly independent since otherwise even the unreduced rank could not exceed 252. Its three scalar Koszul relations are independent and already in that kernel, so they are the entire kernel over C.

If (a²,2ab,b²) of two quadratics is a nonzero element of that kernel, it equals M(P,Q,T)ᵀ for a nonzero scalar skew 3×3 matrix M. A nonzero left-null vector of M gives a nonzero binary quadratic relation on a,b. As C[x] is an integral domain and the binary quadratic splits over C, a,b are proportional, including either coordinate zero. But then the three coefficients span at most a one-dimensional space, whereas M(P,Q,T)ᵀ spans two dimensions by independence of P,Q,T and rank(M)=2. This contradiction excludes the pair. The isolated one-coordinate checks also give full rank 126 of 126. If a=b=0, D=LF is inadmissible.

## Exact arithmetic and transfer

Use the protected record linked above (blob 830e155dc0338967885601dedeb71ee5b86ce8f1). For reduction at 5, F_i divided by its own leading pure-power coefficient is x_i^5 + 5E_i. Thus every monomial of a fixed degree reduces to the standard monomials (each exponent <5) by replacing an x_i^5 factor, spending one 5-adic digit at each step. The standard monomials generate the degree module over Z_5 by reduction and Nakayama. The sextic is smooth by good Fermat reduction, so the characteristic-zero Hilbert series is (1+t+⋯+t⁴)^6. Their count equals that rank, hence the standard monomials form a free basis. This justifies the mixed-precision reduction over the original coefficient lattice, not merely at a Fermat proxy.

Eliminating the matrix of A multiplication mod 125 and separating unit pivots from rows divisible by 5 gives
- degree 7: 666 columns, 1686 outputs; successive pivot counts (268,344,54);
- degree 8: 951 columns, 1506 outputs; (313,524,114).
All columns are accounted for, so the maps are injective over Q_5, hence over Q and C. Division after removing the unit-pivot rows is legitimate over Q_5, with one digit lost per round.

The source record is the script input. Run below with Node as `node replay.js path/to/instance.rec`. There were no Lean runs and no existence claim.

```js
const raw = require('node:fs').readFileSync(process.argv[2], 'utf8');
const adic = (raw,k,d)=>{
 const P=5**k;const m=raw.match(/^F: ([\s\S]*?)^A:\s*(.*)$/m), names=['X0','X1','X2','Y0','Y1','Y2'], pw=names.map((_,i)=>16**i); const inverse=(a,p)=>{a=(a%p+p)%p;let [x,y,b,c]=[a,p,1,0];while(y){const t=Math.floor(x/y);[x,y,b,c]=[y,x-t*y,c,b-t*c];}if(x!==1)throw Error('not unit');return (b%p+p)%p;};
const lee=(s)=>s.trim().replace(/\s+/g,'').match(/[+-]?[^+-]+/g).map(u=>{let [t,b='1']=u.split('/'),a=1,ex=Array(6).fill(0),sg=1;if(t[0]==='-')sg=-1;t=t.replace(/^[+-]/,'');for(const f of t.split(/(?<!\*)\*(?!\*)/)){let [n,e='1']=f.split('**');if(names.includes(n))ex[names.indexOf(n)]=+e;else a=a*(Number(n)%P)%P;}if(Number(b)%P===0)throw Error('bad prime');return [ex.reduce((s,e,i)=>s+e*pw[i],0),(sg*a*inverse(Number(b),P)%P+P)%P,ex];});
const F=lee(m[1]),A=lee(m[2]);if(F.length!==236)throw Error(F.length);
const mon=(k)=>{let a=[];const f=(j,r,c)=>{if(j===5){a.push(c+r*pw[j]);return;}for(let i=0;i<=r;i++)f(j+1,r-i,c+i*pw[j]);};f(0,k,0);return a;};

 const rb=mon(6+d).filter(t=>pw.every(w=>Math.floor(t/w)%16<5)),ri=new Map(rb.map((t,i)=>[t,i])); const mem=Array.from({length:k+1},()=>new Map());
 const df=pw.map((w,i)=>{const a=F.filter(([z,x,e])=>x&&e[i]).map(([z,x,e])=>[z-w,x*e[i]%P]);const v=a.find(([z])=>z===5*w)[1],  vInv=inverse(v,P);
 return a.filter(([z])=>z!==5*w).map(([z,c])=>{let b=(P-c*vInv%P)%P;if(b%5)throw Error('F not Fermat mod 5');return [z,b/5];}).filter(z=>z[1]);});
 function reduce(z,k){if(ri.has(z))return [[ri.get(z),1]];if(k===1)return [];if(mem[k].has(z))return mem[k].get(z);const p=5**k,i=pw.findIndex(w=>Math.floor(z/w)%16>=5),b=new Map();
 if(i<0)throw Error('not basis');for(const [u,c] of df[i])for(const [j,e] of reduce(z-5*pw[i]+u,k-1)){b.set(j,((b.get(j)||0)+5*c*e)%p);}
 const out=[...b].filter(x=>x[1]);mem[k].set(z,out);return out;}
 let bank=mon(d).filter(t=>pw.every(w=>Math.floor(t/w)%16<5)).map(t=>{const out=new Int32Array(rb.length);for(const [j,c] of reduce(A[0][0]+t,k))out[j]=c;return out;});
 const n=bank.length, mD=rb.length, ranks=[];
 for(let q=k;q>=1;q--){const p=5**q, kept=[],pivots=[];
 function erase(a){for(const [i,b] of pivots){const c=a[i]%p;if(c===0)continue;for(let j=0;j<mD;j++)a[j]=(a[j]+p*p-c*b[j])%p;}}
 for(const a of bank){erase(a);const j=a.findIndex(c=>c%5);if(j<0){kept.push(a);continue;}const inv=inverse(a[j],p);for(let z=0;z<mD;z++)a[z]=a[z]*inv%p;pivots.push([j,a]);}
 ranks.push(pivots.length);for(const a of kept){erase(a);for(let j=0;j<mD;j++){if(a[j]%5)throw Error('not deep');a[j]/=5;}}bank=kept; if(!bank.length)break;}
 return {k,d,n,mD,ranks,left:bank.length,cache:mem.map(x=>x.size)};
};
const pairs = (raw,P,d)=>{
const m=raw.match(/^F: ([\s\S]*?)^A:\s*(.*)$/m), names=['X0','X1','X2','Y0','Y1','Y2'], pw=names.map((_,i)=>16**i), inv=new Int32Array(P);inv[1]=1;for(let i=2;i<P;i++)inv[i]=P-Math.floor(P/i)*inv[P%i]%P;
const lee=(s)=>s.trim().replace(/\s+/g,'').match(/[+-]?[^+-]+/g).map(u=>{let [t,b='1']=u.split('/'),a=1,ex=Array(6).fill(0),sg=1;if(t[0]==='-')sg=-1;t=t.replace(/^[+-]/,'');for(const f of t.split(/(?<!\*)\*(?!\*)/)){let [n,e='1']=f.split('**');if(names.includes(n))ex[names.indexOf(n)]=+e;else a=a*(Number(n)%P)%P;}if(Number(b)%P===0)throw Error('bad prime');return [ex.reduce((s,e,i)=>s+e*pw[i],0),(sg*a*inv[Number(b)%P]%P+P)%P,ex];});
const F=lee(m[1]),A=lee(m[2]);if(F.length!==236)throw Error(F.length);
const mon=(k)=>{let a=[];const f=(j,r,c)=>{if(j===5){a.push(c+r*pw[j]);return;}for(let i=0;i<=r;i++)f(j+1,r-i,c+i*pw[j]);};f(0,k,0);return a;};
const rows=mon(8), idx=new Map(rows.map((v,i)=>[v,i])), basis=Array(rows.length);let r=0;const push=(seed,shift)=>{const a=new Int32Array(rows.length);for(const [k,x] of seed)a[idx.get(k+shift)]=x;for(let i=0;i<a.length;i++)if(a[i]){const b=basis[i],s=(a[i]%P+P)%P;if(!s)continue;if(!b){const t=inv[s];for(let j=i;j<a.length;j++)if(a[j])a[j]=((a[j]%P+P)%P)*t%P;basis[i]=a;r++;return;}for(let j=i;j<a.length;j++)if(b[j])a[j]-=b[j]*s;}};
for(let i=0;i<6;i++){const df=F.filter(([k,x,e])=>e[i]&&x).map(([k,x,e])=>[k-pw[i],x*e[i]%P]);for(const t of mon(3))push(df,t);}
const J=r,base=basis.slice(), out=[];const diff=(i,j)=>F.filter(([k,x,e])=>e[i]&&e[j]>(i===j?1:0)&&x).map(([k,x,e])=>[k-pw[i]-pw[j],x*e[i]*(e[j]-(i===j?1:0))%P]);
for(let i=0;i<6;i++)for(let j=i;j<6;j++){for(let z=0;z<basis.length;z++)basis[z]=base[z];r=J;for(const [u,v] of i===j?[[i,i]]:[[i,i],[i,j],[j,j]])for(const t of mon(4))push(diff(u,v),t);out.push([i,j,r-J]);}
return {J,out};};
console.log(adic(raw,3,7), adic(raw,3,8), pairs(raw,101,0));
```
