# Higher ramified DRT shifts: orthogonal pairing and a universal Smith transfer

**Proved for every doubly regular tournament and every odd ramified prime.** The result extends [the squarefree ramified boundary](https://github.com/eliottcassidy2000/each-problem/commit/80618ba3d5f1619cdd0d431c5a4b48d51d50cdf9) and [the unramified shift](https://github.com/eliottcassidy2000/each-problem/commit/52e29e0eb732e6821cd7f9a056fd05fc1431844f). The entire local shift is determined by the *actual unshifted skew Smith profile*, not by its real eigenvalues. The named skew pairing forces parity, and gives a uniform formula even at a split terminal depth.

Let n=4k−1, m=(n−1)/2, A the adjacency of a DRT and B=2A+I−J. Then B is integral skew, B1=0, B²=J−nI. Fix odd p|n, e=v_p(n)>0. Put h=2c+1, H=v_p(h), t=v_p(h²+n), d=v_p(h−n), allowing d=∞ if c=m. Work over Z_p; 2(cI−A)=hI−B−J, so 2 is a unit. Exponent ∞ denotes exactly one free factor, not a large finite elementary divisor.

## 1. Exact formula from the unshifted skew profile

The p-local Smith exponents of B include two named units and exactly one zero diagonal entry. Remove these (two exponent 0 and one exponent ∞). Let m_a be the remaining multiplicity of exponent a. Then
```
0≤a≤e;   m_a=m_(e−a);   every m_a is even.
```
There are n−3 remaining entries. For a<e/2 put r_a=m_a, and if e is even put r_(e/2)=m_(e/2)/2. The complete p-Smith exponents of cI−A are
```
0, 0, d+t,
and for each 0≤a≤e/2,  r_a copies of both
                min(H,a),    t−min(H,a).
```
This is a literal transfer through arbitrary ramification. At exponents below e/2 the multiplicity r_a is even (a consequence of a rank-four orthogonal lattice block); at middle depth r_a need not be even. For p∤h one has t=d=0 and the entire shift is a unit. For e=1 and p|h this specializes to m−1 copies of p, one p^(d+1), and the other units. For c=m, H=e and t=e, d=∞; the p-Smith exponents of the directed Laplacian mI−A agree **exactly** with those of B, including its free factor. For H>e/2, t=e and the bulk exponents remain unchanged; the named boundary alone becomes p^(d+e). At equality H=e/2 cancellation in h²+n changes the upper partner exponents, with no further hidden local register.

## 2. The named boundary is a nondegenerate orthogonal rank-three summand

Use the standard dot product on Z_p^n. Since the all-ones row is primitive, choose z of coordinate sum 1 and set u=Bz, v=Bu=1−nz. Then Bv=−nu, 1=nz+v. Put q=<u,u>=n<z,z>−1, a p-unit. The Gram matrix on (z,u,v) is
```
[ <z,z>   0   −q ]
[    0    q    0 ]
[   −q    0   nq ]
```
Its determinant is q², a unit; this follows from n<z,z>−q=1. The span is a free nondegenerate direct summand and splits *orthogonally*. It is B-stable and contains 1; by skew-adjointness its complement Λ is B-stable, unimodular for the dot product, zero-sum, and B²=−nI on Λ.

On (z,u,v), the matrix of hI−B−J has columns (h−n,−1,−1), (0,h,−1), (0,n,h). Its determinant is (h−n)(h²+n). If p|h, one unit entry and the 2×2 minor 1+h force the first two Smith factors to be units. If h is a unit, the determinant itself is a unit. For h=n the first two units remain and the third diagonal is 0. The unshifted B on the same span has rank two and a unit 2×2 minor, so contributes 0,0,∞ exponents. This identifies the constant-line extension with a single physical rank-three block, no scalar spectral assumption.

## 3. Orthogonal rank-four splitting below the middle depth

On a nonempty remaining unimodular B-stable summand of Λ let a be the minimal valuation of entries of B in an integral basis. Equivalently B=p^a C where C is integral and primitive (not all entries divisible by p). Since C²=−n/p^(2a), 2a≤e. Suppose 2a<e so the reduction of C is nonzero square-zero and skew-adjoint.

Choose x with y=Cx primitive; by unimodularity choose z with <y,z> a unit. Put w=Cz. The vectors x,z,y,w are linearly independent modulo p and have a unit Gram determinant: in that order the bottom-right Gram block vanishes mod p (because C²≡0), and the top-right block is
```
[ 0  −<y,z> ]
[ <y,z>  0 ]
```
which is invertible. Thus this rank-four module is nondegenerate, B-stable by the quadratic relation, and splits orthogonally. In basis (x,y,z,w) the actual C matrix is the direct sum of two identical 2×2 companion matrices [[0,−n/p^(2a)],[1,0]]. The orthogonal complement is again unimodular, invariant, and has common p-valuation at least a.

The B exponents of this block are a,a,e−a,e−a. Each shifted 2×2 matrix has smallest valuation min(H,a) (one off-diagonal entry is exactly −p^a) and determinant h²+n; its second valuation is t−min(H,a). Hence the shifted rank-four block contributes two copies of each. Iteration proves both the exact transfer and the even multiplicity of every lower valuation, with its symmetric upper partner. This proof uses the named local bilinear pairing rather than arbitrary cyclic module splitting.

## 4. Terminal depth: both split and nonsplit yield the same paired rule

The remaining case is e even and a=e/2. Then C is invertible skew-adjoint, C²=−n_0 I with n_0=n/p^e a unit. The remaining dimension is even because the invertible skew form <x,Cy> is alternating.

If H≠a, factoring out p^min(H,a) leaves a unit matrix, and t=2min(H,a). If H=a and −n_0 is not a square in F_p, h/p^a−C remains a unit (its quadratic polynomial has no root there), t=2a. If H=a and −n_0 is a square, lift a root ρ to Z_p by Hensel. The projectors (I±C/ρ)/2 split two integral eigenspaces. Each is totally isotropic by skew-adjointness and they pair perfectly, so ranks are equal. The shift on them has scalars p^a(h/p^a∓ρ); at most one parenthesis is divisible by p, and their product has valuation t−2a. Thus half the exponents are a and half t−a, including the no-cancellation case. **All three cases are exactly the uniform pair formula, so no unknown terminal split register remains once the original profile and h,n are read.**

## 5. Bordered skew conference read and prime-power Paley comparison

The skew conference matrix S=[[0,1^T],[-1,B]] satisfies S²=−nI. The enlarged named span (e_0,z,u,v) is orthogonal and unit Gram. On it S has rank two mod p, and S²=−nI forces its four exponents to be 0,0,e,e (since exponents of S^{-1} reflect and negate those of S). On the unchanged complement S=B. Thus one can read the same bulk m_a by removing two exponent-0 and two exponent-e entries from the actual skew-conference Smith profile. This is a second equivalent integral observer.

The archive's [prime-power Paley pencil](https://github.com/eliottcassidy2000/math/blob/32bcc21b52cd6e93f1fb13bdd282053fa372de0b/05-knowledge/results/overnight_rank_return_20261029/PRIME_POWER.md), with its classical Jacobi-sum carry input, supplies for Paley q=p^e≡3 mod4 the nonexceptional profile
```
Σ m_a z^a = tr([[ (p+1)/2, (p−1)z/2 ],
                [ (p−1)/2, (p+1)z/2 ]]^e)−2−2z^e.
```
Our arbitrary-DRT rule agrees with that Paley directed character calculation but does not assume a finite-field basis for a general DRT. Compare also [the shifted Paley trace-defect spectrum](https://github.com/eliottcassidy2000/math/blob/32bcc21b52cd6e93f1fb13bdd282053fa372de0b/research/paley-shifted-trace-defect-p-primary-smith-carry-spectrum.md) and [the rooted line quotient](https://github.com/eliottcassidy2000/math/blob/32bcc21b52cd6e93f1fb13bdd282053fa372de0b/05-knowledge/results/nemenyi_paley_root_line_quotient_mod3_rank_and_smith_20261212.md). The conceptual gain is general orthogonal pairing for any DRT, not a claim of priority for the Paley case.

## 6. Exact local replay

Direct modular Smith elimination mod p^14 verifies 28 nonsingular shifts of six actual DRT cores (orders 3,7,27,31,63,243); the cores are recursive skew-conference doubling or literal Paley fields, no spectral reconstruction. Paley243 at p=3 has B exponents 0:32,1:40,2:50,3:50,4:40,5:30,∞:1. For h=9 the shifted exponents are 0:32,1:40,2:100,3:40,4:30,6:1. The even-depth order63 (p=3,e=2) has B profile 0:32,2:30,∞:1 and shift h=9 gives 0:32,2:30,5:1. Twenty additional terminal tests use explicit local Hensel-lifted rank-two models (not asserted to be DRTs): nonsplit n=63 and split n=99. At n=99,h=15 the actual terminal factors are 3,27 (valuations 1,3), while n=63,h=15 gives 3,3. This tests the cancellation branch independently.

```javascript
function vp(x,p,K=60){x=BigInt(x);p=BigInt(p);if(!x)return K;let v=0;while(x%p===0n&&v<K){v++;x/=p}return v}
function mod(x,m){x%=m;return x<0n?x+m:x}
function inv(a,m){let b=m,x=1n,y=0n;while(b){let q=a/b;[a,b]=[b,a%b];[x,y]=[y,x-q*y]}if(a!==1n)throw Error('not unit');return mod(x,m)}
function hist(A){let out={};for(let x of A)out[x]=(out[x]||0)+1;return out}
function snf(A,p,K=14){p=BigInt(p);const q=p**BigInt(K),n=A.length;A=A.map(r=>r.map(x=>mod(BigInt(x),q)));let vals=[];for(let k=0;k<n;k++){let a=K,ii=k,jj=k;scan:for(let i=k;i<n;i++)for(let j=k;j<n;j++){let v=vp(A[i][j],p,K);if(v<a){a=v;ii=i;jj=j;if(a===0)break scan}}if(a===K){while(vals.length<n)vals.push(K);break}vals.push(a);[A[k],A[ii]]=[A[ii],A[k]];for(let i=k;i<n;i++)[A[i][k],A[i][jj]]=[A[i][jj],A[i][k]];let d=p**BigInt(a),u=inv(A[k][k]/d,q/d);for(let i=k+1;i<n;i++){if(!A[i][k])continue;let f=mod(A[i][k]/d*u,q/d);for(let j=k+1;j<n;j++)A[i][j]=mod(A[i][j]-f*A[k][j],q);A[i][k]=0n;}}return vals}
function doubling(r){let S=[[0,1],[-1,0]];for(let k=1;k<r;k++){let n=S.length;S=Array.from({length:2*n},(_,i)=>Array.from({length:2*n},(_,j)=>i<n?(j<n?S[i][j]:S[i][j-n]+(i===j-n?1:0)):(j<n?S[i-n][j]-(i-n===j?1:0):-S[i-n][j-n])))}let s=S[0];return S.slice(1).map((row,i)=>row.slice(1).map((z,j)=>z*s[i+1]*s[j+1]));}
function paley(p,e,red){let n=p**e, digits=x=>Array.from({length:e},()=>{let z=x%p;x=Math.floor(x/p);return z}), enc=v=>v.reduceRight((a,b)=>a*p+(b%p+p)%p,0);let D=Array.from({length:n},(_,i)=>digits(i));let mul=(x,y)=>{let z=Array(2*e-1).fill(0);for(let i=0;i<e;i++)for(let j=0;j<e;j++)z[i+j]+=D[x][i]*D[y][j];for(let i=2*e-2;i>=e;i--)for(let j=0;j<e;j++)z[i-e+j]+=z[i]*red[j];return enc(z.slice(0,e))};let sq=new Set;for(let i=1;i<n;i++)sq.add(mul(i,i));if(sq.size!==(n-1)/2||sq.has(0))throw Error('invalid field');return D.map((x,i)=>D.map((y,j)=>i===j?0:sq.has(enc(y.map((v,k)=>v-x[k])))?1:-1))}
function derive(B,p,h,K=14,raw=null){let n=B.length,e=vp(n,p),H=vp(h,p),t=vp(BigInt(h)*BigInt(h)+BigInt(n),p),d=vp(h-n,p);let vs=raw??snf(B,p,K),q=hist(vs);if(q[K]!==1||q[0]<2)throw Error('boundary');q[0]-=2;delete q[K];let pred=[0,0,d+t];for(let a=0;2*a<=e;a++){let m=q[a]||0;if(2*a<e){if(m%2||m!==(q[e-a]||0))throw Error('pair');}else{if(m%2)throw Error('center');m/=2}let z=Math.min(H,a);for(let k=0;k<m;k++)pred.push(z,t-z)}if(pred.length!==n)throw Error('size');let S=B.map((r,i)=>r.map((z,j)=>(i===j?h:0)-z-1));let got=snf(S,p,K);if(pred.sort((a,b)=>a-b).join()!=got.join())throw Error('shift '+n+' '+h+' '+pred.join()+' '+got.join());return {n,p,e,h,raw:hist(vs),got:hist(got)}}
function replay(){let out=[];for(let [B,p,hs] of [[doubling(2),3,[1,3,9,15]], [doubling(3),7,[3,7,21,105]], [paley(3,3,[1,1,0]),3,[1,3,9,15,21,81,135]], [doubling(6),3,[1,3,9,27,33,81,189]], [doubling(5),31,[3,31,93,155]]]){let n=B.length;let raw=snf(B,p);for(let h of hs){if(h===n)continue;out.push(derive(B,p,h,14,raw));}}return out}
function rootMod(u,p,K){u=BigInt(u);p=BigInt(p);let r=0n;while(r*r%p!==mod(u,p)){r++;if(r===p)throw Error('no root')}let modulus=p;for(let j=1;j<K;j++){let k=0n;while(mod((r+k*modulus)**2n-u,modulus*p)!==0n){k++;if(k===p)throw Error('lift')}r+=k*modulus;modulus*=p;}return r}
function terminalTests(){let result=[];for(let [n,split] of [[63,false],[99,true]]){let r=rootMod(split?-n/9:n/9,3,14),C=split?[[3n*r,0n],[0n,-3n*r]]:[[0n,3n*r],[-3n*r,0n]];for(let h of [1,3,9,15,21,27,33,45,81,135]){let t=vp(BigInt(h)*BigInt(h)+BigInt(n),3),z=Math.min(vp(h,3),1),actual=snf(C.map((row,i)=>row.map((x,j)=>(i===j?BigInt(h):0n)-x)),3);if(actual.join()!=[z,t-z].join())throw Error('terminal');result.push({n,split,h,t,actual})}}return result}
console.log(replay());
{ const B=paley(3,5,[2,1,0,0,0]),raw=snf(B,3,14);
  console.log([3,9,27,81,729].map(h=>derive(B,3,h,14,raw))); }
console.log(terminalTests());
```

The pair data are actual valuations of the unshifted skew lattice; scalar eigenvalues alone do not determine the m_a. No assertion about classifying all DRTs or their existence at any new order follows.