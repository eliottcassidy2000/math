# All even runner-up spacings by a positive, three-axis difference cone

2026-12-23. Extends [the central runner-up theorem](https://github.com/eliottcassidy2000/math/commit/232dd99bef09b41abe31e878a82137160e54a9fb) and [the concurrent finite census and symmetry count](https://github.com/eliottcassidy2000/math/commit/88bd5c86d1e3def8b22202b1d74ded9d9aee3f50). The remaining gap optimum is now proved for every even width r>=6 and every integer radix b>=3, by a finite symbolic coefficient certificate (not a bounded scan in r or b).

## Claim
For the three-defect sector, the unique maximizing unordered gap triple is {1,1,r-5}. At r=4 the only triple is {0,0,1}. Conditional only on the already established central-sector separation, this closes the even global runner-up classification. At r=6 there are four named runner-up residues, at r>=8 there are 2r (the earlier rotation-count proof applies).

## Proof
Keep C=binom(2b-1,b), K=C(b-1)/(b+1), L=2b-1, J=CL-K. Let g_n=v^T A^n u as in the preceding theorem, with g_0=-L-1, g_1=C-K+2L, g_2=C(C-K-L-1)+2K-L(L+1). Its recurrence is g_(n+3)=C g_(n+2)+(C+L)g_(n+1)-J g_n.

Set S=i+j+k=r-3, odd and >=3. Drop the common trace and one-defect terms. The score loss relative to (1,1,S-2) is exactly
```
F(i,j,k)=2g_1 g_S + (g_3-g_1^2)g_(S-2)
         - sum_{a=i,j,k} g_a g_(S+1-a) + g_i g_j g_k .
```
Crucial: in every monomial term, a variable gap appears in only one g-factor. Thus along each axis, with the other two fixed, F satisfies the characteristic recurrence of A^2 when advancing by 2. This avoids any need to compare approximate eigenvalues or optimize all triples. Put
```
E1=C^2+2(C+L)
E2=(C+L)^2+2CJ
E3=J^2
W=2L+3
```
The squared-root characteristic polynomial is z^3-E1 z^2+E2 z-E3. If E denotes that axis's forward shift by 2, the three reports (f, Ef, (E^2-W E)f) advance under the exact nonnegative matrix
```
P = [[0,1,0],
     [0,W,1],
     [E3,W(E1-W)-E2,E1-W]].
```
This follows by substituting the recurrence. For b=3..7 these entries are directly positive where indicated; the attached symbolic certificate handles the infinite family b>=8. The reports commute across axes, so the 27-entry tensor propagates by P in each leg separately. No product of signs is discarded.

Only three base triples are needed: (1,1,1), (1,0,2), (3,0,0), plus permutations. The first covers all-odd gaps; the latter two cover exactly the odd-even-even gaps with S>=3 (if both even gaps vanish, the odd gap is at least 3; otherwise put the positive even gap last). For each base, apply the three report operators independently in each axis. The certificate below gives strictly positive entries except precisely the seven entries in the all-odd base supported in zero or one nonzero report index; those entries vanish because F(1,1,k)=0 identically.

The infinite radix certificate uses b=8+x and h=C/(b+1)=b^3+y, x,y>=0. Indeed h(8)=715>=512, and h(b+1)/h(b)=2(2b+1)/(b+2) > ((b+1)/b)^3 for b>=8. Substitute C=(b+1)h, K=(b-1)h. Expand every base report and the two nontrivial matrix entries as exact bivariate integer polynomials. All coefficients are nonnegative, all nonzero base-report polynomials have positive constant term. This is an exhaustive finite algebraic certificate, independently replayable by the following code. It checks 81 polynomials, not sampled radices. Counts of nonzero polynomials are 20,27,27; total nonzero monomials respectively 6164,7254,7530. The five smaller radices give the same positivity pattern.

Strictness: on the two mixed-parity bases every report is positive, so every forward report-zero coordinate remains positive. On all-odd the zero pattern is exactly the desired equality: if at least two gaps exceed one, the first row of P^n for n>=1 has positive coefficient in index 1 (it starts at 1 and the self-loop W>0 persists). The tensor thus reads a strictly positive base coordinate with at least two nonzero indices. If two gaps equal one, F=0 by identity. This completes the maximization for arbitrary length and radix. The parity r gate is indispensable.

## Replay
The key encoding 100*x_degree+y_degree uses y_degree<100 in this bounded expansion (g_n uses at most degree n+1 in h; largest index needed is 16; each term uses total degree <=20). All coefficients are BigInt. The below script additionally checks all small-radix seeds and the nonnegative matrix. It is executable in ordinary JavaScript.

```js
function calc(b0,pow){
const P=x=>new Map([[0,BigInt(x)]]),X=new Map([[100,1n]]),Y=new Map([[1,1n]]),add=(a,b)=>{let c=new Map(a);for(let [k,v] of b){let z=(c.get(k)||0n)+v;if(z)c.set(k,z);else c.delete(k)}return c},scale=(a,n)=>new Map([...a].map(([k,v])=>[k,v*BigInt(n)]).filter(([k,v])=>v)),sub=(a,b)=>add(a,scale(b,-1)),mul=(a,b)=>{let c=new Map;for(let [i,u] of a)for(let [j,v] of b)c.set(i+j,(c.get(i+j)||0n)+u*v);return new Map([...c].filter(([k,v])=>v))};
let b=add(P(b0),X),h=P(1);for(let i=0;i<pow;i++)h=mul(h,b);h=add(h,Y);
let L=sub(scale(b,2),P(1)),C=mul(add(b,P(1)),h),K=mul(sub(b,P(1)),h),J=sub(mul(C,L),K),W=add(scale(L,2),P(3)),g=[scale(add(L,P(1)),-1),add(sub(C,K),scale(L,2)),sub(add(mul(C,sub(sub(sub(C,K),L),P(1))),scale(K,2)),mul(L,add(L,P(1))))];for(let n=3;n<23;n++)g.push(sub(add(mul(C,g[n-1]),mul(add(C,L),g[n-2])),mul(J,g[n-3])));
const F=(i,j,k)=>{let S=i+j+k;return add(sub(add(scale(mul(g[1],g[S]),2),mul(sub(g[3],mul(g[1],g[1])),g[S-2])),[i,j,k].reduce((s,a)=>add(s,mul(g[a],g[S+1-a])),new Map)),mul(mul(g[i],g[j]),g[k]))};
let coeff=[[P(1)],[P(0),P(1)],[P(0),scale(W,-1),P(1)]],bad=[],stats=[];for(let [i,j,k] of [[1,1,1],[1,0,2],[3,0,0]]){let min=0,nonzero=0;for(let a=0;a<3;a++)for(let bb=0;bb<3;bb++)for(let c=0;c<3;c++){let v=new Map;for(let x=0;x<=a;x++)for(let y=0;y<=bb;y++)for(let z=0;z<=c;z++){let cf=mul(mul(coeff[a][x],coeff[bb][y]),coeff[c][z]);if(cf.size)v=add(v,mul(cf,F(i+2*x,j+2*y,k+2*z)))}let neg=[...v].filter(([k,v])=>v<0n);if(neg.length)bad.push([i,j,k,a,bb,c,neg.length,neg.slice(0,3).map(([k,v])=>[k,String(v)])]);if(v.size){nonzero++;if((v.get(0)||0n)<=0n)bad.push(["constant",i,j,k,a,bb,c])}min+=v.size}stats.push([nonzero,min])}let e1=add(mul(C,C),scale(add(C,L),2)),e2=add(mul(add(C,L),add(C,L)),scale(mul(C,J),2));return {bad,stats,matNeg:[sub(e1,W),sub(mul(W,sub(e1,W)),e2)].map(p=>[...p].filter(([k,v])=>v<0n).map(([k,v])=>[k,String(v)]))}
}
function small(b){
let B=BigInt(b),C=1n;for(let j=1n;j<=B;j++)C=C*(2n*B-j)/j;
let L=2n*B-1n,K=C*(B-1n)/(B+1n),J=C*L-K,W=2n*L+3n;
let E1=C*C+2n*(C+L),E2=(C+L)**2n+2n*C*J;
if(E1<W||W*(E1-W)<E2||J<=0n)throw Error("matrix");
let g=[-L-1n,C-K+2n*L,C*(C-K-L-1n)+2n*K-L*(L+1n)];
for(let n=3;n<23;n++)g.push(C*g[n-1]+(C+L)*g[n-2]-J*g[n-3]);
let F=(i,j,k)=>{let S=i+j+k;return 2n*g[1]*g[S]+(g[3]-g[1]**2n)*g[S-2]-[i,j,k].reduce((s,a)=>s+g[a]*g[S+1-a],0n)+g[i]*g[j]*g[k]};
let co=[[1n],[0n,1n],[0n,-W,1n]],counts=[];
for(let [i,j,k] of [[1,1,1],[1,0,2],[3,0,0]]){
 let nz=0;for(let a=0;a<3;a++)for(let bb=0;bb<3;bb++)for(let c=0;c<3;c++){let v=0n;for(let x=0;x<=a;x++)for(let y=0;y<=bb;y++)for(let z=0;z<=c;z++)v+=co[a][x]*co[bb][y]*co[c][z]*F(i+2*x,j+2*y,k+2*z);let zero=i===1&&j===1&&k===1&&[a,bb,c].filter(x=>x!==0).length<=1;if(zero?v!==0n:v<=0n)throw Error("seed");if(v)nz++;}counts.push(nz);
}return counts;
}
for(let b=3;b<=7;b++){let v=small(b);if(v.join()!= "20,27,27")throw Error("small count");console.log(b,v);}
let r=calc(8,3);
if(r.bad.length||r.matNeg.some(x=>x.length)||r.stats.map(x=>x[0]).join()!="20,27,27")throw Error("polynomial");
console.log(JSON.stringify(r));

```

## Structural interpretation
The original signed cubic transfer becomes an exact positive comparison cone once two steps are taken and the mixed forward differences are retained. This is a tensor-geometric analogue of the prior rank-one off-core flag law: positivity of each marginal alone is not enough, whereas the 27 mixed reports form a closed invariant cone. The three-gaps form is a local template for circumferential marks and adaptive seam certificates. It does not prove any assertion about the actual decimal digits of pi or the prime-difference array; that requires an embedding preserving the relevant reports.