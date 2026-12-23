# Third distinct global fiber, every even width >=6 and radix >=3

2026-12-23. Builds on the [all-radix central separation and strict defect removal](https://github.com/eliottcassidy2000/math/commit/232dd99bef09b41abe31e878a82137160e54a9fb) and our [positive three-axis cone](https://github.com/eliottcassidy2000/math/commit/a0c74b2bf1e0d3d1d1bf5b4a1c8744575aa88096). No additional spectral estimates are needed.

**Theorem (using those established central-sector results).** The third distinct largest fiber value at every even r>=6 and integer b>=3 occurs precisely on central words with three defects, whose unordered gaps are (0,1,2) at r=6, (1,2,2) at r=8, and (1,3,r-7) at r>=10. Number of named residues: 4r for r=6 and r>=12, 2r for r=8,10. This is a statement about finite repunit convolution, not digits of pi.

## Exact three-defect comparison
Notation C,K,L,J,g,E1,E2,E3,W,P as in previous proof. Put S=r-3. For r>=10 compare the candidate (1,3,S-4) with a competitor other than the two-one optimizer. The score difference is
```
H(i,j,k)=g_1*g_S+g_3*g_(S-2)+(g_5-g_1*g_3)*g_(S-4)
         -sum_{a=i,j,k}g_a*g_(S+1-a)+g_i*g_j*g_k.
```
It satisfies the identical squared cubic recurrence on each gap axis; thus the same 27-coordinate cone works without modification. Base triples for all-odd competitors are (3,3,3) and (1,3,3), up to permutation. The latter excludes the already optimal case of two ones. Mixed competitors have odd coordinate at least one and two even coordinates; S>=7. Up to permutation of even positions the minimal base triples are (7,0,0),(5,0,2),(3,0,4),(3,2,2),(1,0,6),(1,2,4). They cover every such competitor by adding nonnegative even numbers.

The symbolic certificate checks these eight seeds. For b>=8 substitute b=8+x, C=(b+1)(b³+y), K=(b-1)(b³+y), x,y>=0, exactly as before. All polynomials have nonnegative coefficients and all nonzero ones positive constant. Counts of nonzero seed reports are (27,22,27,27,27,27,27,27); monomial counts (17172,11441,14148,13752,13752,13203,13272,12456). The only zeros occur at the (1,3,3) seed, when first report index is zero and at least one of the other two indices is zero. These vanish identically by H(1,3,k)=0. As in prior tensor proof the first row of P^n has positive index-one coefficient for every n>=1; at n=0 it reads only index zero. Thus positivity propagates strictly except exactly the named candidate equality. Exact b=3..7 checks give same signs. At widths six and eight there are only three and five unordered triples respectively; the four needed differences have nonnegative polynomial coefficients at b>=8 (55,112,112,112 terms) and strictly positive values b=3..7. This establishes the second distinct score *within* the three-defect sector for every even width.

## Separate all other sectors
For b>=4 the previously proved quantitative noncentral separation makes every three-defect word strictly larger than every noncentral word (every three-defect set includes one defect which alone gives a maximal word). For b=3 we need a fresh check. Let M_r be the one-defect optimum. The new candidate N_r is tested by f_r=49N_r-48M_r. At r=6,8 direct integers are 336925, 76777375. For r>=10 use the formula above for (1,3,r-7) at all integer r, even or odd as a formal sequence. The initial f_10,f_11,f_12 are 9855538000,107624623000,1184885785000. They obey f_(r+3)=10f_(r+2)+15f_(r+1)-45f_r, because every nonconstant term uses exactly one g-index advancing with r or tr(A^r). Starting ratios exceed 3; the recurrence then preserves ratio >=3. Hence f_r>0 all r>=10 and the b=3 local noncentral bank's factor 49/48 applies.

Every central word with at least five defects can first remove pairs down to five, strictly increasing its score. A five-defect set has ten three-defect subsets; at least one is NOT a runner-up optimizer. Indeed all optimizing triples have odd gaps, equivalently all defect positions on the same parity shore, and for r>=6 they are consecutive triples in the half-width cycle. If the five positions use both shores, a mixed subset suffices. Otherwise a fixed position lies in at most three consecutive triples in that cycle, but in six distinct triples within the five-set. Thus there is a nonoptimal three-defect subset. Removing the other two strictly increases the score and the resulting value is <=N_r. This proves all five-or-more-defect words lie strictly below N_r. The only remaining central sectors are the maximal one-defect words and the three-defect runner-up already classified. Hence N_r is the third distinct global value.

Counting: if all three gaps are distinct there are two cyclic orders, each with r rotations (a three-defect set cannot have a nontrivial rotational stabilizer unless all gaps coincide). Each defect set determines two complementary central words. If exactly two gaps equal, there is one cyclic order. This yields the stated 4r or 2r.

## Exact replay
The sparse polynomial and integer certificate uses the same 100*degree_x+degree_y encoding with y-degree <100 throughout. Executable JavaScript. 
```js
function calc(b0,pow){
const P=x=>new Map([[0,BigInt(x)]]),X=new Map([[100,1n]]),Y=new Map([[1,1n]]),add=(a,b)=>{let c=new Map(a);for(let [k,v] of b){let z=(c.get(k)||0n)+v;if(z)c.set(k,z);else c.delete(k)}return c},scale=(a,n)=>new Map([...a].map(([k,v])=>[k,v*BigInt(n)]).filter(([k,v])=>v)),sub=(a,b)=>add(a,scale(b,-1)),mul=(a,b)=>{let c=new Map;for(let [i,u] of a)for(let [j,v] of b)c.set(i+j,(c.get(i+j)||0n)+u*v);return new Map([...c].filter(([k,v])=>v))};
let b=add(P(b0),X),h=P(1);for(let i=0;i<pow;i++)h=mul(h,b);h=add(h,Y);
let L=sub(scale(b,2),P(1)),C=mul(add(b,P(1)),h),K=mul(sub(b,P(1)),h),J=sub(mul(C,L),K),W=add(scale(L,2),P(3)),g=[scale(add(L,P(1)),-1),add(sub(C,K),scale(L,2)),sub(add(mul(C,sub(sub(sub(C,K),L),P(1))),scale(K,2)),mul(L,add(L,P(1))))];for(let n=3;n<40;n++)g.push(sub(add(mul(C,g[n-1]),mul(add(C,L),g[n-2])),mul(J,g[n-3])));
const F=(i,j,k)=>{let S=i+j+k;return add(sub(add(add(mul(g[1],g[S]),mul(g[3],g[S-2])),mul(sub(g[5],mul(g[1],g[3])),g[S-4])),[i,j,k].reduce((s,a)=>add(s,mul(g[a],g[S+1-a])),new Map)),mul(mul(g[i],g[j]),g[k]))};
let coeff=[[P(1)],[P(0),P(1)],[P(0),scale(W,-1),P(1)]],bad=[],stats=[];for(let [i,j,k] of [[3,3,3],[1,3,3],[7,0,0],[5,0,2],[3,0,4],[3,2,2],[1,0,6],[1,2,4]]){let min=0,nonzero=0;for(let a=0;a<3;a++)for(let bb=0;bb<3;bb++)for(let c=0;c<3;c++){let v=new Map;for(let x=0;x<=a;x++)for(let y=0;y<=bb;y++)for(let z=0;z<=c;z++){let cf=mul(mul(coeff[a][x],coeff[bb][y]),coeff[c][z]);if(cf.size)v=add(v,mul(cf,F(i+2*x,j+2*y,k+2*z)))}let neg=[...v].filter(([k,v])=>v<0n);if(neg.length)bad.push([i,j,k,a,bb,c,neg.length,neg.slice(0,3).map(([k,v])=>[k,String(v)])]);if(v.size){nonzero++;if((v.get(0)||0n)<=0n)bad.push(["constant",i,j,k,a,bb,c])}min+=v.size}stats.push([nonzero,min])}let e1=add(mul(C,C),scale(add(C,L),2)),e2=add(mul(add(C,L),add(C,L)),scale(mul(C,J),2));return {bad,stats,matNeg:[sub(e1,W),sub(mul(W,sub(e1,W)),e2)].map(p=>[...p].filter(([k,v])=>v<0n).map(([k,v])=>[k,String(v)]))}
}
function small(b){
let B=BigInt(b),C=1n;for(let j=1n;j<=B;j++)C=C*(2n*B-j)/j;
let L=2n*B-1n,K=C*(B-1n)/(B+1n),J=C*L-K,W=2n*L+3n;
let E1=C*C+2n*(C+L),E2=(C+L)**2n+2n*C*J;
if(E1<W||W*(E1-W)<E2||J<=0n)throw Error("matrix");
let g=[-L-1n,C-K+2n*L,C*(C-K-L-1n)+2n*K-L*(L+1n)];
for(let n=3;n<40;n++)g.push(C*g[n-1]+(C+L)*g[n-2]-J*g[n-3]);
let F=(i,j,k)=>{let S=i+j+k;return g[1]*g[S]+g[3]*g[S-2]+(g[5]-g[1]*g[3])*g[S-4]-[i,j,k].reduce((s,a)=>s+g[a]*g[S+1-a],0n)+g[i]*g[j]*g[k]};
let co=[[1n],[0n,1n],[0n,-W,1n]],counts=[];
for(let [i,j,k] of [[3,3,3],[1,3,3],[7,0,0],[5,0,2],[3,0,4],[3,2,2],[1,0,6],[1,2,4]]){
 let nz=0;for(let a=0;a<3;a++)for(let bb=0;bb<3;bb++)for(let c=0;c<3;c++){let v=0n;for(let x=0;x<=a;x++)for(let y=0;y<=bb;y++)for(let z=0;z<=c;z++)v+=co[a][x]*co[bb][y]*co[c][z]*F(i+2*x,j+2*y,k+2*z);let zero=i===1&&j===3&&k===3&&a===0&&(bb===0||c===0);if(zero?v!==0n:v<=0n)throw Error("seed");if(v)nz++;}counts.push(nz);
}return counts;
}
function shortPoly(b0,pow){
const P=x=>new Map([[0,BigInt(x)]]),X=new Map([[100,1n]]),Y=new Map([[1,1n]]),add=(a,b)=>{let c=new Map(a);for(let [k,v] of b){let z=(c.get(k)||0n)+v;if(z)c.set(k,z);else c.delete(k)}return c},scale=(a,n)=>new Map([...a].map(([k,v])=>[k,v*BigInt(n)]).filter(([k,v])=>v)),sub=(a,b)=>add(a,scale(b,-1)),mul=(a,b)=>{let c=new Map;for(let [i,u] of a)for(let [j,v] of b)c.set(i+j,(c.get(i+j)||0n)+u*v);return new Map([...c].filter(([k,v])=>v))};
let b=add(P(b0),X),h=P(1);for(let i=0;i<pow;i++)h=mul(h,b);h=add(h,Y);
let L=sub(scale(b,2),P(1)),C=mul(add(b,P(1)),h),K=mul(sub(b,P(1)),h),J=sub(mul(C,L),K),W=add(scale(L,2),P(3)),g=[scale(add(L,P(1)),-1),add(sub(C,K),scale(L,2)),sub(add(mul(C,sub(sub(sub(C,K),L),P(1))),scale(K,2)),mul(L,add(L,P(1))))];for(let n=3;n<40;n++)g.push(sub(add(mul(C,g[n-1]),mul(add(C,L),g[n-2])),mul(J,g[n-3])));

const score=(i,j,k)=>{let S=i+j+k;return sub([i,j,k].reduce((s,a)=>add(s,mul(g[a],g[S+1-a])),new Map),mul(mul(g[i],g[j]),g[k]))};
let out=[];for(let [cand,others] of [[[0,1,2],[[0,0,3]]],[[1,2,2],[[0,0,5],[0,1,4],[0,2,3]]]])for(let o of others){let a=sub(score(...cand),score(...o));out.push([cand,o,a.size,[...a].filter(([k,v])=>v<0n).length,String(a.get(0))]);}return out;}
const expected=[27,22,27,27,27,27,27,27].join();
for(let b=3;b<=7;b++)if(small(b).join()!=expected)throw Error("small");
let z=calc(8,3);
if(z.bad.length||z.matNeg.some(x=>x.length)||z.stats.map(x=>x[0]).join()!=expected)throw Error("polynomial");
for(let a of shortPoly(8,3))if(a[3]||BigInt(a[4])<=0n)throw Error("short polynomial");
for(let b=3;b<=7;b++){
 let B=BigInt(b),C=1n;for(let j=1n;j<=B;j++)C=C*(2n*B-j)/j;let L=2n*B-1n,K=C*(B-1n)/(B+1n),J=C*L-K,g=[-L-1n,C-K+2n*L,C*(C-K-L-1n)+2n*K-L*(L+1n)];for(let n=3;n<20;n++)g.push(C*g[n-1]+(C+L)*g[n-2]-J*g[n-3]);let score=(i,j,k)=>{let S=i+j+k;return g[i]*g[S+1-i]+g[j]*g[S+1-j]+g[k]*g[S+1-k]-g[i]*g[j]*g[k]};
 for(let [can,others] of [[[0,1,2],[[0,0,3]]],[[1,2,2],[[0,0,5],[0,1,4],[0,2,3]]]])for(let o of others)if(score(...can)<=score(...o))throw Error("short exact");
}
console.log(JSON.stringify(z.stats),JSON.stringify(shortPoly(8,3)));

```

## Next
The tensor chart is useful because it survives moving a candidate from the first gap stratum to the next without changing the recurrence. It is not an asymptotic approximation. A remaining problem is to determine at which deeper score rank five-defect words first enter the global ordering, and what corresponding exact cone can encode that transition.
