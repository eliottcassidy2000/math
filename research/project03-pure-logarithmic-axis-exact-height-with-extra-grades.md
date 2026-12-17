# Extra logarithmic grades can cut the exact height of a single marked axis

In the finite logarithmic jet model, write U=log(1+T) modulo T^(N+1) and measure the height of an integer U-polynomial by its largest absolute named U coefficient. The [two-grade calculation](https://github.com/eliottcassidy2000/math/blob/c441e743fac95b89b926b87415efb4de5a84de89/research/project03-exact-height-two-grade-integral-witnesses.md) fixes its two addresses. I kept the **same single nonzero axis at p**, but allowed a third grade or every grade. At p=7, N=18, j=4 the exact heights are **2,594,592,000 → 64,864,800 → 16,216,200**. The full lift is 160 times smaller than the best two-grade one. This is about finite integer representatives of a specified local class, not an absolute-shtuka construction or an unbounded-degree height estimate.

## Exact height table

All coefficients must be integral in the T basis. At p the j-axis must be nonzero and every other mixed axis zero; its nonzero phase is free. At other primes the resulting T jet must be integral, with no additional axis prescription. The third-grade search allows **any** third address, not only above j, including a different leading axis if it has zero mixed mark. A zero constant can be assumed without loss.

| p | N | Named axis j | Two named grades | At most one extra grade | Any grades |
|--:|--:|--:|--:|--:|--:|
| 3 | 6 | 2 | 60 | 30 | 30 |
| 5 | 12 | 2 | 55,440 | 23,688 | 6,930 |
| 5 | 12 | 3 | 30,240 | 5,040 | 4,620 |
| 5 | 12 | 4 | 15,120 | 5,040 | 4,620 |
| 7 | 18 | 2 | 183,783,600 | 183,783,600 | 11,351,340 |
| 7 | 18 | 3 | 432,432,000 | 43,243,200 | 7,567,560 |
| 7 | 18 | 4 | 2,594,592,000 | 64,864,800 | 16,216,200 |
| 7 | 18 | 5 | 389,188,800 | 25,945,920 | 8,648,640 |
| 7 | 18 | 6 | 129,729,600 | 8,648,640 | 8,648,640 |
| 11 | 30 | 2 | 29028944415744000 | 2,543,365,802,577,600 | not evaluated |

At p=3, N=6, the extra grade is below the marked pair: 30U+30U²−U⁴ attains 30. At p=5, N=12, j=2, a third grade can be another leading axis, provided its coefficient is divisible by p²: 13,860U²+23,688U⁶−18,900U⁴ attains 23,688 without turning on the j=4 component. At p=5, N=12, j=3, a shortest full witness is −4,620U+2,520U³+1,512U⁵−96U⁷+U⁹, and the third-grade minimum is 5,040. So the extra freedom really can pay twice: one extra grade is not equivalent to arbitrary support.

## Fixed label and exact lattice

For the range N≤3(p−1), the [marked overlap theorem](https://github.com/eliottcassidy2000/math/blob/2250edba73bb4ce21f5f534c4892a350470f8d7d/research/project03-marked-mixed-grade-overlap-crt-witnesses.md) identifies the mixed axis at i with coefficient of Uⁱ divided by p and reduced mod p, for i=2,…,N−2(p−1). The Artin–Hasse change sends U to the marked logarithm, so the label i is not permuted. For an integral jet those marked coefficients are divisible by p; requiring divisibility by p² at every other leading grade gives zero on those axes. Requiring exact p-valuation one at j gives a nonzero target. No phase is chosen through a p-unit division of the physical vector.

For a list of grades J, begin with an integer coordinate lattice and scale the other leading coordinates by p². At each n≤N impose
```
Σ_(i in J) i! s(n,i) x_i ≡ 0 mod n!,
```
where s(n,i) are signed Stirling numbers of the first kind. Use a unimodular Bézout step to reduce the row evaluated on the lattice basis to (g,0,…,0). Multiply its first basis column by n!/gcd(n!,g); this is exactly the congruence kernel. Return to lower-triangular Hermite form by integral column operations. This represents the whole intersection, not a sufficient product multiplier.

Now put j first. The first physical coefficient is a positive multiple of the first pivot, by global sign symmetry; discard multiples not having exact p-valuation one. In dimension three, enumerate the second coefficient in [−H,H] and minimize the third by choosing its nearest centered residue. The initial two-grade solution is an upper bound for every search; all third positions are tested. In any dimension a recursively chosen column coefficient shifts no earlier row. An exact box test enumerates shifted arithmetic progressions in order until every remaining pivot is ≤2H+1. Thereafter each row is automatically satisfiable by a centered residue, so it suffices to finish greedily. The monotone box test checks feasibility at the displayed optimum and infeasibility just below it. This does **not** claim a polynomial-time height solver for arbitrary N.

The replay also verifies every reported witness by *direct* polynomial substitution, using powers of an integer-scaled logarithm instead of Stirling numbers. It separately checks that all other mixed marks remain zero.

### Archive transfers

- [Nested determinant residue staircase](https://github.com/eliottcassidy2000/math/blob/5defa16948840b780503ca506d09ccbaadfae826/research/determinant_divisibility_chain_height_ferrers_20261215.md): use bounded boxes and projected residues to price small lifts instead of equating compatibility with height. The current lattice need not come from a divisibility-chain tree.
- [Named Collatz returns](https://github.com/eliottcassidy2000/math/blob/9ad197cc6b44846eb0697dc25f8785c7268ac17c/research/collatz-named-return-product-height-and-compatibility.md): enforce all named local congruences on the same integer representative. Here extra coordinates can change the optimal representative; the scalar product-height law does not transfer.
- [June runner Gram audit](https://github.com/eliottcassidy2000/math/blob/7f83a45fe9f53f3ceeb9b695bc7286b622a94c93/05-knowledge/results/lrc14_route_G_gram_pd.out): fixed proxy minima can miss the actual marked optimum. Here the determinant of the overlap or an optimal first coefficient alone does not certify the infinity norm.
- The [marked lattice atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) supplied the rule to keep the original coefficient frame while using a different computational basis.

### Replay

```js

const abs=x=>x<0n?-x:x,mod=(a,m)=>(a%m+m)%m;
function eg(a,b){if(!b)return [abs(a),a<0n?-1n:1n,0n];const [g,u,v]=eg(b,a%b);return [g,v,u-(a/b)*v];}
const comb=(a,b,x,y)=>a.map((v,i)=>v*x+b[i]*y);
const dot=(a,b)=>a.reduce((s,c,i)=>s+c*b[i],0n);
function pivot(C,k,val){
 for(let j=k+1;j<C.length;j++){
   let u=val(C[k]),v=val(C[j]);if(!v)continue;
   const [g,a,b]=eg(u,v),x=C[k],y=C[j];
   C[k]=comb(x,y,a,b);C[j]=comb(x,y,v/g,-u/g);
 }
 if(val(C[k])<0n)C[k]=C[k].map(x=>-x);
}
function hnf(C){
 const n=C.length;
 for(let k=0;k<n;k++){
  pivot(C,k,v=>v[k]);
  const d=C[k][k];if(d<=0n)throw Error("snf");
  for(let j=0;j<k;j++){let t=(C[j][k]-mod(C[j][k],d))/d;C[j]=comb(C[j],C[k],1n,-t);}
 }
}
function lattice(N,J,p=0){
 const n=J.length,B=BigInt,F=[1n], S=Array.from({length:N+1},()=>Array(N+1).fill(0n));
 S[0][0]=1n;for(let i=1;i<=N;i++){F.push(F.at(-1)*B(i));for(let j=1;j<=i;j++)S[i][j]=S[i-1][j-1]-B(i-1)*S[i-1][j];}
 const C=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?(p&&i>0&&J[i]>=2&&J[i]<=N-2*(p-1)?BigInt(p*p):1n):0n));
 for(let i=1;i<=N;i++){
  const R=J.map(j=>F[j]*S[i][j]),v=x=>dot(R,x);
  pivot(C,0,v);const c=v(C[0]);
  if(c){const a=F[i]/eg(c,F[i])[0];C[0]=C[0].map(x=>x*a);}
  hnf(C);
 }
 return C;
}
const ceil=(x,d)=> (x-mod(x,d))/d+BigInt(mod(x,d)!==0n);
const fl=(x,d)=>(x-mod(x,d))/d;
function shortest(p,N,J,cap,phase=0){
 const [a,b,c]=lattice(N,J,p),P=BigInt(p);
 let best=BigInt(cap),wit=null,trials=0;
 for(let x=1n;x*a[0]<=best;x++){
  if(a[0]*x%(P*P)===0n||a[0]*x%P!==0n||phase&&mod(a[0]*x/P,P)!==BigInt(phase))continue;
  for(let y=ceil(-best-a[1]*x,b[1]);y<=fl(best-a[1]*x,b[1]);y++){
   let v=comb(a,b,x,y),z=0n;
   if(c){let w=mod(v[2],c[2]);if(2n*w>c[2])w-=c[2];z=(w-v[2])/c[2];v[2]=w;}
   const h=v.reduce((s,x)=>abs(x)>s?abs(x):s,0n);trials++;
   if(h<best || h===best&&(!wit||v.reduce((a,b)=>a+abs(b),0n)<wit.reduce((a,b)=>a+abs(b),0n))){best=h;wit=v;}
  }
 }
 return {C:[a,b,c],best,wit,trials};
}
function box(C,p,H){
 const P=BigInt(p),n=C.length;let k=n-1;while(k>=1&&C[k][k]<=2n*H+1n)k--;
 const solve=(V,i)=>{
  if(i>k){
   for(;i<n;i++){const D=C[i][i];let w=mod(V[i],D);if(2n*w>D)w-=D;V=comb(V,C[i],1n,(w-V[i])/D);}
   if(V.some(w=>abs(w)>H))throw Error("box");
   return V;
  }
  let z=C[i][i];
  for(let a=ceil(-H-V[i],z);a<=fl(H-V[i],z);a++){
    let R=solve(comb(V,C[i],1n,a),i+1);if(R)return R;
  }
  return null;
 };
 for(let x=1n;x*C[0][0]<=H;x++){
   const w=x*C[0][0];if(w%P||w%(P*P)===0n)continue;
   let V=solve(C[0].map(a=>x*a),1);if(V)return V;
 }
 return null;
}

function verify(p,N,j,J,v){
 const P=BigInt(p),x=v[J.indexOf(j)];
 if(x%P||x%(P*P)===0n)throw Error("target mark");
 for(let i=0;i<J.length;i++)if(J[i]!==j && J[i]>=2 && J[i]<=N-2*(p-1)&&v[i]%(P*P))throw Error("foreign mark");
 let L=1n;for(let a=2n;a<=N;a++)L=L*a/eg(L,a)[0];
 const T=Array.from({length:N+1},(_,i)=>i===0?0n:(i%2?1n:-1n)*L/BigInt(i));
 let C=Array(N+1).fill(0n),B=Array(N+1).fill(0n); B[0]=1n;
 for(let k=1;k<=N;k++){
   let w=Array(N+1).fill(0n);for(let i=0;i<=N;i++)if(B[i])for(let a=1;i+a<=N;a++)w[i+a]+=B[i]*T[a];B=w;
   const j0=J.indexOf(k);if(j0>=0)C=comb(C,B,1n,v[j0]*L**BigInt(N-k));
 }
 if(C.some(x=>x%L**BigInt(N)))throw Error("integer lift");
}
const tests=[[3,6,2,"60","30","30"],[5,12,2,"55440","23688","6930"],[5,12,3,"30240","5040","4620"],[5,12,4,"15120","5040","4620"],[7,18,2,"183783600","183783600","11351340"],[7,18,3,"432432000","43243200","7567560"],[7,18,4,"2594592000","64864800","16216200"],[7,18,5,"389188800","25945920","8648640"],[7,18,6,"129729600","8648640","8648640"],[11,30,2,"29028944415744000","2543365802577600",null]];
for(const [p,N,j,e2,e3,ef] of tests){
 const l=j+p-1,J0=[j,l],D=lattice(N,J0,p),ini=shortest(p,N,J0,D[0][0]+D[1][1]);
 if(ini.best!==BigInt(e2)||!ini.wit)throw Error("two");verify(p,N,j,J0,ini.wit);
 let best=ini.best;
 for(let t=1;t<=N;t++)if(t!==j&&t!==l){
  const J=[j,l,t],v=shortest(p,N,J,best);
  if(v.wit){verify(p,N,j,J,v.wit);best=v.best;}
 }
 if(best!==BigInt(e3))throw Error(["three",p,N,j,best]);
 if(ef!==null){
  const J=[j,...Array.from({length:N},(_,i)=>i+1).filter(i=>i!==j)],C=lattice(N,J,p),H=BigInt(ef);
  const w=box(C,p,H);if(!w||box(C,p,H-1n))throw Error(["full",p,N,j]);verify(p,N,j,J,w);
 }
}

```
