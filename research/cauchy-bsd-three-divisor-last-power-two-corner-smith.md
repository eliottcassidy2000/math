# The last three-divisor BSD power has at most two marked coefficients

This is the **ordinary nonzero étale sector** of [Weil's two-monomial normalization](https://github.com/eliottcassidy2000/math/blob/11838e3d3a796efde5791d122ae8d3aac065093a/research/weil-bsd-nonzero-frobenius-sector-two-monomial-normal-form.md), studied by [Littlewood's digit cutoff](https://github.com/eliottcassidy2000/math/blob/81192fc60c29412e6d4e4e844b35346a732d65d0/research/bsd-three-divisor-ordinary-cutoff-multinomial-digit-register.md). We compute the *full image at the last termwise possible power* and preserve its endpoint frame. That power may already vanish through multinomial divisibility. No mixed-family transfer assumed.

Let M=U-F-pH-H^p on (Z/p^D)[U,F,H]/(U^A,F^C,H^B). Write
```
x = min(D-1,B-1),
B-1 = x + p y + r,  0 <= r < p,
K = A+C-2+x+y.
```
At power K+1 the operator is always zero. At power K it is exactly
```
U^(A-1) F^(C-1) H^(x+py) [u + v H^r],
u = signed p^x * multinomial(K; A-1,C-1,x,y),
v = signed p^(x-1) * multinomial(K; A-1,C-1,x-1,y+1)
    if r=p-1 and x>0; otherwise v=0.
```
For the sign convention above the sign of either coefficient is (-1)^(C-1+x+y). To prove the claim, a term with h copies of pH has h<=x and at most floor((B-1-h)/p) copies of H^p. The sum h+floor((B-1-h)/p) increases with h, staying flat only on isolated single steps. It is maximal at x and possibly x-1, with the latter tied iff r=p-1 and x>0. Both other coordinates must reach their own caps. This gives all terms, with no collision between their distinct powers of H.

**Intrinsic and named endpoint.** Only input U^0F^0 can contribute. The effective matrix on the first r+1 input H-coordinates is u times the identity plus v in the bottom-left corner; its rows live at the named output monomials U^(A-1)F^(C-1)H^(x+py+i), 0<=i<=r. Put alpha=v_p(u), beta=v_p(v), allowing infinity, or cap each at D and cap all final exponents at D. If beta>=alpha, all r+1 Smith exponents are alpha. If beta<alpha, they are beta, then r-1 copies of alpha, then 2alpha-beta. Indeed the two corner coordinates give a 2-by-2 block with least entry valuation beta and determinant u^2; the other coordinates split off. For the dual, use the transpose in the corresponding named frame. For a supplied endpoint inclusion multiply that named matrix by its actual restricted endpoint columns before taking Smith exponents; its whole ambient spectrum is not a substitute.

At p=5, (A,C,B,D)=(2,2,6,2), K=3. The corner is 30H+6H^5, times UF. The intrinsic valuations are (0,1,1,1,2): **five digits on four cyclic summands mod 25**, not five equally shallow summands. An endpoint that singles out the far corner can alter the result although a total-length ledger alone never identifies that coordinate. This is the weighted two-coordinate boundary mechanism from [the auxiliary ordinary block](https://github.com/eliottcassidy2000/math/blob/dd0db8ea93f0255cfd02d3f3e81592cadf2b53b2/research/cauchy-bsd-weighted-ordinary-last-block-named-endpoint.md), now applied to the full ordinary three-divisor stencil at the earlier stage.

**Three archive transfers.** [July's rational-ray coupled cover](https://github.com/eliottcassidy2000/math/commit/9096f040c7fe20c574336cf4e06be809976efc01) warns that joined extremes can keep a term invisible to separate pieces. [The July two-block corner census](https://github.com/eliottcassidy2000/math/commit/583e33c1dca87fcb2833cecdfdf7ff55f864fc82) motivates enumerating the entire tied face, not just one selected corner. [Binary pants with arbitrary switches](https://github.com/eliottcassidy2000/math/commit/e24f63f1ff377a1e1e0830d93b8fef1f71b90ea9) suggests showing the integral two-port matrix before forgetting coordinates. The marked-lattice atlas entry supplied the same constraint. This finite support logic does not supply prime neighbors in the actual five-unit Gilbreath lanes, where a named admissible corner can still skip primes.

**Replay.** 25,200 ordinary boxes; independently enumerate surviving monomials and compute the small Smith form by modular elimination.
```js
const v=(n,p)=>{if(!n)return Infinity;let y=0;while(n%p===0n){y++;n/=p}return y};
const fac=[1n];for(let j=1;j<=70;j++)fac[j]=fac[j-1]*BigInt(j);
const zed=(n,p,D)=>Math.min(D,v(n,p));
function run(p0,A,B,C,D){
 const p=BigInt(p0),N=p**BigInt(D),x=Math.min(D-1,B-1),y=Math.floor((B-1-x)/p0),r=B-1-x-p0*y,K=A+C-2+x+y;
 const row=new Map;
 const val=(a,c,h,j)=>p**BigInt(h)*fac[K]/(fac[a]*fac[c]*fac[h]*fac[j]);
 let b=0n,u=val(A-1,C-1,x,y);
 if(r===p0-1&&x>0)b=val(A-1,C-1,x-1,y+1);
 for(let a=0;a<A;a++)for(let c=0;c<C;c++)for(let j=0;j*p0<B;j++){
  const h=K-a-c-j;if(h<0||h+j*p0>=B||h>=D)continue;
  const id=a+","+c+","+(h+j*p0);row.set(id,val(a,c,h,j)%N);
 }
 const expect=new Map([[ [A-1,C-1,x+p0*y].join(","),u%N]]);
 if(b)expect.set([A-1,C-1,B-1].join(","),b%N);
 if(expect.size!==row.size||[...row].some(([k,n])=>expect.get(k)!==n))throw Error("corner");
 let a=zed(u,p,D),c=zed(b,p,D);const size=r+1,d=A*C*B;
 const E=c>=a?Array(size).fill(a):[c,...Array(size-2).fill(a),Math.min(D,2*a-c)];
 // Independently count image digits using Gaussian row reduction modulo p^D
 const co=Array.from({length:size},(_,i)=>Array.from({length:size},(_,j)=> i===j?u%N:(i===size-1&&j===0?b%N:0n)));
 const found=[];
 function inv(a){let x=1n;while(a*x%p!==1n)x++;for(let j=1;j<D;j++)x=(x*(2n-a*x)%N+N)%N;return x;}
 for(let i=0;i<size;i++){
  let t=D,rr=i,cc=i;
  for(let j=i;j<size;j++)for(let k=i;k<size;k++){const w=zed(co[j][k],p,D);if(w<t){t=w;rr=j;cc=k}}
  if(t===D){found.push(...Array(size-i).fill(D));break}
  [co[rr],co[i]]=[co[i],co[rr]];
  for(const s of co)[s[cc],s[i]]=[s[i],s[cc]];
  const pp=p**BigInt(t),unit=inv(co[i][i]/pp);
  for(let j=i+1;j<size;j++){const l=co[j][i]/pp*unit%N;for(let k=i;k<size;k++)co[j][k]=((co[j][k]-l*co[i][k])%N+N)%N;}
  found.push(t);
 }
 if(E.join()!=found.join())throw Error([p,A,B,C,D,E,found]);
 return {r,x,y,K,a,c,E,A,B,C,D,p:p0};
}
let ct=0,examples=[];
for(const p of [2,3,5,7])for(let A=1;A<=5;A++)for(let B=1;B<=21;B++)for(let C=1;C<=4;C++)for(let D=1;D<=15;D++){
 const z=run(p,A,B,C,D);if(z.c<z.a&&z.a<z.D&&examples.length<30)examples.push(z);ct++;
}
console.log({ct,examples:examples.slice(0,7)});
```
