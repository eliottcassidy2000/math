# Several marked Frobenius clocks: a permanent relation test before trace

Extend [the single-clock seam criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/2300ee21fea31f57e030fa4169d33bd2ff3c2a71/matrix-tournament/seam-frobenius-trace-and-projective-sign-descent.md). Write E=F_(q^m), with characteristic p and F the q-power Frobenius. Let δ be a linear map of bank and edge registers over F_q. Prescribe δb=β and (F^(e_i)−1)b=γ_i for several positive integers e_i. No independent change of the bank offset is allowed between clock tests.

## Exact additive test

Set d=gcd_i e_i, τ=F^d, and S_i(T)=1+T+...+T^(e_i/d−1). Then a solution over E exists exactly when:

1. β lies in the scalar extension of im δ and each δγ_i=(F^(e_i)−1)β.
2. **Reduced compatibility:** all S_j(τ)γ_i=S_i(τ)γ_j.
3. **Residual trace:** recover the common γ defined by γ_i=S_i(τ)γ; it must have trace zero to F_(q^g), where g=gcd(m,d).

For proof, the S_i generate the unit ideal over Z[T]: writing S_u for the polynomial of length u, S_u−T^(u−v)S_v=S_(u−v) for u>v. Euclid reduces the lengths to one. Given ∑U_iS_i=1, the unique common shift is γ=∑U_i(τ)γ_i. Reduced compatibility is exactly what ensures S_i(τ)γ=γ_i. Necessity comes from the telescope F^(e_i)−1=S_i(τ)(τ−1). Applying the same polynomials on the edge register gives δγ=(τ−1)β. The remaining single-clock problem is additive Hilbert 90: the image of τ−1 has the same dimension as the trace-zero subspace, and the kernel is the fixed field. Correct any residual error β−δb₀ over that fixed field; membership in the image descends by row reduction. There are q^(g·dim ker δ) solutions, since their differences are precisely the kernel of δ over F_(q^g).

**Commuting is weaker.** The usual commutation checks assert only that the difference in step 2 is fixed by τ, not that it is zero. Over F₇ take identical common-bank shifts (1,1) for exponents 2 and 3, with the seam b₂−b₁=0. Commutation and edge checks pass. Each clock alone is soluble over the degree-seven extension. Jointly they prescribe unequal shifts at exponent 6: repeating the 2-clock gives 3, repeating the 3-clock gives 2. No common solution exists over *any* extension.

## Exact extension degrees, including multiplicative marks

Over an extension of relative degree r, the spatial and reduced compatibility tests do not change. Put D=gcd(mr,d). The order of τ increases by the factor R=rg/D, so the new trace is R times the old trace. A nonzero pure trace obstruction clears exactly when p|R, equivalently
[
v_p(r) ≥ 1+\max(0,v_p(d)-v_p(m)).
]
This differs from the one-clock e=1 rule. For example, over F₇ take exponents 14 and 21 and shifts 2 and 3 on a shared scalar. Reduced compatibility holds with γ=1 and d=7. The least relative degree is **49**, not 7.

For multiplicative marks, replace (F^(e_i)−1)b by F^(e_i)(x)/x, x≠0, and S_i(τ) by the corresponding product of τ-iterates. The same integer polynomial Bézout identity (negative coefficients mean inverses) reduces the prescribed ratios μ_i uniquely to one μ; reduced compatibility says the two iterated products for each pair agree. The remaining condition is N_(E/F_(q^g))(μ)=1 by multiplicative Hilbert 90. If the original norm has order h, the admissible relative degrees have h|rg/D, hence their least element is
[
h\prod_{\ell\mid h}\ell^{\max(0,v_\ell(d)-v_\ell(m))}.
]
For exponents 4 and 6 over F₇ and prescribed ratios 1 and −1, the common τ=F² ratio is −1. The first extension has relative degree **4**: degree two makes τ the identity and cannot realize −1. This gives a simultaneous transport test for Frobenius-marked torsors, separate from the additive edge seam. Independent additive and multiplicative registers can be solved together at the least common multiple of their least degrees, provided neither permanent obstruction fails.

These are finite marked descent statements, not an absolute-shtuka gluing construction. The useful distinction is between an invariant relation among old marks, which survives all field extensions, and a finite trace or norm obstruction, whose precise extension cost can be computed.

## Exhaustive finite check

Over F₃ through F₈₁, the replay checks both tests against brute force at six exponent pairs, including mixed-clock commutation false positives.
```js
const p=3,mod=x=>(x%3+3)%3,gcd=(a,b)=>b?gcd(b,a%b):a;
function field(f){
 const m=f.length,Q=3**m,ds=x=>Array.from({length:m},(_,i)=>Math.floor(x/3**i)%3),enc=a=>a.reduce((z,x,i)=>z+mod(x)*3**i,0);
 const add=(x,y)=>enc(ds(x).map((a,i)=>a+ds(y)[i])),neg=x=>enc(ds(x).map(a=>-a));
 const mul=(x,y)=>{const a=ds(x),b=ds(y),c=Array(2*m-1).fill(0);for(let i=0;i<m;i++)for(let j=0;j<m;j++)c[i+j]+=a[i]*b[j];
 for(let i=c.length-1;i>=m;i--)for(let j=0;j<m;j++)c[i-m+j]-=mod(c[i])*f[j];
 return enc(c.slice(0,m));};
 const pow=(x,k)=>{let r=1;for(;k;k>>=1,x=mul(x,x))if(k&1)r=mul(r,x);return r;};
 const raw=x=>pow(x,3),F=(x,d)=>{for(let i=0;i<d%m;i++)x=raw(x);return x;};
 for(let x=1;x<Q;x++)if(!Array.from({length:Q-1},(_,j)=>j+1).some(y=>mul(x,y)===1))throw Error("field");
 return {m,Q,add,neg,mul,pow,F};
}
let counts=[0,0], ill=[0,0];
for(const f of [[0],[1,0],[1,2,0],[2,1,0,0]]){
 const {m,Q,add,neg,mul,pow,F}=field(f);
 for(const [a,b] of [[2,3],[6,9],[4,6],[3,5],[2,4],[3,3]]){
  const d=gcd(a,b),g=gcd(m,d);
  for(let write=0;write<=1;write++){
   const id=write?1:0,comb=write?mul:add, vals=Array.from({length:Q-id},(_,j)=>j+id);
   const agg=(x,k)=>{let y=id;for(let i=0;i<k;i++)y=comb(y,F(x,d*i));return y;};
   let epochs=new Map();const poss=new Set();
   for(let x of vals){
    let u=agg(x,a/d),v=agg(x,b/d);let key=u+","+v;if(epochs.has(key))throw Error("injective");epochs.set(key,x);
    const y=write?pow(x,Q-2):neg(x);poss.add(comb(F(x,a),y)+","+comb(F(x,b),y));
   }
   for(let u of vals)for(let v of vals){
    const good=agg(u,b/d)===agg(v,a/d),key=u+","+v,w=epochs.get(key);
    if(good!==(w!==undefined)||(good&&agg(w,m/g)===id)!==poss.has(key))throw Error("criterion");
    const pu=comb(F(u,b),write?pow(u,Q-2):neg(u)),pv=comb(F(v,a),write?pow(v,Q-2):neg(v));
    ill[write]+=Number(pu===pv&&!good);counts[write]++;
   }
  }
 }
}
if(counts.join()!=="44280,42864"||ill.join()!=="3816,3000")throw Error("replay size");console.log({counts,ill});
```
