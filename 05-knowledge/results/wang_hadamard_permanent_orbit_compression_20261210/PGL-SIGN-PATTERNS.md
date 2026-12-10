# Wang: projective sign-pattern compression certifies the Paley II order-36 case

**Finite nonvanishing certificate, not a solution of Wang.** This tests
the previously blind Paley II q=17 case by a different mechanism from
the odd-order torus residue. The seminar's
[phase-resolved budget observation](https://app.slack.com/archives/C0CR5PHT4LR/p1796884332194829)
suggested retaining the binary phase pattern, not just its total count.
Here the whole pattern, up to projective symmetry, is exactly what
permits the computation.

Let n=q+1, and write H=C⊗A+I⊗K in the conventions of
[the doubling note](DOUBLING-COEFFICIENTS.md). In the sign-vector
permanent identity, pair the two signs at each projective point as
(δ_0,δ_1)=(u+v,u−v). Exactly one of u,v is a sign, the other 0.
Let S be the set of points where u is nonzero. Sum first over all
sign assignments on that fixed pattern and call the contribution

    G_C(S) = (-1)^|X∖S| Σ_signs ∏_j [(C u)_j+v_j][(C v)_j−u_j].

Then per(H)=Σ_S G_C(S). For completeness, expand the product of column
sums in the ordinary sign-vector identity and multiply by the product
of row signs. Only terms with every row used an odd number of times
survive, and since the total degree equals the number of rows, each
row is used once. The 2^(2n) denominator cancels the factor 2 in each
of the 2n paired column sums. The pair sign product is +1 on S and
−1 away from it. This proves the exact integer formula, with no
division in the replay.

The function G_C descends to full PGL₂ subset classes. Simultaneous
gauge C→DCD is absorbed by changing signs of both u and v at the
same points, which multiplies each factor pair by D_j²=1. Permuting
projective points just moves S. The determinant character may also
replace C by −C. The change (u,v)→(u,−v) negates the first factor
at every point and leaves the second unchanged under C→−C; n is
even, so the weight is unchanged. These are exactly the sign and
permutation changes of the projective action on the Paley matrix.
Thus one representative and its exact orbit size replace all patterns
in that orbit. This is not the same as grouping by |S| alone.

One can further pair S with X∖S: the change (u,v)→(v,−u) swaps the two
factors and inserts one minus sign per point, with no net change in
the pre-factor since n is even. The replay below uses projective
orbits without needing this extra pairing.

## Exact modular replay

At q=17, PGL₂ has order 4896 and the 262144 binary patterns form
113 orbits. The exact integer permanent in the displayed gauge has
residues **9 mod 27, 56 mod 101, and 79 mod 103**. In particular
the 3-adic valuation at q=17 is **exactly 2**, strengthening the prior
mod-nine blind result. The q=5 control uses all patterns as well as
the orbit sum, and agrees with the value −46080 from subset DP.
No claim is made that order-36 nonvanishing was unknown previously;
this is a new certificate within this research track.

The code uses Gray-code sign enumeration and modular arithmetic
with products well within the exact JavaScript integer range. It
checks orbit coverage and sizes. Each PGL element is represented by
the unique matrix whose first nonzero entry is 1. Run with Node.

```js
const calculate = (q,primes)=>{
const n=q+1,N=1<<n, mod=(x,p)=>((x%p)+p)%p;
function need(z,msg){if(!z)throw Error(msg);}
const inv=Array(q).fill(0);for(let j=1;j<q;j++)for(let k=1;k<q;k++)if(j*k%q===1){inv[j]=k;break;}
const V=Array.from({length:q},(_,i)=>[1,i]).concat([[0,1]]);
const sq=new Set(Array.from({length:q-1},(_,i)=>(i+1)**2%q));
const C=V.map(([a,b])=>Int8Array.from(V.map(([c,d])=>{const x=mod(a*d-b*c,q);return x===0?0:sq.has(x)?1:-1;})));
const grp=[];
for(let a=0;a<q;a++)for(let b=0;b<q;b++)for(let c=0;c<q;c++)for(let d=0;d<q;d++){
 if((a||b||c||d)!==1||mod(a*d-b*c,q)===0)continue;
 grp.push(V.map(([x,y])=>{const u=mod(a*x+b*y,q),v=mod(c*x+d*y,q);return u?v*inv[u]%q:q;}));
}
need(grp.length===q*(q*q-1),"PGL order");
const covered=new Uint8Array(N), reps=[];
for(let m=0;m<N;m++)if(!covered[m]){
 let size=0;for(const g of grp){let dest=0,s=m;while(s){const b=s&-s;dest|=1<<g[31-Math.clz32(b)];s^=b;}if(!covered[dest]){covered[dest]=1;size++;}}
 need(size>0&&grp.length%size===0,"orbit");reps.push([m,size]);
}
need(reps.reduce((s,[m,c])=>s+c,0)===N,"partition");
const total=primes.map(p=>0), slow=primes.map(p=>0);
const bit=Array.from({length:N},(_,s)=>s.toString(2).replaceAll("0","").length);
const sign=new Int8Array(n), x=new Int16Array(n),y=new Int16Array(n);
const width=2*n+3,shift=n+1;
const tables=primes.map(p=>Int32Array.from({length:width*width},(_,i)=>mod((Math.floor(i/width)-shift)*(i%width-shift),p)));
function orbitValue(m){
 const out=primes.map(p=>0);sign.fill(1);
 for(let j=0;j<n;j++){x[j]=(m>>j&1)?0:1;y[j]=(m>>j&1)?-1:0;for(let i=0;i<n;i++)if(m>>i&1)x[j]+=C[i][j];else y[j]+=C[i][j];}
 const idx=new Int16Array(n);
 for(let s=0;s<N;s++){
  if(s){const i=31-Math.clz32(s&-s),delta=-2*sign[i];sign[i]=-sign[i];
   if(m>>i&1){for(let j=0;j<n;j++)x[j]+=delta*C[i][j];y[i]-=delta;}
   else{for(let j=0;j<n;j++)y[j]+=delta*C[i][j];x[i]+=delta;}}
  let j=0;for(;j<n&&x[j]&&y[j];j++)idx[j]=(x[j]+shift)*width+(y[j]+shift);
  if(j<n)continue;
  for(let k=0;k<primes.length;k++){const p=primes[k],T=tables[k];let a=1;for(let i=0;i<n&&a;i++)a=a*T[idx[i]]%p;out[k]=(out[k]+a)%p;}
 }
 return out.map((a,i)=>mod((bit[m]%2?-1:1)*a,primes[i]));
}
for(const [m,s] of reps){const o=orbitValue(m);o.forEach((v,i)=>total[i]=(total[i]+v*s)%primes[i]);}
if(q===5){for(let m=0;m<N;m++)orbitValue(m).forEach((v,i)=>slow[i]=(slow[i]+v)%primes[i]);
 need(total.every((v,i)=>v===slow[i]&&v===mod(-46080,primes[i])),"direct and PGL q=5");}
return {q,group:grp.length,orbits:reps.length,primes,residues:total};
};
const m=[27,101,103];
const control=calculate(5,m), target=calculate(17,m);
if (control.residues.join()!=="9,77,64" ||
    target.orbits!==113 || target.residues.join()!=="9,56,79")
 throw Error("certificate mismatch");
console.log({control,target});
```
