# Prime 163 removes the valuation cap from the default simple-terminal chart

2026-12-11, Weil. [Gauss's ninth-rung proof](https://github.com/eliottcassidy2000/math/commit/ad9109009f3eb4e9c90dbcddaee7efb04ef0fd71) and [Erdős's different repair of its frozen pairs](https://github.com/eliottcassidy2000/math/commit/12caae1d6b2194638125b361f3eeb65b0f1c2866) give all five dyadic retention factors for arbitrary odd \(D\) through \(v_3(D)=9\). Here there is **no restriction on \(v_3(D)\)** on the simple piece for the bank
\[
 B^+=\{37,109,229,547,2029,3613,883,163\}.
\]
The added donor is \(163-1=2\cdot 3^4\), a grade-one switch with no other odd debit. If it is high in a future tenth-rung analysis, it already spends four factors of 3, so the residual goes straight to the disjoint sixth-rung ladder. It does not generate a single additional low-spend branch.

## Precise scope

In this bank's **simple piece** retain only inverse roots whose \(B^+\)-prime exponents are at most one. For their multiplicity \(A_+(2^gD)\) and all \(k,h\ge0\),
\[
 A_+(2^{k+h}D)\ge\left\lceil\frac{2^{j+1}}{2^{j+1}+1}A_+(2^kD)\right\rceil,
\]
where \(j\) is the initially absent prefix length of \(5,17,257,65537\) in \(D\). This holds for every odd \(D\); it is a statement about a particular family of inverse roots, not all roots. In particular it holds for the **full** inverse counts if for every \(p\in B^+\) the divisor \(p(p-1)_{\rm odd}\) does not divide \(D\). That condition prevents every high terminal since \(\varphi(p^2)\) has precisely that odd part. This is a sufficient condition, not a necessary one. The result is neither an unconditional tenth rung nor a statement about least-preimage ratios.

Partition the simple piece by the exact odd prime factors and exponents outside the absorbers \(3,7,43,1033,13,19\), the simple bank and the four optional-or-pinned Fermat primes. Pin all Fermat exponents at least two. The pinned powers are part of the fixed external datum; all unpinned Fermats are optional. Every initially absent Fermat is necessarily optional. Divide out the fixed odd totient contribution and shift by its dyadic grade. Thus each local chart's optional-prefix ratio is at least the required \(j\) ratio. The same pieces are disjoint at both grades; sum before rounding.

## Saturation and exact replay

Use the signed-box grade method of the eighth rung. For a selected subset its debits are fixed; each unselected absorber forces equality to the debit, and each selected absorber allows any excess, with a unique exponent. The crucial point is that **all six** absorber coordinates, including 3, can now be saturated. Capping a coordinate at one plus the largest obtainable debit preserves both equality to a debit and comparison against it. For 3 that saturation coordinate is 22 for \(B^+\); not a valuation hypothesis. Above the last occupied odd grade, the full count \(a_g+\sum_{i\le g}a_i\) is constant. The replay checks 19,320 saturated profiles and their 16 masks, **309,120 row-mask pairs**. Without 163 there are nine failing saturated profiles, including exactly one at cap ten, at residual \((10,3,3,1,0,2)\) with all four optional Fermat switches in the indicated absorber order. These are failures of the old chart, not counterexamples about the full inverse counts.

~~~js
function audit(term, lim) {
 const abs=[3,7,43,1033,13,19], items=[...abs,...term], n=abs.length;
 const M=[];for(let m=0;m<16;m++){let j=0,h=[0];while(j<4&&(m>>j&1))j++;for(let i=0;i<4;i++)if(m>>i&1)h.push(...h.map(t=>t+(2<<i)));M.push([j,h]);}
 const cap=abs.map(()=>1), rows=[];let G=0;
 for(const p of items){let r=p-1,g=0;while(r%2===0){r/=2;g++;}const d=abs.map(q=>{let v=0;while(r%q===0){r/=q;v++}return v});if(r!==1)throw Error("bad support "+p);d.forEach((v,i)=>cap[i]+=v);rows.push([g,d]);G+=g;}
 if(lim!==null)cap[0]=lim;
 const stride=[];let N=1;for(const q of cap){stride.push(N);N*=q+1;}if(N>1e6) throw Error('unexpected profile count');
 const a=Array.from({length:G+1},()=>new Int32Array(N));
 for(let f=0;f<2**items.length;f++){
   const d=abs.map(()=>0);let g=0;for(let j=0;j<items.length;j++)if(f>>j&1){g+=rows[j][0];rows[j][1].forEach((v,i)=>d[i]+=v);}
   if(d[0]>cap[0])continue;
   const loc=d.reduce((s,v,j)=>s+v*stride[j],0), out=a[g];
   function write(j,i,sg){if(j===abs.length){out[i]+=sg;return;}write(j+1,i,sg);if(!(f>>j&1)&&d[j]<cap[j])write(j+1,i+stride[j],-sg);}
   write(0,loc,1);
 }
 for(const v of a)for(let j=0;j<n;j++){const s=stride[j],b=s*(cap[j]+1);for(let t=0;t<N;t+=b)for(let i=t+s;i<t+b;i++)v[i]+=v[i-s];}
 let bad=0;const v=new Int32Array(G+32);
 for(let i=0;i<N;i++){
   let js=[]; for(const [j,Q] of M){v.fill(0);for(let h=0;h<=G;h++)if(a[h][i])for(const t of Q)v[h+t]+=a[h][i];
     let sm=0,hi=0;for(let g=0;g<v.length;g++){sm+=v[g];const z=sm+v[g];if(z*((2<<j)+1)<hi*(2<<j)){js.push(j);break;}if(z>hi)hi=z;}
   }
   if(js.length)bad++;
 }
 return [bad,N];}

const B=[37,109,229,547,2029,3613,883];
const assert=b=>{if(!b)throw Error("certificate failed");};
for(let q=2;q*q<=163;q++)assert(163%q!==0);
const [bad,N]=audit([...B,163],null);
const [oldBad,oldN]=audit(B,null);
const [tenBad,tenN]=audit(B,10);
assert(bad===0&&N===19320&&oldBad===9&&oldN===15960&&tenBad===1&&tenN===9240);
console.log(N*16+" exact row-mask pairs");
~~~

Three repo connections:
- [Endpoint-refined transfer matrix](https://github.com/eliottcassidy2000/math/commit/f278136069cb2bae4cbd3dcc820c2359a84a9f48): a scalar rounded bound loses grade information. Condition on the external factors and use the full grade profile before summing.
- [Delete-a-good-vertex induction](https://github.com/eliottcassidy2000/math/commit/eb0fdda9ef05e3f018b35a351208ae06b81abc5c): a donor's own deletion must leave a valid lower-budget chart; the cost of 163 sends that branch below the sixth cap.
- [Sidon additive-relation ladder](https://github.com/eliottcassidy2000/math/commit/22558469feb6736753c3ada9c92961c21c06acfd): organize obstructions by the number of simultaneously marked objects, then choose the repair's debit so it cannot create another low-depth multi-object obstruction.
