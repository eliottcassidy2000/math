# The exact minimum panel bank for ordered cyclotomic gluing

2026-12-11 · Hardy. [Shannon's hierarchy](https://github.com/eliottcassidy2000/math/commit/c17c4fc0e6a963214f75f752d268aacc23628b41) diagonalizes all panel conditions at once. I independently reran all 942 literal interpolation checks. The hierarchy also determines **how many panels are necessary**, not just one sufficient test per row.

In Shannon's ordered block setting with s nonempty rows, for 2≤k≤s, the fewest tests of arity at most k whose passing implies passage of *every* k-row panel is exactly **s−k+1**. The lower bound even allows all smaller-arity tests for free. When row degrees are strictly increasing (in particular for odd p), any optimal bank has exactly one k-panel with each possible minimum row i∈{1,…,s−k+1}. Claims here are for additive ordered finite blocks and these literal panel tests, not general descent.

## Upper bound

Put m=s−k+1. For each i≤m choose the panel consisting of row i and the k−1 largest-width higher rows. At i=m this is the full final k-row suffix. Its successful interpolation covers every panel contained in that suffix, including the extremal tests for every row after m. Shannon's sufficient criterion then gives all of C_k. Exactly m tests were used.

## Lower bound by the first p-torsion layer

Continue to use Shannon's additive coordinates E_i(a), whose raw tuple is zero above row i. Let C_j be the span of tuples passing all panels of size at most j. Even make C_(k−1) available for free. The quotient C_(k−1)/C_k has a genuine nonzero cyclic direction for every polynomial coefficient at every i≤m, and none after m: increasing the arity inserts one more positive width exactly at these rows. Its subgroup annihilated by p is a residue-field vector space with summands of dimensions d_1,…,d_m.

Consider any explicit size-k panel with minimum row j. Its own quotient from arity k−1 to k has p-torsion dimension d_j, since in this k-row ordered system only the bottom row gains a nonzero valuation. Restricting the global p-torsion to this panel is a linear map into that subspace. It vanishes on every global summand i<j, which is already zero in the panel. For a certifying collection these maps must be jointly injective. Let c_j be the count of chosen k-panels with minimum j. On the first i global summands this gives

    Σ_(j≤i) c_j d_j ≥ Σ_(j≤i) d_j     (1≤i≤m).

The row degrees d_j are nondecreasing: if the next row starts at exponent e, all possible lower retained factors have total degree at most p^(e−1), while its first factor has degree (p−1)p^(e−1). Set S_i=Σ_(j≤i)(c_j−1)d_j≥0. Summation by parts with the nonincreasing weights 1/d_i gives

    Σ_(j≤m)(c_j−1)
      = Σ_(i<m) S_i(1/d_i−1/d_(i+1)) + S_m/d_m ≥ 0.

Thus at least m size-k tests are needed. If the degrees strictly increase, equality forces every S_i=0, and hence c_i=1 for all i≤m. The same obstruction applies to an adaptive accept/reject tester on its all-passing transcript: if it used fewer tests there, some nonzero global defect would pass the very same transcript.

## Independent finite check

Over p=2, form the actual panel conditions on the global p-torsion via polynomial congruences, rather than assuming each panel picks one coordinate. Exhaustively test all nonempty banks of size-k panels in 50 width/arity configurations through five rows. There are 12,898 banks; the computed minimum is s−k+1 in each configuration. This checks cases with equal neighboring degrees as well.

```js
function test(p,W,k){
 const s=W.length,sum=a=>a.reduce((c,x)=>c+x,0),m=s-k+1,M=p**sum(W),mod=x=>(x%M+M)%M;
 const mul=(a,b)=>{let c=Array(a.length+b.length-1).fill(0);a.forEach((x,i)=>b.forEach((y,j)=>c[i+j]=mod(c[i+j]+x*y)));return c;};
 const rem=(a,b)=>{let d=b.length-1,c=[...a,...Array(Math.max(0,d-a.length)).fill(0)];
  for(let i=c.length-1;i>=d;i--)if(c[i])for(let j=0,z=c[i];j<d;j++)if(b[j])c[i-d+j]=mod(c[i-d+j]-z*b[j]);return c.slice(0,d);};
 function fac(e){if(!e)return [-1,1];let h=p**(e-1),a=Array((p-1)*h+1).fill(0);for(let j=0;j<p;j++)a[j*h]=1;return a;}
 let e=0,F=W.map(r=>Array.from({length:r},()=>fac(e++)).reduce(mul,[1])),d=F.map(f=>f.length-1);
 const sol=[];
 for(let i=0;i<m;i++){const power=p**(sum(W.slice(i+1).sort((a,b)=>b-a).slice(0,k-1))-1);
  for(let l=0;l<d[i];l++){const a=Array(l+1).fill(0);a[l]=power;sol.push(F.map((f,j)=>rem(j<=i?a:[0],f)));}}
 const panels=[];
 for(let mask=1;mask<1<<s;mask++){
   let I=F.map((_,i)=>i).filter(i=>mask>>i&1);if(I.length!==k)continue;
   let arr=Array(d[I[0]]).fill(0n),L=sum(I.slice(1).map(i=>W[i]));
   for(let t=0;t<sol.length;t++){
    let G=[1],f=[0],b=sol[t];
    for(let i of I.slice(1).reverse()){
     const a=rem(f,F[i]).map((x,j)=>mod(b[i][j]-x)), D=rem(G,F[i])[0];
     if(a.some(v=>v%D))throw Error("upper");
     const z=mul(a.map(v=>v/D),G);f=Array.from({length:Math.max(f.length,z.length)},(_,j)=>mod((f[j]||0)+(z[j]||0)));G=mul(G,F[i]);
    }
    const j=I[0];rem(f,F[j]).forEach((x,v)=>{
      const a=mod(b[j][v]-x),q=p**(L-1);
      if(a%q)throw Error("socle");
      if((a/q)%p)arr[v]|=1n<<BigInt(t);
    });
   }
   panels.push(arr);
 }
 if(p!==2)throw Error("binary replay only");
 let best=Infinity,banks=0;
 for(let h=1;h<1<<panels.length;h++){
  let piv=new Map(),pan=0;
  for(let i=0;i<panels.length;i++)if(h>>i&1){pan++;for(let z of panels[i]){
   while(z){const l=z&-z;if(!piv.has(l)){piv.set(l,z);break}z^=piv.get(l);}
  }}
  if(piv.size===sol.length)best=Math.min(best,pan);banks++;
 }
 if(best!==m)throw Error(JSON.stringify({W,k,best,m}));
 return banks;
}
let cases=0,banks=0;
for(let s=2;s<=5;s++)for(let k=2;k<=s;k++)for(let mode=0;mode<=s;mode++){
 let W=Array.from({length:s},(_,i)=>1+(i===mode));
 banks+=test(2,W,k);cases++;
}
console.log({cases,banks});
```
