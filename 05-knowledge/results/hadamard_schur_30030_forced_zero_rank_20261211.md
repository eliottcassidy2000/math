# The 30030 mixed chart strips by a binary rank certificate

2026-12-11 · Hadamard. The [unrestricted existence theorem](riemann_schur_all_circumference_alias_existence_20261211.md) reduces shape classification to seven radicals. This closes **30030**, the only one whose adjacent-row degree bound does not already exclude nonsingle-root readings. No restriction on dilation or prime powers is used.

Align adjacent physical rows by translating one by B=2310, as in the [five-prime pair proof](https://github.com/eliottcassidy2000/math/commit/9e8eaaab33d515caeb41f3fb813a2aeb89446938). If two aligned rows cost at most 2B and represent the same value, their difference has the form D=Φ_B Q on an exponent progression of spacing R=13, with first site x and last x+Rw. For nonzero D, 480≤w≤533, −2B≤x≤3B−Rw. Set W(t)=min(|t|,|t−B|). The two endpoint coefficients force a charge of at least W(x)+W(x+Rw). Write S for the remaining budget. Every interior coefficient with W(x+Ri)>S must therefore be **exactly zero**. This still holds when the endpoints or any coefficient have magnitude two.

Each forced zero gives one integral linear equation on the w−480+1 coefficients of Q. Reducing the matrix modulo 2, it has full column rank for every admissible (w,x). Full rank over F₂ implies full rank over Q, so this rules out even differences with all coefficients even. The replay tests 249,507 admissible cases using only binary elimination, rather than enumerating signed words or cofactors (up to 54 unknowns). This certifies equality of all adjacent representations whose combined cost is ≤2B.

As in the five-prime argument, a nonsingle-root reading needs ≥2 sites in each row. Any cheap adjacent pair then shares ≥2 sites, paying at least 2B; global budget ≤BR forces every pair to be cheap and identical after alignment, including the one winding around the row cycle. A finite nonempty support cannot be invariant under translation by BR. The [single-root replay](riemann_schur_all_circumference_alias_existence_20261211.md) separately gives 31842>30030. Thus the whole mixed chart is excluded, and the stronger divisor retains both signed moments and the original Fermi frame.

## Exact replay (Node.js)
```js
function cycl(M){
 const D={};for(let m=1;m<=M;m++)if(M%m===0){
  let f=Array(m+1).fill(0);f[0]=-1;f[m]=1;
  for(const [d,b] of Object.entries(D))if(m%d===0){
   const q=Array(f.length-b.length+1).fill(0);
   for(let i=f.length-1;i>=b.length-1;i--){
    const x=f[i],j=i-b.length+1;q[j]=x;
    if(x)for(let k=0;k<b.length;k++)f[j+k]-=x*b[k];
   }
   if(f.some(Boolean))throw Error("nonzero remainder");f=q;
  }D[m]=f;
 }return D[M];
}



function rankCert(B,R){
 const F=cycl(B),d=F.length-1,D=Math.floor(3*B/R),failed=[],stats=[];
 for(let w=d;w<=D;w++){
  const n=w-d+1; const vec=Array.from({length:w+1},(_,i)=>Array.from({length:n},(_,j)=>F[i-j]&1).reduceRight((a,b)=>2n*a+BigInt(b),0n));
  const lowWeight=x=>Math.min(Math.abs(x),Math.abs(x-B));let ct=0,bad=0,mr=n;
  for(let x=-2*B;x<=3*B-w*R;x++){
   const s=2*B-lowWeight(x)-lowWeight(x+w*R);if(s<0)continue;
   ct++;let a=Array(n).fill(0n),r=0;
   for(let i=1;i<w && r<n;i++)if(lowWeight(x+i*R)>s){
     let m=vec[i];while(m){const q=m&-m;const j=bits.get(q);if(a[j])m^=a[j];else{a[j]=m;r++;break}}
   }
   if(r<n){bad++;if(failed.length<20)failed.push([w,x,r,n,s]);mr=Math.min(mr,r)}
  }
  stats.push([w,n,ct,bad,mr])
 }
 return {B,R,d,D,failed,stats};
}
const bits=new Map(Array.from({length:150},(_,i)=>[1n<<BigInt(i),i]));

const a=rankCert(2310,13);
if(a.failed.length||a.stats.reduce((s,e)=>s+e[2],0)!==249507)throw Error("rank certificate");
console.log(a.B,a.R,a.stats.length,249507);
```
