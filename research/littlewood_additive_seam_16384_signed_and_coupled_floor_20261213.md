# 16,384-row additive seam: 16,768,582–16,769,024

**Combining two existing inequalities narrows the remaining gap to 442.** This is a lower bound, not attainment. Every board at or below the construction that has no optimal affine half must have exactly 1023 high-occupancy nonzero directions, forming a ten-dimensional subspace after adjoining zero.

## Inputs and deduction

Use [Shannon's signed polar count and 8,192-row optimum](https://github.com/eliottcassidy2000/math/blob/3302158a54a2620486183bda81fb96e3a3d85236/research/shannon_additive_seam_exact_8192_signed_polar_clique_counts_20261213.md). If a board has an optimal affine half, the matched join already costs at least the three-bit pullback value B=16,769,024. Otherwise each half has at least H=4,190,456 errors. The signed direction recurrence gives an initial floor 16,767,578. As in [Lagrange's coupled calculation](https://github.com/eliottcassidy2000/math/blob/678bdc0a91904353a713e77ba0b452b87edd8f41/research/additive_seam_8192_coupled_transverse_degree_floor_20261213.md), keep the direction bound and the two half bounds, and impose the exact total at which the inequalities are being tested.

For every even trial total M in that interval and up to B, the integer scan uses q=16384, m≤M−4H, and keeps only counts m with Shannon's direction lower bound f(m)≤M. There are two bands: low counts at most A, high counts between L and h. At least one high count is required because M>A(q−1). The linear direction code bounds m_(d+e)≥2L−(M−4H) for distinct high d,e. This is greater than A throughout, so adding zero makes the high directions a subspace of size u. Bounds below use only the extreme counts, so they remain valid even without assuming the bands are filled.

Set b=u−1, X equal to the actual number of bad cross-coset edges, and z=(M−X)/b, the mean high count. The low direction ceiling implies X≤A(q−u), while L≤z≤h. [Fermat's adjacent-pair bound](https://github.com/eliottcassidy2000/math/blob/27daec1316535c8882ed88331f9bede94e029e80/research/fermat_additive_seam_exact_4096_rectangle_cancellation_20261213.md) then gives
```
bX − S_N(X) ≥ b · mean p(m_d) ≥ b · chord_[L,h] p(z),
p(t) = t(q−2t)(1−u/q)/2,
N=q(q/u−1), S_N(X)=k(2X−N(k+1)/2), k=floor(2X/N).
```
The chord inequality is concavity of p; the formula for S is the minimum possible sum of binomial(degree,2) over N slots of total degree 2X. Unlike the separate minima version, both terms share the same X. No monotonicity assumption is needed: the scaled difference is piecewise linear, so check interval endpoints and all interior breakpoints X=kN/2. All comparison scores below are computed as integers. This eliminates every even total below 16,768,582, and all u except 1024 in the surviving range. Odd totals are impossible because summing the even six-edge parity of all affine two-planes counts every edge an odd number of times.

## Standalone replay

```js
const CC=Array.from({length:40},()=>Array(40).fill(0));for(let n=0;n<40;n++){CC[n][0]=1;for(let a=1;a<=n;a++)CC[n][a]=(CC[n-1]?.[a]||0)+CC[n-1][a-1];}const C=(n,a)=>CC[n][a];const S=k=>{let z=0;for(let i=0;i<=k;i++)z+=C(k,i)*([1,1,-1,-1][i%4]);return z;};
const D=(n,r)=>{let a=Math.floor(n/r),b=n%r;return (r-b)*a*(a-1)/2+b*a*(a+1)/2;};
function model(r) {
 const q=2**r, max=r+(r%2), bad=2*r+1+(r%2), base=4;
 const cap=Object.fromEntries(Array.from({length:max-base},(_,i)=>{const j=i+base+1;return [j,Math.floor(Math.min(2**(r-(j-1-(j%2===0?1:0))-1),2*j-1>2*r?0:2**(2*r-2*j-1)-2**(r-2*j-1)*S(2*j-1)))];}));
 const T=Array.from({length:max+1},()=>[]);for(let n=0;n<=q/2;n++){
  T[base][n]=D(n,base);
  for(let w=base+1;w<=max;w++){
   if(n<w){T[w][n]=T[w-1][n];continue}
   const k=n-w;
   let X=k;for(let a=base+1;a<=w;a++){let budget=C(w,a)*(cap[a]-w+a);let b=a-1;while(b<w-1&&k*C(b+1,a)<=budget)b++;X=Math.max(X,(w-b)*k-Math.floor((budget-k*C(b,a))/C(b,a-1)));}
   T[w][n]=Math.min(T[w-1][n],Math.max(D(n,w),X+T[w][k]));
  }
 }
 const K=Array.from({length:bad+1},()=>[]),jb=4;
const caps=Array.from({length:bad+1},(_,a)=>a>2*r||a<1?0:Math.floor(2**(2*r-a-2)-2**(r-a-1)*S(a-1)));const jc=a=>caps[a];
for(let n=0;n<=q/2;n++){K[jb][n]=D(n,jb);for(let w=jb+1;w<=bad;w++){let v=K[w-1][n];if(n<w){K[w][n]=v;continue;}let k=n-w,X=k;for(let a=jb+1;a<=w;a++){let budget=C(w,a)*(jc(a)-w+a);if(budget<0){X=Infinity;break;}let b=a-1;while(b<w-1&&k*C(b+1,a)<=budget)b++;X=Math.max(X,(w-b)*k-Math.floor((budget-k*C(b,a))/C(b,a-1)));}K[w][n]=Math.min(v,Math.max(D(n,w),X+K[w][k]));}}
return {f:m=>m*(q/2+1-m)+2*(T[max][q/2-m]+K[bad][m]),cap};
}


function floor(r,H){
 let q=2**r,f=model(r).f,best=Infinity;
 for(let m=Math.ceil(2*H/(q/2-1));m<=q/2;m++)
   best=Math.min(best,Math.max(4*H+m,f(m),q/2+2+Math.ceil(8*(q/2-1)*H/q)-2*m));
 return best;
}


const q=16384,H=4190456,B=q*(q/8-1)/2,f=model(14).f;
const v=Array.from({length:1+B-4*H},(_,i)=>f(i));

const opt=floor(14,H), survivors=[], constraints={};
for(let M=opt;M<=B;M+=2){
 const lo=[],hi=[];
 for(let i=0;i<=M-4*H;i++)if(v[i]<=M)(i<=1000?lo:hi).push(i);
 if(!hi.length){if(lo.at(-1)*(q-1)>=M)throw Error('missing high');continue;}
 const A=lo.at(-1), L=hi[0],h=hi.at(-1);
 if(2*L-(M-4*H)<=A)throw Error("closure");
 for(let u=2;u<=q;u*=2){
 const b=u-1,N=q*(q/u-1);
 const xlo=Math.max(0,M-b*h),xhi=Math.min(M-b*L,A*(q-u));if(xhi<xlo)continue;
 const p=m=>BigInt(2*m*(q-2*m)*(q-u)),S=x=>{const k=Math.floor(2*x/N);return k*(2*x-N*(k+1)/2);};
 const ok=x=>{const c=4n*BigInt(q)*BigInt(b*x-S(x))-BigInt(b)*p(L);return h===L?c:BigInt(h-L)*c-(p(h)-p(L))*BigInt(M-x-b*L);};
 const mx=(x,y)=>x>y?x:y;let best=mx(ok(xlo),ok(xhi));for(let i=Math.ceil(2*xlo/N);N*i/2<xhi;i++)best=mx(best,ok(N*i/2));
 if(best>=0n){survivors.push(M);constraints[u]=(constraints[u]??0)+1;}
 }
}
console.log({opt,B,first:survivors[0],last:survivors.at(-1),n:survivors.length,constraints});
```

It prints first 16768582, last 16769024, n 222, with all 222 surviving relaxed tests using u=1024. They are not asserted to be attainable. The replay directly implements Shannon's clique table followed by the coupled inequality above.
