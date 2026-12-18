# Zero-aware Pell skip bound and an all-precision lift for the width-86 screen

Continue the [square-coordinate quotient](https://github.com/eliottcassidy2000/abstract-structures/blob/f8c4c1f6f2d8702a4a51787c081c5ccf67844f43/abstract-concepts/collatz-pell-square-coordinate-odd-coset-genus-drop.md). For a compatible exponent class \(e\equiv e_0\bmod M\), retain the count notation \(N=p-(6|p)\), \(D=[T(\mathbb F_p):H^2]\), and \(g=D-1\) for even \(D\), \(g=D\) for odd \(D\). Assume \(\alpha\beta(6\beta+5\alpha)\not\equiv0\bmod p\). The row tests \(F(e)=\alpha v(e)^2+\beta\).

**Result.** The weaker numerical condition
\[
N>2g\sqrt p+b,\qquad b=2\,1_{\{6\text{ square mod }p,\ D\text{ even}\}},
\]
already ensures a square, allowing zero, in the compatible class. It upgrades to a square of a \(p\)-adic integer for every finite precision as an existential statement about the exponent if \(p\nmid M\) and the Pell generator's order grows on passing to \(p^2\). The old exclusion based on a global exponent compatibility condition is separate. In the conservative row bank through 30000 this raises the certification count from **2686 to 2697** out of 3242. In fact the eleven new rows all admit **nonzero** squares on every conservative coset, proved independently by the small explicit character-hit audit below. Both 8191 and 17443 are retained, and the degeneracies including the large-factor veto rows are never silently skipped.

## Why zeros no longer cost \(2D\)

Let \(S=\sum_{w\in T(\mathbb F_p)}\chi(F(w^D))\) in the quotient chart, with \(\chi(0)=0\), and let \(Z\) count the zeros there. The preceding curve calculation gives \(S\ge-2g\sqrt p-b\). The count of square **values of the test per point**, including zero, is \((N+S+Z)/2\), rather than \((N+S-Z)/2\). A sharper coefficient-dependent boundary correction is available in the split even-degree case: replace \(b\) by \(2\chi(\alpha/6)\). Indeed the two unramified boundary fibers have square-class coefficients \(\alpha\eta^2/24\) and \(\alpha\bar\eta^2/24\), so subtracting their excess above one point removes precisely \(2\chi(\alpha/6)\) from the projective character sum. The conservative bank uses the worst sign.

## How a zero lifts, and where this can fail

Let \(\epsilon=5+2\sqrt6\), \(o=\operatorname{ord}_{p}(\epsilon)\), and \(L=\operatorname{lcm}(M,o)\). Starting at any representative \(e_*\) of the chosen local root, \(e_*+Lj\) keeps both the allowed class and the same torus point modulo \(p\). Write
\[
\epsilon^L\equiv1+p d\sqrt6\bmod p^2.
\]
There is no scalar first-order term by the norm-one identity. When \(p\nmid M\), \(d\ne0\) is exactly the order-growth test for \(\epsilon^o\) modulo \(p^2\), since \(o\mid p\pm1\). At a zero of the nondegenerate row, both \(u\) and \(v\) are units modulo \(p\): otherwise \(\beta=0\) or \(6\beta+5\alpha=0\) modulo \(p\). The slope at the first lifted digit is the unit \(2\alpha d\,uv\), because
\[
F(e_*+Lj)\equiv F(e_*)+2p\alpha d\,u(e_*)v(e_*)j\bmod p^2.
\]
For every \(a\ge1\), raising \(\epsilon^L\) to \(p^{a-1}\) keeps the same leading \(d\) at depth \(p^a\). Therefore at each further digit the same unit gives a unique correction digit in the exponent to make \(F=0\) at the next precision. In a nonzero-square branch the ordinary [simple-root Hensel lemma](https://stacks.math.columbia.edu/tag/04GM) already guarantees a square root at all precisions without changing the exponent. This does not say that any one finite exponent supplied by a different prime's row will work; the sharpened check still applies only after intersecting the compatibility class one is actually using.

For singular zero branches, finite precision can remove a mod-\(p\) survivor. If \(v\equiv0\bmod p\), the beta-zero branch passes modulo \(p^2\) exactly when \(\beta\equiv0\bmod p^2\). If \(u\equiv0\bmod p\), use \(F=\alpha u^2/6+\beta+5\alpha/6\) and require \(6\beta+5\alpha\equiv0\bmod p^2\). If \(d=0\), every candidate lifting a fixed torus point has the same \(F\) modulo \(p^2\), so a mod-\(p\) zero alone does not suffice. These statements concern a named root class, not every class in the old orbit.

## Bank and nonzero-hit replay

There is no need to enumerate all coefficient pairs: divide by \(\alpha\) and let \(c=\beta/\alpha\). For each \(c\ne0,-5/6\), it suffices to encounter both signs of \(\chi(v^2+c)\) on each coset. In the eleven new rows, scanning distinct \(v^2\) in orbit order needs at most 25 addresses in any conservative coset, and achieves both signs in all cases.

~~~js
function clock(Pmax){
 const mul=([x,y],[z,t],p)=>[(x*z+6*y*t)%p,(x*t+y*z)%p];
 const pw=(e,p)=>{let b=[5,2],a=[1,0];for(;e;e>>=1,b=mul(b,b,p))if(e&1)a=mul(a,b,p);return a;};
 const test=(a,p)=>{let b=(p-1)/2,x=1;for(;b;b>>=1,a=a*a%p)if(b&1)x=x*a%p;return x===1;};
 const gcd=(a,b)=>b?gcd(b,a%b):a,ps=[]; for(let p=2;p<=Pmax;p++)if(!ps.some(q=>q*q<=p&&p%q===0))ps.push(p);
 const R=[];
 for(const p of ps){if(p<7)continue;const norm=p-(test(6,p)?1:-1);let o=norm;for(let q of ps){if(q>o)break;while(o%q===0&&pw(o/q,p).join()==="1,0")o/=q;}
 let gg=1;for(const q of [2,3,1523,1614721]){while(o%(gg*q)===0&&(q===2||q===3||gg%q!==0))gg*=q;}
 const idx=norm/o*gg, d=idx, left=BigInt(norm-4*d-2),eligible=left>0n&&left*left>BigInt(4*d-2)**2n*BigInt(p);
 R.push([p,norm,o,gg,d,eligible]);
 }return R;
}

const rows=clock(30000), digits=[], hits=[];
function cutoff([p,N,o,m,d],zero){
 const D=d*((N/d)%2===0?2:1),g=D%2?D:D-1;
 const b=N===p-1&&D%2===0?2:0;
 const L=BigInt(N-b-(zero?0:2*D));
 return L>0n&&L*L>BigInt(2*g)**2n*BigInt(p);
}
function pw(e,m){
 let a=[1n,0n],b=[5n,2n];
 const mul=([x,y],[u,v])=>[(x*u+6n*y*v)%m,(x*v+y*u)%m];
 for(;e;e>>=1n,b=mul(b,b))if(e&1n)a=mul(a,b);
 return a;
}
if(rows.length!==3242||rows.filter(x=>cutoff(x,false)).length!==2686||
 rows.filter(x=>cutoff(x,true)).length!==2697||
 rows.some(x=>[8191,17443].includes(x[0])&&cutoff(x,true)))throw Error("bank");
for(const row of rows.filter(x=>cutoff(x,true)&&!cutoff(x,false))){
 const [p,N,o,m]=row,P=BigInt(p),[a,b]=pw(BigInt(o),P*P);
 if(a!==1n||b%P||b===0n||[2,3,1523,1614721].includes(p))throw Error("lift");
 digits.push([p,o,a.toString(),Number(b/P)]);
 let sq=new Int8Array(p).fill(-1);sq[0]=0;
 for(let i=1;i<=(p-1)/2;i++)sq[i*i%p]=1;
 let u=1,v=1,t=[];
 for(let k=0;k<o;k++){t.push(v*v%p);[u,v]=[(5*u+12*v)%p,(2*u+5*v)%p];}
 let worst=0,left=0;
 for(let e=0;e<m;e++){
  let unseen=new Uint8Array(p);
  for(let c=1;c<p;c++)if((6*c+5)%p)unseen[c]=3;
  let rem=2*(p-2),sites=0;let used=new Set();
  for(let k=e;k<o&&rem>0;k+=m){
   const w=t[k];if(used.has(w))continue;used.add(w);sites++;
   for(let c=1;c<p;c++)if(unseen[c]){
    const sign=sq[(c+w)%p];if(!sign)continue;
    const bit=sign===1?1:2;
    if(unseen[c]&bit){unseen[c]^=bit;rem--;}
   }
  }
  left+=rem;worst=Math.max(worst,sites);
 }
 hits.push([p,worst,left]);
}
if(JSON.stringify(digits)!==JSON.stringify([[53,52,"1",29],[113,38,"1",105],[199,200,"1",82],[491,246,"1",124],[1171,1170,"1",211],[2137,1068,"1",6],[4931,2466,"1",44],[5003,1251,"1",4529],[11393,11394,"1",7631],[16063,16064,"1",7576],[20233,10116,"1",13749]])||
 JSON.stringify(hits)!==JSON.stringify([[53,7,0],[113,10,0],[199,11,0],[491,14,0],[1171,16,0],[2137,15,0],[4931,17,0],[5003,17,0],[11393,24,0],[16063,25,0],[20233,22,0]]))throw Error([digits,hits]);
~~~
