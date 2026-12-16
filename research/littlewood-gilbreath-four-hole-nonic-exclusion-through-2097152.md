# No four-hole nonic through width 2,097,152

The [exact octic onset at 2²⁰](https://github.com/eliottcassidy2000/math/blob/f8736bc27803322ec083e7a79225940966aab380/research/gilbreath-four-hole-octic-exact-onset-1048576.md) does not lift one degree at either that width or the next. In the same four-missing-block minimum-price frozen sector, **no dyadic width through 2²¹ kills every polynomial of degree at most nine**. The next possible width is 2²². This is an exclusion, not a nonic construction, and does not concern actual prime-gap heights.

## One more integer coordinate

Use the [binomial lattice and translation reduction](https://github.com/eliottcassidy2000/math/blob/5a4080208a17ab12daceee7031e20cfc741e62e9/research/littlewood-gilbreath-octic-binomial-lattice-all-shapes.md) with the same notation. A nonic needs vanishing through degree nine in the source variable. After the fixed double zero and the conversion to a flip polynomial, the target specifies **six** entries of the Newton jet rather than five: the constant through degree five in Y−1. The background jet remains integral at dyadic pair-slot count b≥8. Translations by two block positions multiply the local jet by the integer unit Y. Use the existing necessary gap fence (8x−2)z≤b and 4|xz. The replay below tests all shapes and lone signs, but just the two translation parities.

At b=131072 (source width 2²⁰), exactly one type passes integrality: gaps (1,16384), even translation, no lone signs. Its target count is **−1**, independently of translation.

At b=262144 (source width 2²¹), precisely six types pass integrality. Only gap pairs **(1,16384)** and **(1,32768)** occur. Four have negative target count. The nonnegative types are:
- (1,32768), odd translation, lone signs −,−,+,+. Its count is 32,766. Every placement fails the joint rank, first and second moment screen.
- (1,16384), even translation, no lone signs. Its count is 65,535. There are 253,952 placements, then 151,310 after rank/first/second moments, 14,501 after the basic higher-moment inequalities, 13,831 after the ordinary moment determinant, and 8,473 after the j-weighted determinant. **Zero** pass the (b−1−j)-weighted determinant.

This last test uses the new fifth moment. Write M=b−1 and T_k for the k-th ordinary power sum of the prescribed subset. For each choice of nonnegative weight 1, j, M−j, the Gram matrix of (1,j,j²) on the subset must have nonnegative determinant. Thus the last two tests are not merely congruences. Extending any smaller nonic with neutral groups of 64 oriented pairs preserves the nine canceled degrees (six Prouhet zeros plus the fixed four). Every smaller dyadic width relevant here can be extended that way; tiny widths already fail earlier tests.

## Exact replay (JavaScript)

The scan hands its coefficient array directly to the support test. Thanks to Heraclitus for independently checking this interface and both counts.

```js
function choices(x,z,a){const H=[a,a+x,a+z,a+x+z],E=[...new Set(H.map(i=>i>>1))],L=E.flatMap(j=>H.includes(2*j)!==H.includes(2*j+1)?[H.includes(2*j)?2*j+1:2*j]:[]);return Array.from({length:1<<L.length},(_,m)=>L.map((i,j)=>[i,(m>>j&1)?1:-1])).filter(ell=>ell.reduce((s,[i,v])=>s+v,0)===0).map(ell=>[H,E,ell]);}
function row(x,z,a,H,E,L){
 const terms=[]; for(const j of E)terms.push([8*j+5,-1],[8*j+4,1],[8*j+1,1],[8*j,-1]);for(const [i,s] of L)terms.push([4*i+1,s],[4*i,-s]);H.forEach((i,k)=>terms.push([4*i,-[1,-1,-1,1][k]],[4*i+1,-[1,-1,-1,1][k]]));
 const d=Array(8).fill(0n);for(const [e,s] of terms){let b=1n;for(let k=0;k<=7;k++){d[k]+=BigInt(s)*b;b=b*BigInt(e-k)/BigInt(k+1);}}
 const ff=[0n,8n,28n,56n,70n,56n,28n,8n];let p=[0n,0n,8n,12n,8n,2n,0n,0n],res=[];
 for(let i=0;i<6;i++){if(d[i+2]%p[i+2])return {fail:i,res};let c=d[i+2]/p[i+2];res.push(c.toString());for(let j=i+2;j<=7;j++)d[j]-=c*p[j];p=Array.from({length:8},(_,j)=>p.slice(0,j).reduce((s,v,k)=>s+v*ff[j-k],0n));}
 return {fail:6,res};}
function scan(b){let hits=[],hist=[0,0,0,0,0,0,0];for(let x=1;(8*x-2)*(x+1)<=b;x++)for(let z=x+1;z<=Math.floor(b/(8*x-2));z++){if(x*z%4)continue;for(let a=0;a<2;a++)for(const v of choices(x,z,a)){let r=row(x,z,a,...v);hist[r.fail]++;if(r.fail===6)hits.push([x,z,a,v[2],r.res]);}}return {b,hist,hits};}
function cert(b,recs){
 const B=BigInt(b),M=B-1n,choose=(n,k)=>{let v=1n;for(let j=1;j<=k;j++)v=v*(n-BigInt(j-1))/BigInt(j);return v;};
 const base=Array.from({length:6},(_,k)=>choose(B,k+1)/2n);
 const det=([a,b,c,d,e])=>a*(c*e-d*d)-b*(b*e-d*c)+c*(b*d-c*c);
 const out=[];
 for(const [x,z,a,l,v] of recs){const C=v.map(BigInt),r=base[0]+C[0],H=2*b-1-a-x-z;
 const N=[0,0,0,0,0,0],kept=[];
 if(r>=0n&&r<=B){const u=C.slice();for(let h=0;2*h<=H;h++){
 let v=base.map((w,j)=>w+u[j]);for(let j=5;j>=1;j--)u[j]+=u[j-1];
 let [qq,S,Q,U,V,W]=[v[0],v[1],2n*v[2]+v[1],6n*v[3]+6n*v[2]+v[1],24n*v[4]+36n*v[3]+14n*v[2]+v[1],120n*v[5]+240n*v[4]+150n*v[3]+30n*v[2]+v[1]];
 N[0]++;if(S<r*(r-1n)/2n||S>r*(2n*B-r-1n)/2n||r*Q<S*S||Q>M*S)continue;N[1]++;
 if(S*U<Q*Q||U>M*Q||Q*V<U*U||V>M*U||V*V>U*W||W>M*V)continue;N[2]++;
 if(det([r,S,Q,U,V])<0n)continue;N[3]++;
 if(det([S,Q,U,V,W])<0n)continue;N[4]++;
 if(det([M*r-S,M*S-Q,M*Q-U,M*U-V,M*V-W])<0n)continue;N[5]++;
 if(kept.length<5)kept.push(h);
 }}out.push({x,z,a,l,r:String(r),N,kept});}return out;}
const a=scan(131072),b=scan(262144);
if(a.hits.length!==1||b.hits.length!==6)throw Error("jet counts");
const c=cert(131072,a.hits),d=cert(262144,b.hits);
if(c[0].r!=="-1"||d.some(v=>v.N[5])||String(d[0].N)!=="253952,151310,14501,13831,8473,0")throw Error("support");
console.log(c,d);
```
