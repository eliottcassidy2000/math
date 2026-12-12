
# Counting marked symplectic square roots on the kernel of the nilpotent part

[The arbitrary labeled graph-square reduction](https://github.com/eliottcassidy2000/math/commit/3fa7acdc1fcb05defde05119d2957fd7156e088b) asks for an alternating symplectic root S of the corrected target U with one prescribed arrow S p=t. Its semisimple criterion is extended here to **arbitrary primary exponents in U**, when the two marks on each primary lie in the kernel of its nilpotent part. In algebra terms, this kernel is the socle. Outside that marked sector this note makes no general square-root claim.

On one primary take the coefficient field K of size Q, with U=λ+N and N nilpotent. One may obtain λ by applying an iterate of the appropriate field Frobenius to U, large enough to kill N. The trace pairing transfers the symplectic form to K; alternation transfers since every element of K is a square. The root must commute with U, so subtract the scalar square root of λ and put z=t−√λ p. The problem becomes

    T²=N,  T p=z,  T symplectic alternating.

Assume p,z∈ker N. Counts multiply across primaries.

## The exact information kept by the socle

Write b_L for the actual (even) number of N-chains of length L. Put K_L=ker N ∩ im N^(L−1), H_L=Σ_(j≥L) b_j. Say a nonzero vector has grade L if it lies in K_L but not K_(L+1). On grade L use the alternating form

    B_L([x],[y]) = B(x̃,y), where N^(L−1) x̃=x.

The expression is well-defined modulo K_(L+1) and gives the hyperbolic form on the tails of the equal-length paired chains.

The action of the symplectic centralizer of N on K_1 is exactly the filtration-preserving group acting symplectically on each grade. To see the nontrivial inclusion, split into paired length modules R_i=K[t]/t^i. Between lengths i<j a rank-one desired map of leading tails lifts to F:R_i^b_i→R_j^b_j of the form t^(j−i) w⟨u,−⟩. Its adjoint uses reduction modulo t^i. Since u and w have alternating self-pairing, F*F=FF*=0. Therefore (x,y)→(x+F*y,y+Fx) is a commuting isometry, and on the socle it makes exactly the desired one-way tail shear, as F* kills the longer tail. Rank-one shears generate arbitrary upper block additions. Constant symplectic changes on each length lift the desired diagonal grade changes.

It follows that single nonzero marks of grade L form one orbit of size (Q^b_L−1)Q^H_(L+1). Ordered nonzero marks of distinct grades L<H form one orbit of size

    O_LH=(Q^b_L−1)(Q^b_H−1) Q^(H_(L+1)+H_(H+1)).

When both have grade L and independent isotropic leading vectors they have one orbit of size

    O_LL=(Q^b_L−1)(Q^(b_L−1)−Q) Q^(2 H_(L+1)).

Indeed clear the higher tails by the shears, and extend the remaining leading vector(s) to hyperbolic bases. In the equal-grade case independence lets the same shear clear both tails. These are precisely the nonzero pair types a square root can produce: T preserves the filtration; on each grade T²=0 and B_L(x,Tx)=0 (use the alternation of T^(2L−1) on a lift). Thus a nonzero leading output cannot be a nonzero scalar multiple of its leading input. Reject descending grades, nonisotropic or dependent equal-grade leading vectors, and p=0≠z.

## Count every surviving pair type

Run over even chain multiplicities a_j for T. One candidate is allowed exactly if

    b_L=a_(2L−1)+2a_(2L)+a_(2L+1)   for every L.

For this candidate take one canonical T₀, with N₀=T₀², and let W(a) be |Centralizer_Sp(N₀)| / |Centralizer_Sp(T₀)|, computed from the [paired-chain formula](https://github.com/eliottcassidy2000/math/commit/a0af08c7ef6b082392e7a041cf7a0b85127eb4e8) with field size Q. The unmarked roots of this type are a single orbit under the centralizer of N.

On ker N₀, each T₀-chain of length j contributes its last vector, of grade ceil(j/2) and with zero image. When j≥2, it also contributes its penultimate vector, of grade floor(j/2), mapped to the last vector. List these basis entries with labels (source grade, image grade), using image grade zero for a zero image. This list is completely determined by a.

* If p=z=0, use the weight W(a) unmodified.
* If p≠0 has grade L and z=0, the numerator is Q^u_L−Q^u_(L+1), where u_L counts entries of source grade ≥L and image grade zero. Divide by the single-mark orbit size and multiply by W(a).
* For p,z nonzero at grades L,H in an allowed orbit above, let f(L,H) count entries of source grade ≥L and image grade either zero or ≥H. Since all nonzero image basis entries are distinct, the numerator is exactly
  Q^f(L,H)−Q^f(L+1,H)−Q^f(L,H+1)+Q^f(L+1,H+1).
  Divide by O_LH (or O_LL) and multiply by W(a).

This is orbit double counting of (x,T₀x) in the given physical ordered pair orbit. All terms are nonnegative integers after multiplication by W(a); positivity of their sum is the marked existence test. The formula does not replace physical labels by abstract choices: the grade and grade pairing are read from the *specified* p,z in the target.

For example, over F₂ let N have two length-two and two length-one chains. It has 12 unmarked roots of the only allowed type, two length-three chains. Every specified grade-one to grade-two nonzero arrow admits exactly four roots, whereas no such input is killed. A grade-two input is killed by all twelve. This is a nonsemisimple corrected target, even though the marks are on its kernel.

## Replay

The script groups every nilpotent alternating symplectic square root in dimensions 2, 4, 6 over F₂, then compares every socle pair for each realized target with the formula: 84,736 pairs at dimension six, 80,640 of them on nonzero nilpotent targets. In particular 11,340 ordered pairs there have nonzero input and output and at least one root.

```js

const I=n=>Array.from({length:n},(_,i)=>1<<i);
function ap(A,x){let z=0;for(let i=0;i<A.length;i++)if(x>>i&1)z^=A[i];return z;}
function mul(A,B){return B.map(x=>ap(A,x));}
function rk(A){const p=new Map;for(let v of A)while(v){const l=v&-v;if(!p.has(l)){p.set(l,v);break}v^=p.get(l);}return p.size;}
function dot(x,y){let v=x&y,p=0;while(v){v&=v-1;p^=1;}return p;}
function qpow(x){return 1n<<BigInt(x)}
function csp(a){
 let D=0,L=0,F=0,G=1n;
 for(let j=1;j<a.length;j++){let m=a[j]||0;D+=m*j;L+=j*m*(m-1)/2;F+=m*(m+1)/2;G*=qpow((m/2)**2);
 for(let h=1;h<=m/2;h++)G*=qpow(2*h)-1n;
 for(let h=1;h<j;h++)L+=m*(a[h]||0)*h;}
 return qpow(D+L-F)*G;
}
function rootShapes(b,n){
 const result=[];
 function gen(r,a,min){
  if(r){for(let j=min;j<=r;j++){a[j]=(a[j]||0)+2;gen(r-j,a,j);a[j]-=2;}return;}
  const v=Array(n+2).fill(0), arr=[];
  for(let j=1;j<a.length;j++){const m=a[j]||0,L=(j+1)>>1,H=j>>1;v[L]+=m;if(H>0)v[H]+=m;
    for(let k=0;k<m;k++){arr.push([L,0]);if(H)arr.push([H,L]);}}
  if(v.every((x,i)=>x===(b[i]||0)))result.push({arr,W:csp(b)/csp(a)});
 }
 gen(n/2,[],1);
 return result;
}
function formula(n,N,J){
 const pw=[I(n)];let rr=[n],b=[0];
 for(let k=1;k<=n+1;k++){pw.push(mul(N,pw[k-1]));rr.push(rk(pw[k]));}
 for(let k=1;k<=n;k++)b[k]=rr[k-1]-2*rr[k]+rr[k+1];
 const rs=rootShapes(b,n), up=L=>b.slice(L).reduce((x,y)=>x+y,0);
 const small=(1<<n)-1,max=1<<n,K=Array.from({length:max},(_,i)=>i).filter(v=>!ap(N,v));
 const log=new Map;
 for(const x of K){if(!x)continue;for(let k=n;k>=1;k--)if(rk([...pw[k-1],x])===rr[k-1]){log.set(x,k);break;}}
 function how(p,z){
  if(!p)return z?0n:rs.reduce((a,r)=>a+r.W,0n);
  if(p===z)return 0n;
  const L=log.get(p),H=log.get(z)||0;
  if(H&&H<L)return 0n;
  let den=(qpow(b[L])-1n)*qpow(up(L+1));
  if(H>L)den*=(qpow(b[H])-1n)*qpow(up(H+1));
  if(H===L){
   const x=Array.from({length:max},(_,i)=>i).find(x=>ap(pw[L-1],x)===p);
   if(rk([...pw[L],p^z])===rr[L]||dot(x,ap(J,z)))return 0n;
   den*=(qpow(b[L]-1)-2n)*qpow(up(L+1));
   if(!den)return 0n;
  }
  let ans=0n;
  for(const r of rs){
    const f=(L,H)=>qpow(r.arr.filter(([i,j])=>i>=L&&(!j||j>=H)).length);
    let v;
    if(!H){const a=L=>qpow(r.arr.filter(([i,j])=>i>=L&&!j).length);v=a(L)-a(L+1);}
    else v=f(L,H)-f(L+1,H)-f(L,H+1)+f(L+1,H+1);
    if((r.W*v)%den)throw Error("fraction");
    ans+=(r.W*v)/den;
  }
  return ans;
 }
 return {how,K};
}
function replay(n){
 const J=I(n).map((_,i)=>1<<(i^1)),E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const M=new Map, max=1<<n;
 for(let z=0;z<1<<E.length;z++){
  const H=I(n).map(()=>0);E.forEach(([i,j],k)=>{if(z>>k&1){H[i]|=1<<j;H[j]|=1<<i;}});
  const T=mul(J,H);let p=I(n);for(let i=0;i<n;i++)p=mul(T,p);if(p.some(Boolean))continue;
  const N=mul(T,T),key=N.join();
  if(!M.has(key))M.set(key,{N,C:new Uint16Array(max*max)});
  const C=M.get(key).C;
  for(let p=0;p<max;p++)if(!ap(N,p))C[p*max+ap(T,p)]++;
 }
 let cases=0, non=0,yes=0;
 for(const {N,C} of M.values()){const {how,K}=formula(n,N,J);for(const p of K)for(const z of K){
  if(how(p,z)!==BigInt(C[p*max+z]))throw Error([n,N,p,z,String(how(p,z)),C[p*max+z]]);
  cases++;if(N.some(Boolean)){non++;if(p&&z&&C[p*max+z])yes++;}
 }}
 return [n,M.size,cases,non,yes];
}
console.log([2,4,6].map(replay));

```
