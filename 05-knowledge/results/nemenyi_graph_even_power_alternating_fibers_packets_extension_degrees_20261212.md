# Labeled tournament flip boards: all even-power fibers over F₂

Fix a reference tournament and encode each set of reversed comparisons by its symmetric zero-diagonal adjacency A. Given an alternating target G, this note counts all labeled A with A^h = G for **any even h**. It includes roots A that are not Eulerian. The new obstruction at nonzero eigenvalues is a finite-field extension degree: a five-label target has one square root and one fourth root but no sixth root. The older [square dictionary](nemenyi_tournament_graph_square_all_alternating_targets_primary_mark_20261212.md) is recovered at h = 2. This is a fixed-target counterpart to [Euler's arbitrary-power nilpotence law](https://github.com/eliottcassidy2000/math/commit/70ca4aaa6be845e84a78de235914239b4884c263), not just a count of the zero fiber.

## Remove the rank-one correction

Write h = 2v, and c for the all-ones vector. Since A^v is symmetric, diag(A^h) = A^v c. Thus Gc ≠ 0 immediately rules out a root.

* In even order put H = I + ccᵀ and S = HA. This is a bijection between physical alternating matrices A and H-self-adjoint S with H(-,S-) alternating. The inverse is A = S + cH(c,S-). Powers of S have alternating associated forms, so H(c,S^j c) = 0 for all j. With two rank-one insertions every term vanishes, and
  `A^j = S^j + Σ_{i+t=j, t≥1} S^i c H(c,S^t-)`.
  In particular A^v c = S^v c. If this vanishes then in the correction for j = 2v either i ≥ v or t ≥ v, so A^h = S^h. Thus use target T = G on the full H-space and impose the single mark c ∈ ker S^v. Here G is H-alternating because Gc = 0.
* In odd order split the dot-product space as the line of c and its symplectic orthogonal complement W. The physical alternating A has block form `[[0,d*],[d,S]]`, with d* the linear functional given by pairing with d and S an alternating self-adjoint operator on W. All d* S^i d are zero. Therefore A^v c = S^(v−1)d, and the W-to-W block of A^(2v) differs from S^(2v) by the terms S^i d d* S^j, i+j = 2v−2. Those all vanish if A^v c = 0; the off-diagonal blocks also vanish. Thus use T = G restricted to W. Every root S contributes 2^dim ker(S^(v−1)) physical roots, by the free choice of d in that kernel. In particular at h = 2 the only choice is d = 0.

These reductions explain why, at h > 2, restricting the physical root to Eulerian masks would undercount.

## Exact primary fiber formula

For target primary p of degree d, let b_j be its multiplicities of elementary divisors of length j. All are even by the paired-chain argument in the square note. Set q = 2^d. Write h = Dm, where D is the largest power of 2 dividing h and m is odd.

For p = X there is just the root primary f = X, with relative degree s_f = 1. Set B = h for this primary. For any nonzero primary p, use every distinct irreducible factor f of p(X^m), set s_f = deg(f)/d, and put B = D. A length-l root chain in factor f contributes s_f copies of the following packet of target chains:

    t = ceil(l/B),  r = l − B(t−1)
    r chains of length t, and B−r of length t−1 (omit length zero).

Choose nonnegative even multiplicities a_(f,l) to assemble exactly b_j. Sum over all these choices the contribution

    C_q(b) / ∏_f C_(q^s_f)(a_f)

times the nilpotent mark factor specified below. Multiply the sums over p. The paired-chain centralizer C is the explicit product in the square note.

Why this is the right packet: for nonzero α in the coefficient field of f, the nilpotent part of (α+N)^h is N^D times a unit, since the linear coefficient of the odd power m is nonzero. The successive ranks are those of N^D. The residue chains of N^D give the packet; restricting the coefficient field to the field of α^h gives s_f copies. The same residue argument for α = 0 uses N^h, not N^D. The distinct f form orthogonal primary factors for S. Their centralizers multiply, and each feasible root conjugacy class maps onto the target class, giving the ratio of centralizers.

**Only p = X is marked.** In odd order multiply its contribution by `2^(Σ_l a_l min(l,v−1))`. In even order let k be the first positive integer with c outside im(T^k). In an h-packet coming from one length-l chain, its bottom vector at index i, counted from 0 on the original chain, belongs to ker S^v precisely when i is among the last min(l,v) indices. These indices have distinct residues and their lengths are 1 + floor(i/h). Let z_j count the allowed bottom positions of length j over the whole root type. The mark multiplier is

    (2^z_k − 1) · 2^(Σ_{j>k} z_j)
    --------------------------------- .
    (2^b_k − 1) · 2^(Σ_{j>k} b_j)

As in the square case, the centralizer of T is transitive on kernel vectors whose shortest occupied bottom length is k: rotate each homogeneous block to one chain, then remove longer components by shears of the paired isotropic halves. Comparing the number of marks in the root kernel to the full mark orbit gives the fraction.

## Existence without enumerating roots or factoring large substituted polynomials

**Packet test.** For a half-multiplicity profile β_j = b_j/2 and packet size B, put `δ_j = (−Σ_{i>j} β_i) mod B`, in {0,...,B−1}. Existence is exactly β_j ≥ δ_j at each j. Indeed every packet with some entries above j is full and can only take its missing entries at j; its total demand there is congruent to δ_j mod B. Conversely greedily fill packets from the top down, packing as many pure groups of size B as possible before leaving just one open group. Its demand at the next level is the least legal residue. Leftover entries at length one can form a final shortened packet. A nilpotent even-order mark is handled by first removing one packet with an allowed bottom of length k and then applying this test to the remaining half-multiplicities: try the lengths h(k−1)+1 through h(k+1), discarding any whose marked contribution is zero. These are all possibilities, because the two lengths in a packet are consecutive.

**Nonzero primary.** Let w be the multiplicative order of a root α of p in F_q. Define

    s0 = ∏_(ℓ | gcd(m,w)) ℓ^max(0, v_ℓ(m) + v_ℓ(w) − v_ℓ(q−1)),

over primes ℓ. Require s0 to divide every β_j, then run the packet test on β/s0 with B = D. To prove this, taking a D-th root is an automorphism of every finite field involved. An m-th root of the resulting element of order w exists in F_(q^s) precisely if w divides (q^s−1)/gcd(m,q^s−1), by cyclicity. For each odd prime ℓ dividing both m and w, the valuation of q^s−1 is v_ℓ(q−1)+v_ℓ(s) (expand by the binomial theorem, first for the prime-to-ℓ part and then one factor of ℓ at a time). Primes outside that intersection impose no extra constraint. Thus precisely the multiples of s0 admit a root, and one is available with relative degree s0 itself. Every feasible packet assembly consequently descends to an assembly of the scaled multiplicities, and using just one degree-s0 factor lifts every such assembly. This argument is specific to existence; the full count still sums over the distinct f.

## Five labels already separate the two obstructions

Number coordinates starting at zero, with each matrix row written as a bitmask. The target rows [24,20,10,5,3] describe the labeled five-cycle. Its four-dimensional symplectic part has two copies of X²+X+1, each of length one. At h = 6 the root of order 3 needs an element of order 9, and the minimum relative extension degree is 3; the half-multiplicity is only 1. The exact fibers for h = 2,4,6,8,10,12 are respectively 1,1,0,1,1,0. The dimension obstruction comes from the odd factor of the exponent, not from the nilpotent packet size.

Verified by exhaustive enumeration of every physical adjacency and every Eulerian zero-diagonal target through seven labels, at each of those six exponents. The replay independently compares positivity of the full fiber sum with the short packet-and-degree decision test. This establishes a labeled finite-field tournament/matrix dictionary, not an absolute shtuka construction.

## Replay (Node.js)

```js

const pp=[2,3,7,11,13]; // all possible factors in paired dimension at most six
const parity=x=>{x^=x>>16;x^=x>>8;x^=x>>4;return 0x6996>>(x&15)&1;};
const apply=(A,x)=>A.reduce((z,row,i)=>z|(parity(row&x)<<i),0);
const mul=(A,B)=>A.map(x=>B.reduce((z,y,i)=>z^((x>>i&1)?y:0),0));
const unit=n=>Array.from({length:n},(_,i)=>1<<i);
function rank(B,n){const A=B.slice();let r=0;for(let j=0;j<n;j++){let i=r;while(i<A.length&&!(A[i]>>j&1))i++;if(i===A.length)continue;[A[i],A[r]]=[A[r],A[i]];for(let k=r+1;k<A.length;k++)if(A[k]>>j&1)A[k]^=A[r];r++;}return r;}
function poly(A,p){const I=unit(A.length);let a=I.map(()=>0);
 for(let i=31-Math.clz32(p);i>=0;i--){a=mul(a,A);if(p>>i&1)a=a.map((x,j)=>x^I[j]);}return a;}
function shapes(A,primes=pp){const n=A.length, ret=[];
 for(const p of primes){const d=31-Math.clz32(p),P=poly(A,p),nul=[0];let X=unit(n);
  for(let j=1;;j++){X=mul(X,P);nul[j]=n-rank(X,n);if(nul[j]===nul[j-1])break;}
  const b=[0];for(let j=1;j+1<nul.length;j++)b[j]=(2*nul[j]-nul[j-1]-nul[j+1])/d;
  if(b.length>1)ret.push({p,d,b,P});
 }if(ret.reduce((s,{b,d})=>s+b.reduce((z,m,j)=>z+m*j*d,0),0)!==n)throw Error('need primary factors');
 return ret;
}
const pw=(d,k)=>1n<<BigInt(d*k);
function cent(a,d){let e=0,o=1n;
 for(let j=1;j<a.length;j++){const m=a[j];if(m%2)throw Error('unpaired');
  e+=m*j+j*m*(m-1)/2-m*(m+1)/2+m*m/4;
  for(let i=1;i<j;i++)e+=i*m*a[i];
  for(let i=1;i<=m/2;i++)o*=pw(d,2*i)-1n;
 }return o*pw(d,e);
}

function ways(b,q,D,m,factors,odd,k){
 const L=b.length-1;
 const d=31-Math.clz32(q);
 const C=cent(b,d), isZero=q===2, h=D*m;
 if(isZero)D=h;

 const fs=factors[q]||[], N=b.reduce((s,a,j)=>s+a*j,0);
 const rem=b.slice();
 let out=0n;
 function search(f,den,z,oddLift){
  if(f===fs.length){if(rem.some(Boolean))return;
   let num=C*oddLift;
   if(k){num*=pw(1,z[k])-1n;den*=pw(1,b[k])-1n;
    for(let j=k+1;j<=L;j++){num*=pw(1,z[j]);den*=pw(1,b[j]);}
   }
   if(num%den)throw Error('fraction');out+=num/den;return;
  }
  const s=fs[f],a=Array(Math.floor(N/(2*s))+1).fill(0);
  function fill(l){
   if(!l){let zz=z, ww=oddLift;
    if(isZero){
     zz=Array(L+1).fill(0);let free=0;
     for(let l=1;l<a.length;l++){
      free+=a[l]*Math.min(l,h/2-1);
      // One bottom per nonempty residue chain. The bottom index is i.
      for(let i=Math.max(0,l-Math.min(h/2,D));i<l;i++){
       const j=1+Math.floor(i/D);
       if(j<=L)zz[j]+=a[l];
      }
     }if(odd)ww=pw(1,free);
    }
    search(f+1,den*cent(a,d*s),zz,ww);return;
   }
   let t=1+Math.floor((l-1)/D),r=l-D*(t-1);
   const U=2*s*r,V=t>1?2*s*(D-r):0;
   for(let cnt=0;cnt*U<=(rem[t]||0)&&(!V||cnt*V<=rem[t-1]);cnt++){
    a[l]=2*cnt;if(t<=L)rem[t]-=cnt*U;if(V&&t-1<=L)rem[t-1]-=cnt*V;
    fill(l-1);
    if(t<=L)rem[t]+=cnt*U;if(V&&t-1<=L)rem[t-1]+=cnt*V;
   }
  }fill(a.length-1);
 }
 search(0,1n,null,1n);return out;
}
function polymul(a,b,f){let x=0;const bit=1<<(31-Math.clz32(f));
 while(b){if(b&1)x^=a;b>>=1;a<<=1;if(a&bit)a^=f;}return x;}
function elemPow(a,h,f){let x=1;while(h){if(h&1)x=polymul(x,a,f);h>>=1;a=polymul(a,a,f);}return x;}
function factorMap(h){
 const o={};
 for(const f of pp){
  const y=elemPow(f===2?0:f===3?1:2,h,f);
  for(const q of pp){
   let z=0;for(let i=31-Math.clz32(q);i>=0;i--)z=polymul(z,y,f)^(q>>i&1);
   if(!z){(o[q]??=[]).push((31-Math.clz32(f))/(31-Math.clz32(q)));break;}
  }
 }return o;
}
const exps=[2,4,6,8,10,12], maps=exps.map(factorMap);

function packetTest(beta,D){
 let tail=0;
 for(let j=beta.length-1;j>=1;j--){
  if(beta[j]<(D-tail%D)%D)return false;tail+=beta[j];
 }return true;
}
function markedTest(beta,h,k){
 if(!k)return packetTest(beta,h);
 for(let l=h*(k-1)+1;l<=h*(k+1);l++){
  const t=1+Math.floor((l-1)/h),r=l-h*(t-1);
  let ok=false;
  for(let i=Math.max(0,l-h/2);i<l;i++)if(1+Math.floor(i/h)===k)ok=true;
  if(!ok)continue;
  const b=beta.slice();
  if(r>(b[t]||0)||t>1&&h-r>(b[t-1]||0))continue;
  b[t]-=r;if(t>1)b[t-1]-=h-r;
  if(packetTest(b,h))return true;
 }return false;
}
function v(a,p){let e=0;while(a%p===0){a/=p;e++;}return e;}
function primaryTest(p,b,D,m,k){
 const beta=b.map(x=>x/2);
 if(p===2)return markedTest(beta,D*m,k);
 const d=31-Math.clz32(p),q=2**d,a=p===3?1:2;
 let ord=1;while(elemPow(a,ord,p)!==1)ord++;
 let s=1;
 for(let ell=3;ell<=m;ell+=2){
  if(m%ell||ord%ell)continue;
  if(Array.from({length:Math.floor(Math.sqrt(ell))-1},(_,i)=>i+2).some(t=>ell%t===0))continue;
  s*=ell**Math.max(0,v(m,ell)+v(ord,ell)-v(q-1,ell));
 }
 return beta.every(x=>!(x%s))&&packetTest(beta.map(x=>x/s),D);
}
function num(A){
 const n=A.length,c=(1<<n)-1,odd=n%2;
 if(A.some(x=>parity(x)))return exps.map(()=>0n);
 const X=odd?A.slice(0,-1).map(x=>(x^(x>>(n-1)&1?c:0))&(c>>1)):A;
 const ss=shapes(X);
 let k=0;
 if(!odd){let M=unit(n);do{M=mul(M,A);k++;}while(rank([...M,c],n)===rank(M,n));}
 return exps.map((h,i)=>{let D=h&-h,m=h/D;
  const z=ss.reduce((out,{p,b})=>out*ways(b,p,D,m,maps[i],odd,p===2?k:0),1n);
  if((z>0n)!==ss.every(({p,b})=>primaryTest(p,b,D,m,p===2?k:0)))throw Error('existence');return z;});
}
function census(n){
 const edges=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)edges.push([i,j]);
 const A=Array(n).fill(0), targets=[], counts=new Map(), diag=A=>A.some((x,i)=>x>>i&1);
 const key=A=>A.reduce((z,x)=>z*2**n+x,0);
 for(let m=0;m<2**edges.length;m++){
  if(m){const [i,j]=edges[31-Math.clz32(m&-m)];A[i]^=1<<j;A[j]^=1<<i;}
  const z=Array(exps.length).fill(0);if(!A.some(x=>parity(x)))targets.push(A.slice());
  let G=mul(A,A),B=G;
  for(let i=0;i<exps.length;i++,G=mul(G,B))if(!diag(G)){
   const g=key(G),s=counts.get(g)||z.slice();s[i]++;counts.set(g,s);
  }
 }
 for(const A of targets){const p=num(A),q=counts.get(key(A))||exps.map(()=>0);
  if(p.some((x,i)=>x!==BigInt(q[i])))throw Error(JSON.stringify({n,A,p:p.map(String),q}));
 }
 let witness=n===5?targets.find(A=>{const p=num(A);return p[0]>0n&&p[2]===0n;}):null;
 return {n,targets:targets.length,zero:num(Array(n).fill(0)).map(String),witness,witnessCounts:witness&&num(witness).map(String)};
}
for(let n=1;n<=7;n++)console.log(census(n));

```
