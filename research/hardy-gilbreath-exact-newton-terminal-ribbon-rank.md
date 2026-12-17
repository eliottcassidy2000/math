# Exact Newton rank veto for the Gilbreath terminal ribbon

This is a rejection test for the anchored candidate terminal route, not a proof about every consecutive-prime continuation. It combines the [stride-two row labels](https://github.com/eliottcassidy2000/math/blob/e9b72077269fd81d6972a158a510d145484bd1e6/research/gilbreath-prime2-stride-two-endpoint-rank-pricing.md), the [low carry formula](https://github.com/eliottcassidy2000/math/blob/5374f014ddfdc011af898afc291cb170dc0b41cf/research/gilbreath-prime2-ternary-endpoint-low-carry-pricing.md), and the [high–low Hall screen](https://github.com/eliottcassidy2000/math/blob/635339df1f919af69c2e202321e895950e9df606/research/gilbreath-prime2-high-low-hall-rank-test.md). It retains the coefficients, so passing the support matching test no longer suffices.

## Straight gaps need not be dyadic to save rank

Work over F₂, with Q=1+z+z² and A_D(u)=[z^D](1+z)^u/Q. Write x=P·stride·q+v on a width-P dyadic ribbon, D=Pj+r and c=Pc₁+c₀ by Euclidean division. Set h=stride·q+c₁, e=floor((v+c₀)/P) and ℓ=v+c₀−Pe. The [shared-carry split](https://github.com/eliottcassidy2000/math/blob/c656547f845c3d4a289b1b3b4849fb519bb5e091/research/gilbreath-prime2-sharp-six-rank-ternary-packet-carry-cancellation.md) places the remainder in a common column-address space T of dimension two for P≥2. The exceptional column-address vectors on the row factors binom(h,j), binom(h,j−1) are

    F₀(v)=A_r(ℓ),
    F₁(v)=e [z^r] quo((1+z)^ℓ,Q).

For the second identity, divide (1+z)^ℓ by Q first. After multiplying its remainder by z^(Pj), the polynomial quotient of that lifted remainder has degree <Pj, so its z^D coefficient vanishes. The low carry is identically zero iff c₀≤r+2: on carried columns ℓ runs from 0 through c₀−1, and at ℓ=r+2 the quotient is monic of degree r.

Thus both exceptional vectors depend only on (c mod P,D mod P). The [straight-gap identity](https://github.com/eliottcassidy2000/math/blob/d784bc7a2fd4a0a6f7964d08508cb0affc874410/research/gilbreath-prime2-dyadic-straight-gaps-merge-turn-packet-endpoints.md) matches endpoints whose degrees differ by the gap g, with offsets differing by g or zero. Whenever P divides g, the two endpoints can share a pair of exceptional directions. This applies at P=8192 to 24,576 or 40,960 straight missing ages. It is a rank merger, not an identity replacing the two coefficients with one. Prefer the exact merger for a dyadic gap. Distinct gaps use distinct endpoint occurrences; if B* chains remain after both types of merge among C clusters, the free contribution has rank at most 2+2(C+B*). The same calibration forces C+B*≥1967. Equal low digits can also recur at disconnected endpoints.

## Exact projected rank modulo T

After the stride-two Lucas expansion and K forward differences, write the exceptional contribution as a sum of terms binom(q+s,t) V, where V is a packed low-column vector and t already has K subtracted. Discard negative t. On the actual row interval q=q₀+i, 0≤i<n, Vandermonde gives the exact reduction

    N_k = XOR over terms of binom(q₀+s,t−k) V,    0≤k<n.

The passage from the N_k to evaluated rows uses the lower triangular matrix binom(i,k) with unit diagonal. Hence the *exact* projected free rank in the quotient by T is rank({N_k} ∪ T)−dim(T), where T denotes any basis in the rank computation. Signed upper addresses work with generalized binomials. This handles true row-label dependencies, shared low vectors, and cancellation, not just distinct labels. No full difference triangle is needed. The actual prime ribbon retains rank at least 6144 after the stated projection, while exterior and costly terms cost at most 2209 and T costs at most two. Thus a candidate must have quotient rank at least 3933. Passing is not evidence that its path occurs.

## Strict example versus a support matching

Use P=16, x=32q+v and q=−4,…,19. The nondyadic straight-gap form A_70(x−1)+A_150(x+79) has gap 80=5P. The three nonzero stride-two labels (s,t)=(−1,2),(−1,1),(2,4) carry masks 0xb7b7, 0xda00, 0xda00, respectively (column v is bit v). Their low Newton supports are {0,3,6}, {9,12,15}, {9,12,15}. Even the exact coefficient support graph has a size-three matching, e.g. to 0,9,12. But its two latter vectors coincide. Direct full rank is four, and exact rank modulo T is two. Adding 65536=2P·2048 to both degrees and applying K=2048 forward differences preserves these three exceptional labels and the same quotient rank. This supplies a small replay for the actual projection depth parameter, not an actual candidate prime path.

## Reproducible check (JavaScript)

Uses 12,000 seeded coefficient checks against direct extraction, all low-digit pairs for P=2 through 64, and 120 finite projected-strip comparisons. Index order in A is degree, then address.

```js

const b=(u,k)=>k<0?0:+((BigInt(u)&BigInt(k))===BigInt(k));
const A=(D,u)=>{let x=0;for(let k=0;k<=D;k++)if((D-k)%3!==2)x^=b(u,k);return x};
const T=[[1,1,0],[1,0,1],[0,1,1]];
const div=(n,P)=>Math.floor(n/P);
function F(P,D,c,v){
 const r=D%P,c0=c-P*div(c,P),e=div(v+c0,P),l=v+c0-e*P;
 const a=A(r,l); return [a,e*(a^T[l%3][r%3])];
}
function remainder(P,D,c,S,q,v){
 const j=div(D,P),h=S*q+div(c,P),w=v+c-P*div(c,P);
 let t=0;
 for(let k=0;k<j;k++) if(b(h,k)) t^=T[w%3][((D-P*k)%3+3)%3];
 return t;
}
function rank(rows){
 const piv=new Map();
 for(let x of rows)while(x){
   const k=x.toString(2).length-1;
   if(piv.has(k))x^=piv.get(k); else {piv.set(k,x);break}
 }return piv.size;
}
function masks(P,D,c){
 let f=0n,g=0n;for(let v=0;v<P;v++){
   const [a,d]=F(P,D,c,v);f|=BigInt(a)<<BigInt(v);g|=BigInt(d)<<BigInt(v);
 }return [f,g];
}
function terms(P,D,c,K){
 const j=div(D,P),h=div(c,P),s=div(h,2),e=h-2*s,t=div(j,2);
 const [f,g]=masks(P,D,c);
 return j%2?[[s,t-K,(e?f:0n)^g]]:[[s,t-K,f],[s,t-1-K,e?g:0n]];
}
function tern(P){
 return [0,1].map(i=>{let m=0n;for(let v=0;v<P;v++)m|=BigInt(T[v%3][i])<<BigInt(v);return m});
}
function exact(P,entries,K,q0,n){
 const N=Array(n).fill(0n);
 for(const [D,c] of entries)for(const [s,t,col] of terms(P,D,c,K))
   if(col && t>=0)for(let k=0;k<n&&k<=t;k++)if(b(q0+s,t-k))N[k]^=col;
 return rank([...tern(P),...N])-rank(tern(P));
}
function direct(P,entries,K,q0,n){
 const R=[];
 for(let i=0;i<n;i++){
 let row=0n;
 for(let v=0;v<P;v++){
 let a=0;
 for(let k=0;k<=K;k++)if(b(K,k))
 for(const [D,c] of entries) a^=A(D,2*P*(q0+i+k)+v+c);
 row|=BigInt(a)<<BigInt(v);
 }
 R.push(row);
 }
 return [rank(R),rank([...tern(P),...R])-rank(tern(P))];
}
let seed=3011;
const rand=n=>(seed=(Math.imul(seed,1664525)+1013904223)>>>0)%n;
for(let i=0;i<12000;i++){
 const P=2**(1+rand(6)),D=rand(250),c=rand(1024)-512,S=1+(i%2),q=rand(200)-100,v=rand(P);
 const h=S*q+div(c,P),j=div(D,P),[f,g]=F(P,D,c,v);
 if(A(D,P*S*q+v+c)!==(remainder(P,D,c,S,q,v)^(b(h,j)&f)^(b(h,j-1)&g)))throw Error('coefficient');
}
for(let P of [2,4,8,16,32,64])for(let c=0;c<P;c++)for(let r=0;r<P;r++){
 const [,g]=masks(P,r,c);
 if((g!==0n)!==(c>r+2))throw Error('carry');
 if(g && (g&(-g))!==(1n<<BigInt(P+r+2-c)))throw Error('support');
}
for(let i=0;i<120;i++){
 const P=2**(1+rand(4)),n=1+rand(8),q0=rand(16)-8,K=rand(5);
 const entries=Array.from({length:1+rand(5)},()=>[rand(155),rand(120)-60]);
 if(exact(P,entries,K,q0,n)!==direct(P,entries,K,q0,n)[1])throw Error('rank');
}
const ex=[[70,-1],[150,79]],res={gap:direct(16,ex,0,-4,24),q:exact(16,ex,0,-4,24)};

if(res.gap[0]!==4 || res.gap[1]!==2 || res.q!==2)throw Error('example')
const newton=m=>Array.from({length:16},(_,k)=>k).filter(k=>{
 let a=0; for(let v=0;v<=k;v++)if(b(k,v))a^=Number((m>>BigInt(v))&1n);
 return a;
});
const exTerms=ex.flatMap(([d,c])=>terms(16,d,c,0)).filter(([,t,v])=>t>=0&&v);
if(JSON.stringify(exTerms.map(([, ,v])=>newton(v)))!=='[[0,3,6],[9,12,15],[9,12,15]]')throw Error('support');
if(exact(16,ex.map(([d,c])=>[d+65536,c]),2048,-4,24)!==2)throw Error('deep');
console.log(res);
```

Next arithmetic target: test candidate terminal paths against the exact quotient, especially those with repeated degree/origin low residues. The filter neither supplies a prime-gap bound nor guarantees failure of every route allowed by current prime information.
