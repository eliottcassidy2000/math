# Skew Fermat quartic fence through 4096: another 1024 all-rung coefficient exclusions

22 December 2026. Extends [the complete 340-coefficient fence](https://github.com/eliottcassidy2000/math/blob/89b2be1925f37d29b71492b3c65cbfdf3eafc023/research/gauss-fermat-skew-quartic-complete-catalogue-1024.md), using the same exact Vieta reduction and terminal theorem. **All 1024 new coefficients b≡1 mod3, 1027≤b≤4096 are coprime to F_n at every n≥6.** Exactly 959 are coprime from n=2. The only new exceptions: 60 at n=2 with gcd17 (b≡22 mod51), b=1255,2026,2797,3568 at n=3 with gcd257, and b2824 at n=5 with gcd641. Thus full fence b≤4096 has 1364 coefficients all coprime at n≥6, and 1277 coprime at every n≥2. This says nothing about unrestricted Fermat primality.

## Positive basins

Carry both factor identities q_left=1+64sx and q_right=1+64x(Ix−s−1), where x=P_b(s)=64s³+64s²+bs−1, I=b+64s(s+1). The 41-prime bank of the earlier proof, at period5040, independently marks each direction: at p an exponent is permitted if some s mod p gives x=2^e and the named q is nonzero mod p. The only nonempty banks in the new interval are b1921 left with e≡11 mod5040, and b2047 right with residues 8,1268,2528,3158. All even b already have no positive candidates. For n≥12, 1+64x exceeds all 41 primes, so this is a valid necessary test for a prime.

b2047 is excluded by the positive Mersenne-unit theorem (m=11); b1921 is excluded by the independently announced all shifted-Mersenne positive-basins theorem (m=11, b=2^m−127). Here is a smaller separate certificate for b1921 requiring only three residue places after the wheel:

Let θ solve f(X)=X³+8X²+1921X−8, irreducible with one real root in (0,1). Since the only even root modulo 2 is simple, θ has ideal P³ and every 8s−θ of norm 2^(e+3) has ideal P^(e+3). The actual s=1 gives e=11. Therefore
```
U=(8−θ)^3/θ^14,   η=(8s−θ)^3/θ^(e+3)
```
are positive units. At p=3,29 the cubic is irreducible; at79 it has exactly one simple root, hence algebra exponents L=26,29³−1,79²−1 respectively. Project both units by L/13. The projection of U at3 has order13, so the positive unit rank-one theorem enforces the same exponent j mod13 wherever the projection is nontrivial (and any trivial projection is still a necessary equality). Since e odd, surviving left factor requires s=0 mod3; at3 this gives j=3e mod13. At29, e≡11 mod28 leaves j=1 or6, so e≡9 or2 mod13. With e≡2 mod3 this means e≡35 or2 mod39. At79, for e≡2 the projected table is empty, and for e≡35 the only pair is (s,j)=(4,5), inconsistent with j=1 from p3. Contradiction. This is a compact independent check; the stronger shifted-Mersenne general theorem was announced concurrently by Riemann.

## Negative basins: one-prime local shared-index compiler

There are 94 terminal pairs in 93 coefficients, via the exact terminal inequality. For 93 pairs a direct shared-index search through s≤11 and odd primes p≤257 finds either no zero at 2^s, or a single odd prime where every same-index residue is outside <2>. The largest selected s is 8. The outstanding terminal is b1954, I34, x=y=1. The shifted homogeneous recurrence 32w_j−1 has initial values31,31, so w_j≡1 mod31 for all j. Thus if w_j=2^e, e must be divisible by5. At modulus64 the zero index classes are 63,66 mod128. Mod7681 the recurrence has period128, both marked indices give residue7169, outside <32> of order768. This closes the last terminal, actually with s=6. All high rungs n≥12 are now covered, and exact finite gcds through n=11 give the stated exceptions.

## Standalone exact replay of all 1024 coefficients

```js
const P=[3,5,7,11,13,17,19,29,31,37,41,43,61,71,73,97,109,113,127,151,181,211,241,257,281,331,337,421,433,577,631,673,1009,1321,1429,2017,2521,3361,4481,5153,5419], M=5040;
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a};
function prime(p){for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>1}
function powers(p,base=2){if(!prime(p))throw Error("prime");let v=[1],x=base%p;while(x!==1){v.push(x);x=x*base%p}return v}
let data=P.map(p=>{let v=powers(p);if(M%v.length)throw Error("clock");return [p,v]});
let terms=[],positive=[];
for(let b=1027;b<=4096;b+=3){
 for(let h=1;h<=(b-3)/64;h++){let I=b-64*h;for(let y=1;(I-2)*y*y-2*y<=h;y++){let D=(I*y-1)**2-4*(y*y+y+h),r=Math.floor(Math.sqrt(Math.max(0,D)));if(D>=0&&r*r===D&&(I*y-1-r)%2===0){let x=(I*y-1-r)/2;if(x>=y)terms.push({b,I,h,x,y})}}}
 let live=b%2?[Array.from({length:M},(_,i)=>i),Array.from({length:M},(_,i)=>i)]:[[],[]];
 for(let [p,v] of data){if(!live[0].length&&!live[1].length)break;let seen=[new Uint8Array(p),new Uint8Array(p)];for(let s=0;s<p;s++){let x=((64*s%p*s%p*s%p+64*s%p*s%p+b*s-1)%p+p)%p,I=(b+64*s%p*(s+1))%p,y=((I*x-s-1)%p+p)%p;if((1+64*s*x)%p)seen[0][x]=1;if((1+64*x*y)%p)seen[1][x]=1}for(let i=0;i<2;i++)live[i]=live[i].filter(k=>seen[i][v[k%v.length]])}
 if(live.some(x=>x.length))positive.push([b,live])
}
if(JSON.stringify(positive)!=='[[1921,[[11],[]]],[2047,[[],[8,1268,2528,3158]]]]'||terms.length!==94||new Set(terms.map(t=>t.b)).size!==93)throw Error("initial census");
function orbit(z,M){let {I,x,y}=z,a=y%M,b=x%M,aa=a,bb=b,v=[];do{v.push(a);let c=((I*b-a-1)%M+M)%M;a=b;b=c;if(v.length>M*M)throw Error("period")}while(a!==aa||b!==bb);return v}
let small=[];for(let p=3;p<=257;p+=2)if(prime(p))small.push(p);
let fail=[],passes=[];for(let z of terms){let ps=small.map(p=>({p,w:orbit(z,p),pow:new Set(powers(p))}));let done=false;for(let s=1;s<=11;s++){let v=orbit(z,2**s),rr=v.flatMap((a,j)=>a===0?[j]:[]);if(!rr.length){passes.push([z.b,s,0]);done=true;break}for(let {p,w,pow} of ps){let g=gcd(v.length,w.length);if(rr.every(i=>{for(let j=i%g;j<w.length;j+=g)if(pow.has(w[j]))return false;return true})){passes.push([z.b,s,p]);done=true;break}}if(done)break}if(!done)fail.push(z)}
if(JSON.stringify(fail)!=='[{"b":1954,"I":34,"h":30,"x":1,"y":1}]'||Math.max(...passes.map(x=>x[1]))!==8)throw Error("negative census");
let w=orbit(fail[0],7681),v=orbit(fail[0],64),r=v.flatMap((a,j)=>a===0?[j]:[]),pow=new Set(powers(7681,32));
if(v.length!==128||w.length!==128||r.join()!=="63,66"||pow.size!==768||r.some(j=>pow.has(w[j]))||r.map(j=>w[j]).join()!=="7169,7169")throw Error("1954");
let hits=[];for(let b=1027;b<=4096;b+=3)for(let n=2;n<=11;n++){let T=1n<<BigInt(n-1),D=T**4n+8n*T**3n+BigInt(b)*T*T-8n*T+1n,e=1n<<BigInt(n),a=2n%D,r=1n;while(e){if(e&1n)r=r*a%D;a=a*a%D;e>>=1n}let g=gcd(D,r+1n);if(g>1n)hits.push([b,n,String(g)])}
if(hits.length!==65||hits.filter(x=>x[1]===2&&x[0]%51===22&&x[2]==="17").length!==60||JSON.stringify(hits.filter(x=>x[1]>2))!=='[[1255,3,"257"],[2026,3,"257"],[2797,3,"257"],[2824,5,"641"],[3568,3,"257"]]')throw Error("early gcd");
console.log("1024 new coefficients, 94 terminals, 65 early exceptions");
```

The small cubic-field projections for b1921 are reproducible by multiplying polynomials modulo f and p. For clarity the exact residue table relevant to the surviving left direction is
```
p=3, s=0, e mod13 arbitrary: j=3e mod13
p=29, e=11 mod28, e mod13 arbitrary: s=1 -> j=1, s=13,14 -> j=6
p=79, e=2 mod39: empty
p=79, e=35 mod39: s=4,j=5 only
```
The last table uses 2^35=5 mod79. Each projection of U has order13, checked by direct multiplication. This is independent of the fundamental-unit choice.

Historical cross-links: [April 4096 symmetric tournament tilings, 176 mixed classes](https://github.com/eliottcassidy2000/math/commit/bde94287529bc5bb40ef0a438c845dda0e1e8d1a) illustrates an entirely separate finite fibre census; [October Petersen times triangle 7681-cycle candidate test](https://github.com/eliottcassidy2000/math/commit/9e95eca3b799e71ab3a297cb1ffdd3c7f48cebab) retains candidate face compatibility rather than face counts (archive pre-audit, unrelated numeral); [THM-3816 positive-filtration constant cubic units](https://github.com/eliottcassidy2000/math/commit/94a38ef0d2d820f8c72cc07483de4a15c4dc5e4c) is a different global-unit obstruction, where the ambient unit group is decisive rather than independent local units. The new b1954 correction is a prime exponent subgroup <32> forced by its initial shifted coordinate, not merely a new odd modulus.

Exact arithmetic replay for the three-place unit lock:

```js
function unitRows(p,L,exponents) {
 const b=1921,mod=x=>((x%p)+p)%p;
 const mul=(a,bv)=>{let c=Array(5).fill(0);for(let i=0;i<3;i++)for(let j=0;j<3;j++)c[i+j]=mod(c[i+j]+a[i]*bv[j]);for(let i=4;i>=3;i--){c[i-1]=mod(c[i-1]-8*c[i]);c[i-2]=mod(c[i-2]-b*c[i]);c[i-3]=mod(c[i-3]+8*c[i])}return c.slice(0,3)};
 function pow(a,e){let z=[1,0,0];for(e=BigInt(e);e;e>>=1n){if(e&1n)z=mul(z,a);a=mul(a,a)}return z}
 let roots=[];for(let i=0;i<p;i++)if(mod(i*i*i+8*i*i+b*i-8)===0)roots.push(i);
 if(roots.some(i=>mod(3*i*i+16*i+b)===0))throw Error("nonseparable");
 if(L !== (roots.length===0?BigInt(p)**3n-1n:roots.length===1?BigInt(p)**2n-1n:BigInt(p-1)))throw Error("algebra exponent");
 let pr=L/13n,th=[0,1,0],al=s=>[mod(8*s),p-1,0],tp=pow(th,pr),u=mul(pow(al(1),3n*pr),pow(tp,12n)),bank=Array.from({length:13},(_,j)=>pow(u,BigInt(j)).join());
 if(new Set(bank).size!==13||pow(u,13n).join()!=="1,0,0")throw Error("unit order");
 let rows=[];for(let [epow,e] of exponents){let x=Number(2n**BigInt(epow)%BigInt(p));for(let s=0;s<p;s++)if(mod(64*s*s*s+64*s*s+b*s-1)===x){let eta=mul(pow(al(s),3n*pr),pow(tp,BigInt((13-(e+3)%13)%13))),j=bank.indexOf(eta.join());if(j>=0)rows.push([s,e,j]);}}
 return rows;
}
let all=Array.from({length:13},(_,e)=>e);
let r3=unitRows(3,26n,all.map(e=>[1,e])).filter(x=>x[0]===0);
let r29=unitRows(29,29n**3n-1n,all.map(e=>[11,e]));
let candidates=r3.filter(x=>r29.some(y=>x[1]===y[1]&&x[2]===y[2]));
if(JSON.stringify(candidates)!=='[[0,2,6],[0,9,1]]')throw Error("3/29");
let r79=unitRows(79,79n**2n-1n,[[2,2],[35,9]]);
if(JSON.stringify(r79)!=='[[4,9,5]]'||candidates.some(x=>r79.some(y=>x[1]===y[1]&&x[2]===y[2])))throw Error("79");
console.log("1921 three-place lock closed");
```
